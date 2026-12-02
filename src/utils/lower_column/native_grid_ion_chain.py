"""The ion chain on the native Photochem grid: one strict call of
column_ion_chain_heating.ColumnIonChainHeating.run from an accepted
native state given as plain arrays, with its exports for the adapter
(heat, neutral sources and loss frequencies, ions incl. H3+, boundary
photon terms, the ledger, validity and rate-status records, digests) and
the reuse between refreshes (integration plan step 2, P1).

It lives in he_ion_chain because it is the driver's interface: the
adapter (Codex, step 1/4) and the bounded-segment forcing module (step 3)
both call it, and it binds the driver's own data (reaction set digests,
0 K tables, Penning table, level cross sections).

Grid convention: layers bottom (index 0) to top (index nz-1), Photochem's
ascending altitude; z_edges [nz+1] cm ascending, the top edge the
matching face.  Units cgs; energies of photons in eV, power in the
results in erg cm^-3 s^-1 (profiles) and erg cm^-2 s^-1 (columns).
Signs: tendency = production - loss [cm^-3 s^-1] of each neutral
(negative = net destruction by the chain), loss and production >= 0.

Reuse between refreshes, with its validity conditions:
 - Spencer-Fano solutions (SpencerFanoCache): keyed by the exact bytes
   of (n_H, n_He, n_H2, n_e, T, E_max, dE) of the layer; a hit only for
   identical inputs.  No tolerance: a changed composition, n_e or T is a
   new solve.  The cache holds the distinct keys of its latest successful
   call (one column), hits from the call before included; an older key
   that recurs is solved again, with the same result.
 - F3 tables of the column absorbers: keyed by the table file digest.
 - the starting iterate (restart_state of the previous accepted solve on
   the same layout, ColumnIonChainHeating.run(initial_state=...)): the
   result is accepted by the same criteria as a cold start, so the reuse
   changes the cost, not the accepted state (beyond the tolerance).
 - the held outcomes of the driver (absorption outcomes, reaction-event
   outcomes, channel splits) carried in restart_state['held_outcomes']:
   reused only when their digest (T, the Spencer-Fano solutions, the
   absorber tables, primary channels, reaction identifiers, 0 K
   enthalpies and the routing switches) equals the digest of the new
   call; otherwise rebuilt.  The photon response, kernels and Markov
   outcomes depend on the ion state and level populations and are
   rebuilt at every outer iteration.

Missing data (driver gates, column_ion_chain_heating.GATE_SHARE = 1e-2):
He-level partners without an adopted rate pass only under the bound
UNRATED_PARTNER_K_MAX (results 'unrated_partner_bound'); column absorbers
whose products have no 0 K enthalpy keep their opacity, their absorbed
column-photon energy is the named term
excluded_absorber_absorption:<absorber> (results 'excluded_absorbers').
Above the gate the strict call refuses.
"""
import hashlib
import math
import multiprocessing as mp
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
from . import column_ion_chain_heating as cic                  # noqa: E402
from . import column_reaction_set as crs                       # noqa: E402
from . import data_tables as dt                                # noqa: E402
from . import ion_reactions as ir                              # noqa: E402
from . import photodissociation_branches as pdb                # noqa: E402
from . import photoelectron_yields as b1                       # noqa: E402
from . import validity_and_sensitivity as vs                   # noqa: E402

EV = 1.602176634e-12
HC_EV_NM = 1239.841984
SF_STEP_EV = 0.2          # adopted (integration plan P2; real column: the
                          # stellar direct heat within 0.08 % of the
                          # adapter's, 0.5 eV 1.5 % low)
SF_E_MAX_MARGIN_EV = 10.0
# absolute uncertainty of a species' net tendency from the cancellation of
# its production and loss: this factor times (production + loss).  Basis
# (integration step 2e): 64 machine epsilons (2.2e-16) for the rounding of
# the summed event rates; measured on the native state: one more outer
# iteration (tol 1e-10 -> 1e-12) moved every non-cancelling tendency by at
# most 1.0e-14 of its norm, and two exact solves from different starting
# iterates moved the He net tendency (net/gross ~1e-15) by ~2e-21 of its
# gross; both inside 64 eps x gross.  For the coupling's confirmation
# (D <= 0.05 M + U, Codex's review of step 2d).
CANCELLATION_UNCERTAINTY = 64.0*np.finfo(float).eps
# domain rule (agreed 2026-11-19): the ion chain is solved on the smallest
# contiguous top block of layers outside which (below) at most this
# fraction of the column's direct stellar ionizing power is absorbed;
# every retained layer must pass the B4 checks (no shrinking); the
# excluded power is its own ledger term
DOMAIN_EXCLUDED_FRACTION = 1e-6
LEVEL_BINS_EV = np.logspace(np.log10(3.0), np.log10(1500.0), 31)


def _sha(*parts):
    h = hashlib.sha256()
    for p in parts:
        if isinstance(p, np.ndarray):
            h.update(np.ascontiguousarray(p, dtype=float).tobytes())
        else:
            h.update(repr(p).encode())
    return h.hexdigest()


def _file_sha(path):
    with open(path, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


def _sf_solve(args):
    nH, nHe, nH2, ne, T, E_max, dE = args
    return b1.degradation_solution(nH, nHe, nH2, ne, T, E_max, dE)


class SpencerFanoCache:
    """Spencer-Fano solutions of the layers, held between refreshes for
    identical inputs only (exact bytes of the seven arguments).

    Memory bound: store holds the distinct keys of the latest successful
    call (a solution is ~3 MB; keeping every call's grew by ~155 MB per
    refresh).  Exact values can recur (a rollback, an unchanged layer, the
    cold retry), so the keys of the previous call that the new call also
    requests are carried over as hits; a key older than that is solved
    again (the same deterministic solution).  The new map is built locally
    and published only after every solve succeeded: a failed call leaves
    the previous one in place.  An empty call changes nothing.  solves and
    hits count actual solves and reuses over the cache's life."""

    def __init__(self):
        self.store = {}
        self.hits = 0
        self.solves = 0

    def solutions(self, args, nproc=1):
        keys = [_sha(*[np.float64(a) for a in x]) for x in args]
        batch = {}       # this call's distinct keys and their solutions
        uniq = {}        # keys to solve, in request order
        for k, x in zip(keys, args):
            if k in batch or k in uniq:
                continue
            if k in self.store:
                batch[k] = self.store[k]
            else:
                uniq[k] = x
        if uniq:
            if nproc > 1 and len(uniq) > 1:
                ctx = mp.get_context('fork')
                # the worker pool of this cache: the parent's objects are
                # frozen out of the workers' collections for its lifetime
                # (one owner shared with the layer stages, see
                # cic.parent_heap_frozen_for_fork)
                with cic.parent_heap_frozen_for_fork(ctx):
                    with ctx.Pool(min(nproc, len(uniq))) as pool:
                        sols = pool.map(_sf_solve, list(uniq.values()))
            else:
                sols = [_sf_solve(x) for x in uniq.values()]
            for k, s in zip(uniq, sols):
                batch[k] = s
        out = [batch[k] for k in keys]
        if batch:
            self.store = batch
        self.solves += len(uniq)
        self.hits += len(args) - len(uniq)
        return out


SF_INPUTS = ('n_H', 'n_He', 'n_H2', 'n_e', 'T')


class SpencerFanoPredictor:
    """PREDICTOR (integration step 2d, option e as Codex requires it): for
    intermediate refreshes only, a layer's Spencer-Fano solution may be
    taken from its exact ANCHOR (the exact solution at the inputs where
    it was last computed exactly) when every input of the exact evaluator
    (n_H, n_He, n_H2, n_e, T) differs from the anchor's by at most
    `tolerance` in |ln x| (zero against zero allowed, a zero crossing or a
    different energy grid, step or maximum energy is an exact solve).  The
    distance is always measured against the anchor itself, never against
    an earlier approximate reuse.  Exact solves go through the exact cache
    (SpencerFanoCache) and become the layer's new anchor; a reused
    solution is NEVER stored in the exact cache.  The bound recorded at
    every reuse is sum over inputs of sensitivity[x] |d ln x|, the
    sensitivities (max |d ln Y / d ln x| of the yields per photon) measured
    on the native state (integration_step2/predictor/sensitivity.txt).
    Every result made with a reuse is labeled (result['predictor'],
    digests['exact'] False, digests['spencer_fano']['exact'] False) and is
    NEVER marked strict (digests['strict'] False, whatever the validity
    mode, which digests['validity_strict'] records): a strict consumer
    refuses it; the accepted state must come from an exact reconvergence
    and a strict confirmation (the caller's rule)."""

    def __init__(self, tolerance, sensitivity):
        if isinstance(tolerance, (bool, np.bool_)) or not isinstance(
                tolerance, (int, float, np.integer, np.floating)) or \
                not np.isfinite(tolerance) or not 0.0 <= tolerance <= 0.1:
            raise ValueError('predictor tolerance %r: not a finite real in'
                             ' [0, 0.1]' % (tolerance,))
        if set(sensitivity) != set(SF_INPUTS) or not all(
                np.isfinite(v) and v >= 0.0 for v in sensitivity.values()):
            raise ValueError('sensitivity: a finite nonnegative value for'
                             ' each of %s' % (SF_INPUTS,))
        self.tolerance = float(tolerance)
        self.sensitivity = {k: float(v) for k, v in sensitivity.items()}
        self.anchors = {}          # layer -> dict(args, solution, digest)
        self.record = []           # one entry for each call

    @staticmethod
    def _solution_digest(sol):
        import hashlib
        h = hashlib.sha256()
        cic.feed_digest(h, {k: v for k, v in vars(sol).items()
                            if k != 'timing'})
        return h.hexdigest()

    def distance(self, args, anchor):
        """{input: |d ln x|} against the anchor, or None when the anchor
        cannot be used (grid, step, maximum energy or a zero crossing)."""
        a = anchor['args']
        if tuple(args[5:]) != tuple(a[5:]):
            return None
        out = {}
        for name, x, y in zip(SF_INPUTS, args[:5], a[:5]):
            if x == 0.0 and y == 0.0:
                out[name] = 0.0
            elif x > 0.0 and y > 0.0:
                out[name] = abs(math.log(x/y))
            else:
                return None
        return out

    def solutions(self, layers, args, exact_cache, nproc=1):
        """Solutions for the layers (absolute layer indices) with these
        exact-evaluator arguments: anchor reuses within the tolerance,
        exact solves otherwise.  Returns (solutions, record)."""
        out = [None]*len(args)
        hits, exact = [], []
        for k, (j, x) in enumerate(zip(layers, args)):
            an = self.anchors.get(j)
            d = None if an is None else self.distance(x, an)
            if d is not None and max(d.values()) <= self.tolerance:
                out[k] = an['solution']
                hits.append(dict(layer=j, anchor=an['digest'], distance=d,
                                 bound=sum(self.sensitivity[n]*v
                                           for n, v in d.items())))
            else:
                exact.append(k)
        sols = exact_cache.solutions([args[k] for k in exact], nproc) \
            if exact else []
        for k, sol in zip(exact, sols):
            out[k] = sol
            self.anchors[layers[k]] = dict(
                args=tuple(float(v) for v in args[k]), solution=sol,
                digest=self._solution_digest(sol))
        rec = dict(tolerance=self.tolerance, sensitivity=dict(
            self.sensitivity), reused=hits,
            exact_layers=[layers[k] for k in exact],
            max_bound=max((h['bound'] for h in hits), default=0.0),
            max_distance=max((max(h['distance'].values()) for h in hits),
                             default=0.0))
        self.record.append(rec)
        return out, rec


_F3_CACHE = {}


def absorber_tables(names, data_dir):
    """F3 tables of the named neutrals that have a Photochem cross-section
    file, cached by file digest."""
    out = {}
    for s in names:
        path = os.path.join(data_dir, 'xsections', s + '.h5')
        if not os.path.exists(path):
            continue
        key = (s, _file_sha(path))
        if key not in _F3_CACHE:
            _F3_CACHE[key] = pdb.f3_tables(s, data_dir)
        if _F3_CACHE[key] is not None:
            out[s] = _F3_CACHE[key]
    return out


def level_photoionization_rows(lambda_lo, lambda_hi, photon_flux):
    """One photon account for the He levels: the stellar photoionization
    frequencies of 2^3S, 2^1S, 2^1P at each layer from the SAME
    layer-mean transmitted stellar photon flux [photons cm^-2 s^-1 per
    interval, nz x nl] the adapter uses for the ground-state absorbers'
    rates, times the driver's level cross sections at the interval centre,
    binned in photon energy (rate-weighted mean energy).  Intervals above
    a NORAD singlet table's end are not counted for that level (the
    omitted part measured at most 1.2e-7 of the rate on the real
    column)."""
    lo = np.asarray(lambda_lo, dtype=float)
    hi = np.asarray(lambda_hi, dtype=float)
    F = np.asarray(photon_flux, dtype=float)
    E = HC_EV_NM/(0.5*(lo + hi))
    sig = {}
    from . import helium_level_rates as hl
    from . import norad_helium as nh
    for lev in cic.LEVELS:
        f = hl.sigma_HeI23S if lev == '2^3S' else \
            nh.cross_section_function(lev)
        top = np.inf if lev == '2^3S' else nh.table(lev)['E'][-1]
        sig[lev] = np.array([f(e) if e <= top else 0.0 for e in E])
    nb = LEVEL_BINS_EV.size - 1
    k = np.clip(np.searchsorted(LEVEL_BINS_EV, E, side='right') - 1, 0,
                nb - 1)
    rows = []
    for j in range(F.shape[0]):
        d = {}
        for lev in cic.LEVELS:
            nu = F[j]*sig[lev]
            r = []
            for kk in range(nb):
                m = (k == kk) & (nu > 0.0)
                if np.any(m):
                    tot = float(nu[m].sum())
                    r.append((float((nu[m]*E[m]).sum()/tot), tot))
            d[lev] = r
        rows.append(d)
    return rows


def _finite_nonnegative(a, what):
    """a as float array; refuses NaN, infinity or a negative entry, naming
    the first one (index = layer, group)."""
    a = np.asarray(a, dtype=float)
    bad = ~np.isfinite(a) | (a < 0.0)
    if np.any(bad):
        k = tuple(int(x) for x in np.argwhere(bad)[0])
        raise ValueError('%s: entry %s (layer%s) is %r, not a finite'
                         ' nonnegative number' % (what, k, '' if len(k) == 1
                                                  else ', group', a[k]))
    return a


def check_state(state):
    """Every array of the state checked before any use (the domain
    selection included): shapes; finite ascending edges; finite positive
    T; finite nonnegative densities, electron densities, stellar rows,
    level flux and transport inputs; the stellar rows' support consistent
    (an energy without photons, or photons without energy, refuses with
    absorber, layer and group); finite layer sums.  Returns nz."""
    z = np.asarray(state['z_edges'], dtype=float)
    nz = z.size - 1
    if z.ndim != 1 or nz < 1 or not np.all(np.isfinite(z)) or \
            not np.all(np.diff(z) > 0.0):
        raise ValueError('z_edges must be finite and ascend with at least two'
                         ' edges')
    for key in ('T', 'electron_density'):
        a = np.asarray(state[key], dtype=float)
        if a.shape != (nz,):
            raise ValueError('%s must have one value for each layer' % key)
        _finite_nonnegative(a, key)
    if not np.all(np.asarray(state['T'], dtype=float) > 0.0):
        raise ValueError('T must be positive in every layer')
    for s, a in state['neutral_densities'].items():
        if np.asarray(a).shape != (nz,):
            raise ValueError('density of %s: one value for each layer' % s)
        _finite_nonnegative(a, 'density of %s' % s)
    for s, d in state['stellar_ionization'].items():
        r, e = np.asarray(d['rate']), np.asarray(d['energy'])
        if r.ndim != 2 or r.shape[0] != nz or e.shape != r.shape:
            raise ValueError('stellar_ionization of %s: rate and energy'
                             ' [nz, nbins]' % s)
        r = _finite_nonnegative(r, 'stellar_ionization rate of %s' % s)
        e = _finite_nonnegative(e, 'stellar_ionization energy of %s' % s)
        bad = (r > 0.0) != (e > 0.0)
        if np.any(bad):
            j, g = (int(x) for x in np.argwhere(bad)[0])
            raise ValueError('stellar_ionization of %s, layer %d, group %d:'
                             ' rate %r with energy %r (the event and energy'
                             ' supports must agree)' % (s, j, g, r[j, g],
                                                        e[j, g]))
        for what, a in (('rate', r), ('energy', e)):
            if not np.all(np.isfinite(a.sum(axis=1))):
                raise ValueError('stellar_ionization %s of %s: layer sum not'
                                 ' finite' % (what, s))
    for key in ('transport_time', 'Kzz', 'scale_height', 'v_adv'):
        if key in state:
            a = np.asarray(state[key], dtype=float)
            if a.shape != (nz,):
                raise ValueError('%s must have one value for each layer'
                                 % key)
            _finite_nonnegative(a, key)
    lf = state['level_flux']
    nl = _intervals(lf['lambda_lo'], lf['lambda_hi'], 'level_flux')
    pf = np.asarray(lf['photon_flux'], dtype=float)
    if pf.shape != (nz, nl):
        raise ValueError('level_flux photon_flux has shape %r, not (%d'
                         ' layers, %d intervals): no broadcasting'
                         % (pf.shape, nz, nl))
    _finite_nonnegative(pf, 'level_flux photon_flux')
    w = state['wind_tau']
    nw = _intervals(w['lambda_lo'], w['lambda_hi'], 'wind_tau')
    tau = np.asarray(w['tau'], dtype=float)
    if tau.shape != (nw,):
        raise ValueError('wind_tau tau has shape %r, not (%d intervals,)'
                         % (tau.shape, nw))
    _finite_nonnegative(tau, 'wind_tau tau')
    return nz


def _intervals(lo, hi, what):
    """Wavelength intervals [nm]: lambda_lo and lambda_hi 1-D of equal
    length (no broadcasting), finite and positive, every width positive,
    the intervals in ascending order without overlap (lo[k+1] >= hi[k]).
    Returns their number."""
    lo = np.asarray(lo, dtype=float)
    hi = np.asarray(hi, dtype=float)
    if lo.ndim != 1 or hi.ndim != 1 or lo.shape != hi.shape or lo.size < 1:
        raise ValueError('%s: lambda_lo %r and lambda_hi %r must be 1-D of'
                         ' equal length' % (what, lo.shape, hi.shape))
    if not (np.all(np.isfinite(lo)) and np.all(np.isfinite(hi))
            and np.all(lo > 0.0)):
        raise ValueError('%s: interval bounds must be finite and positive'
                         % what)
    bad = np.flatnonzero(~(hi > lo))
    if bad.size:
        raise ValueError('%s: interval %d has no positive width (%r, %r)'
                         % (what, bad[0], lo[bad[0]], hi[bad[0]]))
    bad = np.flatnonzero(lo[1:] < hi[:-1])
    if bad.size:
        raise ValueError('%s: intervals %d and %d overlap or are not in'
                         ' ascending order' % (what, bad[0], bad[0] + 1))
    return lo.size


def state_digest(state):
    """sha256 of every array and name of the state, in a fixed order."""
    parts = [np.asarray(state['z_edges']), np.asarray(state['T']),
             np.asarray(state['electron_density'])]
    for s in sorted(state['neutral_densities']):
        parts += [s, np.asarray(state['neutral_densities'][s])]
    for s in sorted(state['stellar_ionization']):
        parts += [s, np.asarray(state['stellar_ionization'][s]['rate']),
                  np.asarray(state['stellar_ionization'][s]['energy'])]
    w = state['wind_tau']
    parts += [np.asarray(w['lambda_lo']), np.asarray(w['lambda_hi']),
              np.asarray(w['tau'])]
    if 'transport_time' in state:
        parts += ['transport_time', np.asarray(state['transport_time'])]
    else:
        parts += [np.asarray(state['Kzz']), np.asarray(state['scale_height']),
                  np.asarray(state['v_adv'])]
    lf = state['level_flux']
    parts += [np.asarray(lf['lambda_lo']), np.asarray(lf['lambda_hi']),
              np.asarray(lf['photon_flux'])]
    return _sha(*parts)


def transport_times(state):
    if 'transport_time' in state:
        return np.asarray(state['transport_time'], dtype=float)
    H = np.asarray(state['scale_height'], dtype=float)
    t_k = H**2/np.asarray(state['Kzz'], dtype=float)
    v = np.asarray(state['v_adv'], dtype=float)
    t_a = np.where(v > 0.0, H/np.where(v > 0.0, v, 1.0), np.inf)
    return np.minimum(t_k, t_a)


def tau_wind_function(wind):
    lo = np.asarray(wind['lambda_lo'], dtype=float)
    hi = np.asarray(wind['lambda_hi'], dtype=float)
    tau = np.asarray(wind['tau'], dtype=float)

    def tau_wind(E):
        lam = HC_EV_NM/E
        if lam >= hi[-1]:
            return 0.0
        if lam < lo[0]:
            return float(tau[0])
        k = int(np.searchsorted(hi, lam, side='right'))
        return float(tau[min(k, tau.size - 1)])
    return tau_wind


def stellar_ionizing_power(state):
    """Direct stellar ionizing power absorbed in each layer [erg cm^-3
    s^-1]: the energy rows of stellar_ionization summed over absorbers
    and groups."""
    nz = check_state(state)
    e = np.zeros(nz)
    for d in state['stellar_ionization'].values():
        e += np.asarray(d['energy'], dtype=float).sum(axis=1)
    return e*EV


def ion_chain_domain(state, excluded_fraction=DOMAIN_EXCLUDED_FRACTION):
    """The domain rule: the smallest contiguous top block of layers
    (first..nz-1) whose complement below holds at most excluded_fraction
    of the column's direct stellar ionizing power.  excluded_fraction: a
    finite real in [0, DOMAIN_EXCLUDED_FRACTION] (a bool refuses).  The
    state is checked (check_state) before anything is summed.  Returns
    (first, excluded power [erg cm^-2 s^-1], column power)."""
    if isinstance(excluded_fraction, (bool, np.bool_)) or \
            not isinstance(excluded_fraction, (int, float, np.integer,
                                               np.floating)) or \
            not np.isfinite(excluded_fraction) or \
            not 0.0 <= excluded_fraction <= DOMAIN_EXCLUDED_FRACTION:
        raise ValueError('excluded_fraction %r: not a finite real in [0,'
                         ' %g]' % (excluded_fraction,
                                   DOMAIN_EXCLUDED_FRACTION))
    e = stellar_ionizing_power(state)
    dz = np.diff(np.asarray(state['z_edges'], dtype=float))
    col = e*dz
    total = float(np.sum(col))
    if not np.isfinite(total):
        raise ValueError('column direct stellar ionizing power not finite')
    if not total > 0.0:
        raise ValueError('no direct stellar ionizing power in the column')
    below = np.concatenate(([0.0], np.cumsum(col)))   # below[k]: layers < k
    first = int(np.max(np.flatnonzero(below <= excluded_fraction*total)))
    first = min(first, e.size - 1)
    return first, float(below[first]), total


def state_layers(state, first):
    """The state restricted to layers first..nz-1."""
    nz = check_state(state)
    out = dict(state)
    out['z_edges'] = np.asarray(state['z_edges'], dtype=float)[first:]
    for key in ('T', 'electron_density', 'transport_time', 'Kzz',
                'scale_height', 'v_adv'):
        if key in state:
            out[key] = np.asarray(state[key], dtype=float)[first:]
    out['neutral_densities'] = {
        s: np.asarray(a, dtype=float)[first:]
        for s, a in state['neutral_densities'].items()}
    out['stellar_ionization'] = {
        s: dict(rate=np.asarray(d['rate'], dtype=float)[first:],
                energy=np.asarray(d['energy'], dtype=float)[first:])
        for s, d in state['stellar_ionization'].items()}
    lf = dict(state['level_flux'])
    lf['photon_flux'] = np.asarray(lf['photon_flux'], dtype=float)[first:]
    out['level_flux'] = lf
    if check_state(out) != nz - first:
        raise ValueError('layer restriction failed')
    return out


def ion_chain_on_native_grid(state, *, data_dir, sf_step=SF_STEP_EV,
                             strict=True, rate_scales=None,
                             rate_status=None, penning_table=None,
                             initial_state=None, sf_cache=None, nproc=1,
                             primary_channels=None,
                             domain_excluded_fraction=DOMAIN_EXCLUDED_FRACTION,
                             sf_predictor=None, held_outcome_reuse='adopted'):
    """One driver solve on the native grid (see the module text) over
    the domain of ion_chain_domain; returns the exports as arrays on ALL
    layers of the state (exactly zero outside the domain) and records.
    nproc: processes for the Spencer-Fano solutions and the driver's
    layer stages.  sf_predictor: None (default: every Spencer-Fano solution
    exact) or a SpencerFanoPredictor (intermediate refreshes only; a result
    with a reuse is labeled 'predictor' and is not a strict source)."""
    import time
    t0 = time.time()
    nz_full = check_state(state)
    first, excl, total_power = ion_chain_domain(state,
                                                domain_excluded_fraction)
    full_state = state
    full_dz = np.diff(np.asarray(state['z_edges'], dtype=float))
    power_full = stellar_ionizing_power(state)
    state = state_layers(state, first)
    nz = check_state(state)
    z = np.asarray(state['z_edges'], dtype=float)
    dz = np.diff(z)
    T = np.asarray(state['T'], dtype=float)
    names = sorted(state['neutral_densities'])
    n = [{s: float(state['neutral_densities'][s][j]) for s in names
          if state['neutral_densities'][s][j] > 0.0} for j in range(nz)]
    stellar = []
    E_top = 0.0
    for j in range(nz):
        rows = []
        for s in sorted(state['stellar_ionization']):
            d = state['stellar_ionization'][s]
            r = np.asarray(d['rate'][j], dtype=float)
            e = np.asarray(d['energy'][j], dtype=float)
            for k in np.where(r > 0.0)[0]:
                E = float(e[k]/r[k])
                rows.append((s, E, float(r[k])))
                E_top = max(E_top, E)
        stellar.append(rows)
    lf = state['level_flux']
    lev_pi = level_photoionization_rows(lf['lambda_lo'], lf['lambda_hi'],
                                        lf['photon_flux'])
    sf_cache = SpencerFanoCache() if sf_cache is None else sf_cache
    E_max = float(np.ceil(E_top + SF_E_MAX_MARGIN_EV))
    ne0 = np.asarray(state['electron_density'], dtype=float)
    t1 = time.time()
    sf_args = [(nd.get('H', 0.0), nd.get('He', 0.0), nd.get('H2', 0.0),
                ne0[j], T[j], E_max, sf_step) for j, nd in enumerate(n)]
    if sf_predictor is None:
        sf = sf_cache.solutions(sf_args, nproc)
        pred = None
    else:
        if not isinstance(sf_predictor, SpencerFanoPredictor):
            raise ValueError('sf_predictor: a SpencerFanoPredictor or None')
        sf, pred = sf_predictor.solutions(
            [first + k for k in range(nz)], sf_args, sf_cache, nproc)
    t_sf = time.time() - t1
    rx, rec = crs.load(*crs.CLOSED_V2_DIGESTS)
    species = crs.species()
    if primary_channels is None:
        # the parent-ion channel where the table has the cation; every
        # other neutral of the state is declared without a channel (its
        # photoionisation a named dropped term), which check_primary_channel
        # refuses for anything that is not a neutral of the table or of
        # the bound mechanism
        primary_channels = dict(crs.parent_ion_channels())
        for s in names:
            if s not in primary_channels:
                primary_channels[s] = None
    absorbers = absorber_tables(names, data_dir)
    kw = dict(dz=dz, T=T, neutral_densities=n,
              absorbers=absorbers,
              primary_channels={s: v for s, v in primary_channels.items()
                                if s in state['stellar_ionization']
                                or s in absorbers or v is not None},
              tau_wind=tau_wind_function(state['wind_tau']),
              species=species, reactions=rx,
              solve_ion_kinetics=ir.solve_ion_kinetics,
              transport_time=transport_times(state), electron_state='fixed',
              fixed_degradation=sf, excited_level_photoionization=lev_pi,
              rate_coefficient=crs.rate_coefficient,
              rate_status=rate_status or crs.rate_status,
              acceptance_checks=(crs.three_body_check,), reaction_set=rec,
              rate_scales=rate_scales, strict=strict, workers=nproc,
              held_outcome_reuse=held_outcome_reuse)
    if penning_table is not None:
        kw['penning_table'] = penning_table
    c = cic.ColumnIonChainHeating(**kw)
    t2 = time.time()
    out = c.run(stellar, initial_state=initial_state)
    t_run = time.time() - t2
    by_id = {r.identifier: r for r in c.reactions}
    heat = np.array([nd['heat'] for nd in out['nodes']])*EV
    direct = np.array([c.stellar_out[j].heat for j in range(nz)])*EV
    chem = np.array([sum(v*c.reaction_event(j, by_id[rid]).heat
                         for rid, v in nd['events'].items() if v != 0.0)
                     for j, nd in enumerate(out['nodes'])])*EV
    neutrals = sorted({s for nd in out['nodes'] for s in
                       list(nd['tendencies']) + list(nd['neutral_loss'])})

    def by_species(key):
        return {s: np.array([nd[key].get(s, 0.0) for nd in out['nodes']])
                for s in neutrals}
    tend = by_species('tendencies')
    ions = sorted({s for nd in out['nodes'] for s in
                   list(nd['ion_state'].cation_densities)
                   + list(nd['ion_state'].anion_densities)})
    ion_dens = {s: np.array([nd['ion_state'].cation_densities.get(
        s, nd['ion_state'].anion_densities.get(s, 0.0))
        for nd in out['nodes']]) for s in ions}
    named = sorted({k for nd in out['nodes'] for k in nd['named']})
    ledger = dict(
        absorbed=np.array([nd['absorbed'] for nd in out['nodes']])*EV,
        heat=heat,
        emitted=np.array([nd['emitted'] for nd in out['nodes']])*EV,
        recorded=np.array([sum(nd['recorded'].values())
                           for nd in out['nodes']])*EV,
        neutral_enthalpy=np.array([nd['neutral_enthalpy']
                                   for nd in out['nodes']])*EV,
        named={k: np.array([nd['named'].get(k, 0.0) for nd in out['nodes']])
               *EV for k in named},
        residual=np.array([nd['residual'] for nd in out['nodes']])*EV)
    # every profile on all layers of the state, exactly zero outside the
    # domain (first..nz_full-1)

    def full(a):
        f = np.zeros(nz_full)
        f[first:] = a
        return f

    def full_dict(d):
        return {k: full(v) for k, v in d.items()}
    outside = power_full.copy()
    outside[first:] = 0.0
    ledger = {k: (full(v) if not isinstance(v, dict) else full_dict(v))
              for k, v in ledger.items()}
    ledger['named']['outside_domain_stellar_ionizing'] = outside
    tend = full_dict(tend)
    src_arr = np.array([tend[s] for s in neutrals])
    heat = full(heat)
    loss_full = full_dict(by_species('neutral_loss'))
    prod_full = full_dict(by_species('neutral_production'))
    # a result made with a predictor reuse is not exact: it is never
    # marked strict (the strict consumers check digests['strict'])
    approximate = pred is not None and bool(pred['reused'])
    ne_in = np.asarray(full_state['electron_density'], dtype=float).copy()
    res = dict(
        layers=nz_full, dz=full_dz,
        T=np.asarray(full_state['T'], dtype=float),
        domain=dict(first=first, last=nz_full - 1, layers=nz,
                    excluded_fraction_rule=domain_excluded_fraction,
                    outside_power=excl, column_power=total_power,
                    outside_share=excl/total_power,
                    note='direct stellar ionizing power absorbed below the'
                    ' domain [erg cm^-2 s^-1], the ledger term'
                    ' outside_domain_stellar_ionizing; no ion source and'
                    ' no tendency outside; every retained layer passes'
                    ' the B4 checks or the call refuses'),
        heat=heat, heat_terms=dict(stellar_direct=full(direct),
                                   chemical=full(chem),
                                   other=heat - full(direct) - full(chem)),
        tendency=tend, loss=loss_full, production=prod_full,
        # absolute uncertainty of each species' net tendency from the
        # cancellation of its production and loss [cm^-3 s^-1]
        tendency_cancellation_uncertainty={
            sp: CANCELLATION_UNCERTAINTY*(prod_full[sp] + loss_full[sp])
            for sp in neutrals},
        # the electron density of the Spencer-Fano state, as given (an
        # input: it is part of the state digest)
        electron_density_input=ne_in,
        loss_frequency=full_dict(by_species('loss_frequency')),
        tendency_species=neutrals,
        tendency_digest=_sha(neutrals, src_arr),
        ions=full_dict(ion_dens),
        electron_density=full(np.array([nd['ion_state'].electron_density
                                        for nd in out['nodes']])),
        n_H2=np.asarray(full_state['neutral_densities'].get(
            'H2', np.zeros(nz_full)), dtype=float),
        level_population={lev: full(np.array([nd['level_population'][lev]
                                              for nd in out['nodes']]))
                          for lev in cic.LEVELS},
        b2_stability_status=[None]*first + [
            nd.get('b2_stability_status') for nd in out['nodes']],
        boundary={k: v*EV for k, v in out['boundary'].items()},
        column=dict(heat=float(np.sum(heat*full_dz)),
                    absorbed=float(np.sum(ledger['absorbed']*full_dz)),
                    outside_domain_stellar_ionizing=excl),
        ledger=ledger, column_photon_closure=out['column_photon_closure']*EV,
        validity=out['acceptance'], rate_status=out['rate_status'],
        excluded_absorbers=out['excluded_absorbers'],
        unrated_partner_bound=out['unrated_partner_bound'],
        dropped_ionization=out['dropped_ionization'],
        dropped_quench=out['dropped_quench'], hnc_as_hcn=out['hnc_as_hcn'],
        iterations=out['iterations'], condition_1=out['condition_1'],
        outer_history=[dict(iteration=h['iteration'],
                            residual=h['residual']['max'],
                            ion_change=h['ion_change'],
                            event_mismatch=h['event_mismatch'])
                       for h in out['history']],
        restart_state=out['restart_state'], sf_cache=sf_cache,
        held_outcomes_reused=out.get('held_outcomes_reused', 0),
        held_outcome_reuse=out.get('held_outcome_reuse'),
        # PREDICTOR label: an approximate Spencer-Fano reuse made this
        # result; it is not a strict source (None: every solution exact)
        predictor=pred if pred and pred['reused'] else None,
        digests=dict(
            # the state as solved (electron density input included)
            state=state_digest(full_state), domain_state=state_digest(state),
            electron_density_input=_sha(ne_in),
            # exact: every Spencer-Fano solution exact (no predictor reuse);
            # strict: strict validity AND exact (a predictor result is
            # never strict)
            exact=not approximate,
            validity_strict=bool(strict),
            reaction_set=crs.CLOSED_V2_DIGESTS,
            thermo=(dt.THERMO_0K_SHA256, dt.THERMO_0K_ADDITIONS_SHA256),
            mechanism=dt.MECHANISM_SHA256, pinned_files=dict(
                dt.PINNED_FILES),
            driver=_file_sha(cic.__file__),
            spencer_fano=dict(step_eV=sf_step, E_max_eV=E_max,
                              exact=not (pred is not None
                                         and bool(pred['reused'])),
                              predictor=None if pred is None else dict(
                                  tolerance=pred['tolerance'],
                                  reused_layers=[h['layer']
                                                 for h in pred['reused']],
                                  anchors={h['layer']: h['anchor']
                                           for h in pred['reused']},
                                  max_bound=pred['max_bound'])),
            strict=bool(strict) and not approximate),
        times=dict(spencer_fano=t_sf, driver=t_run,
                   total=time.time() - t0,
                   sf_solves=sf_cache.solves, sf_hits=sf_cache.hits,
                   processes=nproc))
    return res
