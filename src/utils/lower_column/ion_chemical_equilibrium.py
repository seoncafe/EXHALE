"""Strict ion-driver refresh as a library (step-4 interface, DESIGN.txt
section 2 of integration_step4): the one definition of the strict refresh
used by run_damped_strict.py and by the thermal-feedback controller.

Importing this module has no side effects: no driver tree is selected, no
he_ion_chain module is imported, no command line is read.  The caller
selects the driver first (ion_reaction_data.load_driver) and passes the
returned record; the native state comes from an injected provider.

  SR = StrictRefresh(driver=..., native_state=..., names=..., nz=..., nproc=...,
                     trial_context=..., ne_start=..., restart=..., restart_note=...)
  SR.refresh(col), SR.on_accept(count), SR.confirmation_refresh(col):
      the three callbacks of neutral_ion_forcing.solve_forced_damped;
  SR.entries[i]: everything one driver evaluation returned (see entry_fields).

Ion restart states held by the entries (memory bound): an entry's
'restart' (the driver's restart_state, ~1.25 GiB of held outcomes on a
51-layer hot column) is kept only in the entries of two roles, by refresh
count: the latest appended entry and the entry whose restart is the
current accepted one (accepted_refresh_count; None when the accepted
restart was given by the caller or withdrawn).  Every other entry's
'restart' is replaced by None (released_restart_counts) when an entry is
appended and when a refresh is accepted; every other field of the entry,
the entry order and the indices are kept.  The two roles are what is read:
on_accept and the retained-state and work transfers read the latest
(accepted) entry, confirmed_pair_from_solve the final entry, archive_record
SR.restart_accepted.  A released restart is never read: on_accept and
confirmed_pair_from_solve refuse one.

Electron density of the Spencer-Fano input (an input of the yields and of the
state digest): ACCEPTED and CANDIDATE electron states are kept apart.  Every
trial refresh uses ne_accepted, the driver's converged n_e of the last
ACCEPTED refresh (ne_start before the first acceptance); a rejected trial
never changes it (solve_forced_damped reports acceptances through on_accept).
The final confirmation refresh is iterated on n_e until max over the domain
of |n_e,out - n_e,in| / n_e,out <= NE_RTOL (at most NE_SOLVES solves).  The
starting ion state is the restart_state of the last accepted refresh, a
starting iterate only; the driver refuses one of another layout (layer
count, seed types, reaction identifiers; column_ion_chain_heating.py
layout_digest) and the solve is then repeated cold (recorded).  The
temperature is not part of that layout key: it is part of the Spencer-Fano
cache key (exact bytes of n_H, n_He, n_H2, n_e, T, E_max, dE) and of the
held-outcome layer digests, and the column's largest T enters the common
held-outcome digest (cascade energies), so a changed T recomputes the
solutions and outcomes of every changed layer (of every layer when the
largest T changes) while the ion iterate is still used as a start.

Outcomes of a driver evaluation that the thermal controller must tell apart:
  - success: the entry (B4 outcome of every retained layer, domain first and
    last layer, the KIDA rows evaluated above their published range at the
    hottest retained layer, under the adopted extension);
  - InvalidPhysics: a refusal by the physics of the driver, with its record
    (kind 'rate validity': a row outside its validity, with the row
    identifier and the layers where it has no applicable fit; kind 'B4': an
    acceptance check, with the layer when the message names a node; kind
    'driver': any other refusal of the driver's checks), and the diagnostics
    computed before the solve (domain, hottest retained layer, the KIDA rows
    the reaction set evaluates above their range there);
  - neutral_ion_forcing.NumericalCouplingRefusal: a driver solve that
    exceeded refresh_limit, or an electron state of the confirmation that
    did not converge (numerical, damped by the solver).
"""
import copy
import math
import re
import signal
import time

import numpy as np

from . import neutral_ion_forcing as B
from . import ion_tendency
from .thermal_fixed_point import FatalEvaluationError

from photochem_clima_data import DATA_DIR
SF_STEP_EV = 0.2      # the strict step; ion_tendency.full_grid refuses another
NE_RTOL = 1e-6        # electron self-consistency of the confirmation refresh
NE_SOLVES = 3
REFRESH_LIMIT = 2400  # s, one driver solve
B4_FIELDS = ('x_e', 'attachment', 'ionization', 'slowest_damping', 'b2_stability_status',
             'energy_residual', 'energy_scale')
ABOVE_RANGE = 'outside stated range'


class InvalidPhysics(RuntimeError):
    """A refusal by the driver's physics (not a numerical failure): stop for
    diagnosis, never damp.  .record: kind, message, row, layers, and the
    diagnostics available before the solve (precheck)."""

    def __init__(self, record):
        super().__init__(f'{record["kind"]}: {record["message"]}')
        self.record = record


class _Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise _Timeout()


def driver_configuration(driver, data_dir=DATA_DIR):
    """The configuration recorded with every run that uses this refresh."""
    return dict(strict=True, sf_step_eV=SF_STEP_EV, tol=B.DRIVER_TOLERANCE,
                domain_excluded_fraction=driver['ng'].DOMAIN_EXCLUDED_FRACTION,
                data_dir=data_dir, manifest=driver['manifest_sha256'], tree=driver['tree'],
                ne_rtol=NE_RTOL, ne_solves=NE_SOLVES, refresh_limit=REFRESH_LIMIT)


def kida_extended_rows(ng, reactions, T):
    """Identifiers of the rows of `reactions` evaluated above their published
    range at T under the adopted extension (ion_reactions.
    KIDA_EXTENDED_INTERVALS), sorted."""
    return sorted(ng.ir.extended_reaction_ids(reactions, float(T)))


def precheck(ng, state):
    """Diagnostics available before the solve: the domain of the domain rule,
    the hottest retained layer and its T, and the KIDA rows the bound
    reaction set evaluates above their published range there."""
    nz = ng.check_state(state)
    first, outside, total = ng.ion_chain_domain(state)
    T = np.asarray(state['T'], dtype=float)
    hot = first + int(np.argmax(T[first:]))
    rx, _ = ng.crs.load(*ng.crs.CLOSED_V2_DIGESTS)
    return dict(domain_first=first, domain_last=nz - 1, outside_power=outside, column_power=total,
                hottest_layer=hot, hottest_T=float(T[hot]),
                kida_above_range_rows=kida_extended_rows(ng, rx, T[hot]))


def rate_validity_layers(ng, row, T, first):
    """Absolute layers (>= first) where the KIDA row `row` has no applicable
    temperature fit (ion_reactions.selected_temperature_fit returns none):
    where the driver's evaluation of it refuses."""
    rx, _ = ng.crs.load(*ng.crs.CLOSED_V2_DIGESTS)
    found = [r for r in rx if r.identifier == row]
    if not found:
        return None
    return [j for j in range(first, len(T))
            if ng.ir.selected_temperature_fit(found[0], float(T[j]))[0] is None]


def refusal_record(ng, exc, state, pre):
    """InvalidPhysics record of a driver exception, or None when the
    exception is not a refusal by the driver's physics."""
    msg = str(exc)
    T = np.asarray(state['T'], dtype=float)
    first = pre['domain_first'] if pre else 0
    m = re.search(r'outside rate validity: (\S+)', msg, flags=re.IGNORECASE)
    if m is not None:
        row = m.group(1)
        return dict(kind='rate validity', message=msg, row=row,
                    layers=rate_validity_layers(ng, row, T, first), precheck=pre)
    if isinstance(exc, ng.vs.Refusal):
        node = re.search(r'node (\d+)', msg)
        return dict(kind='B4', message=msg, row=None,
                    layers=None if node is None else [first + int(node.group(1))], precheck=pre)
    if isinstance(exc, ng.cic.RateValueRefusal):
        return dict(kind='rate value', message=msg, row=msg.split(':')[0], layers=None,
                    precheck=pre)
    return None


def b4_outcome(result):
    """B4 outcome of every retained layer: the driver's acceptance record of
    each node (a failed check refuses the call, so every listed layer passed)
    with its absolute layer index."""
    first = int(result['domain']['first'])
    out = []
    for c in result['validity']:
        out.append(dict(layer=first + int(c['node']), passed=True,
                        **{k: c[k] for k in B4_FIELDS if k in c}))
    if [d['layer'] for d in out] != list(range(first, int(result['domain']['last']) + 1)):
        raise ValueError('B4 record does not cover the retained layers')
    return out


def rate_validity(result, ng):
    """The rows evaluated above their published range at the hottest retained
    layer: from the driver's own status record of this evaluation, the KIDA
    rows of the November 18 extension apart from any other non-'inside'
    status at that layer."""
    first = int(result['domain']['first'])
    T = np.asarray(result['T'], dtype=float)
    hot = first + int(np.argmax(T[first:]))
    node = hot - first
    at = {rid: st for rid, lst in result['rate_status'].items() for j, st in lst if j == node}
    kida = sorted(rid for rid, st in at.items() if st == ABOVE_RANGE and rid.startswith('kida2024:L')
                  and int(rid.split(':L')[1]) in ng.ir.KIDA_FORMULA_ABOVE_RANGE_LINES)
    other = {}
    for rid, st in at.items():
        if rid not in kida:
            other.setdefault(st, []).append(rid)
    return dict(hottest_layer=hot, hottest_T=float(T[hot]), kida_above_range_rows=kida,
                kida_above_range_count=len(kida),
                other_status_rows={k: sorted(v) for k, v in sorted(other.items())})


class StrictRefresh:
    """Trial and confirmation refreshes with accepted/candidate electron
    states (see the module text).

    driver: the record of ion_reaction_data.load_driver (tree, manifest_sha256,
      ng); refused if a module of a live driver tree is loaded.
    native_state(col, electron_density=ne, diagnostics=dict) -> the driver's
      plain-array state of the current column (ion_inputs.native_state, or
      the trial-temperature provider of the thermal controller).
    names, nz: the native species order and layer count of col.
    trial_context: None or a dict; 'label' is recorded in every entry; 'T'
      (optional, nz floats) must equal the provider's state T exactly.
    ne_start: the electron state before the first acceptance (zeros if None).
    restart, restart_note: the ion restart state to start from (None: cold)
      and the record of why it may be used (the identity rule of the caller).
    sf_cache: the Spencer-Fano cache of an earlier StrictRefresh (exact keys:
      a layer is reused only for identical inputs), or None.
    """

    def __init__(self, *, driver, native_state, names, nz, nproc, trial_context=None,
                 ne_start=None, restart=None, restart_note='cold (no restart state)',
                 sf_cache=None, data_dir=DATA_DIR, refresh_limit=REFRESH_LIMIT, log=print):
        from . import ion_reaction_data as DS
        bad = DS.foreign_driver_modules(driver['tree'])
        if bad:
            raise RuntimeError(f'modules from a live driver tree were loaded: {bad}')
        self.driver, self.ng = driver, driver['ng']
        self.native_state = native_state
        self.names, self.nz, self.nproc = list(names), int(nz), int(nproc)
        self.trial_context = dict(trial_context or {})
        if 'T' in self.trial_context:
            T = np.asarray(self.trial_context['T'], dtype=float)
            if T.shape != (self.nz,) or not np.all(np.isfinite(T)) or not np.all(T > 0):
                raise ValueError('trial context T: nz finite positive values')
            self.trial_context['T'] = T.copy()
        ne = np.zeros(self.nz) if ne_start is None else np.array(ne_start, dtype=float, copy=True)
        if ne.shape != (self.nz,) or not np.all(np.isfinite(ne)) or np.any(ne < 0):
            raise ValueError('ne_start: nz finite nonnegative values')
        self.ne_accepted = ne
        self.restart_accepted = restart
        self.accepted_refresh_count = None   # entry of the accepted restart (None: given)
        self.released_restart_counts = set()  # entries whose 'restart' was released
        self.restart_note = restart_note
        self.restart_fingerprint = restart_fingerprint(restart)
        # what the accepted ion restart is tied to (on_accept: its refresh)
        self.restart_identity = dict(kind='given', note=restart_note)
        self.data_dir, self.refresh_limit = data_dir, refresh_limit
        self.log = log
        self.sf_cache = sf_cache   # the driver's exact Spencer-Fano cache (None: new)
        self.entries = []          # one for each refresh call, in call order
        self.calls = []
        self.refusals = []         # InvalidPhysics records, in call order
        self.driver_solve_count = 0   # invocations of ion_chain_on_native_grid
        self.configuration = driver_configuration(driver, data_dir)

    def _state(self, col, ne_in, diag):
        state = self.native_state(col, electron_density=ne_in, diagnostics=diag)
        if 'T' in self.trial_context and not np.array_equal(
                np.asarray(state['T'], dtype=float), self.trial_context['T']):
            raise FatalEvaluationError('the native state T differs from the trial context T')
        return state

    def _driver(self, state, restart):
        # every invocation counts: failed calls, the cold retry after a
        # refused restart, every electron solve of the confirmation
        self.driver_solve_count += 1
        return self.ng.ion_chain_on_native_grid(state, data_dir=self.data_dir, sf_step=SF_STEP_EV,
                                                strict=True, nproc=self.nproc,
                                                initial_state=restart, sf_cache=self.sf_cache)

    def evaluate(self, col, ne_in, restart):
        """One strict driver evaluation of the current column at electron
        input ne_in; returns ((tendency, frequency, P, L, U), entry)."""
        diag = {}
        t0 = time.monotonic()
        chemistry_state_hash = B.state_hash(col.wrk.usol.copy())   # before any preparation
        state = self._state(col, ne_in, diag)
        identity = self.ng.state_digest(state)
        pre = precheck(self.ng, state)
        sf0 = (0, 0) if self.sf_cache is None else (self.sf_cache.solves, self.sf_cache.hits)
        cold = False
        signal.signal(signal.SIGALRM, _alarm)
        signal.alarm(self.refresh_limit)
        try:
            try:
                try:
                    r = self._driver(state, restart)
                except ValueError as exc:
                    if restart is None or 'restart state' not in str(exc):
                        raise
                    cold = True
                    r = self._driver(state, None)
            except _Timeout:
                raise B.NumericalCouplingRefusal(f'driver solve exceeded {self.refresh_limit} s')
            except Exception as exc:
                rec = refusal_record(self.ng, exc, state, pre)
                if rec is None:
                    raise
                rec.update(state_digest=identity, chemistry_state_hash=chemistry_state_hash,
                           trial=self.trial_context.get('label'))
                self.refusals.append(rec)
                raise InvalidPhysics(rec) from exc
        finally:
            signal.alarm(0)
        ion_start = ('cold (no restart state)' if restart is None else
                     'cold (restart state of another layout refused)' if cold else 'restart state')
        if identity != self.ng.state_digest(state):
            raise ValueError('driver mutated its input state')
        self.sf_cache = r.get('sf_cache')
        t, k, P, L, U = ion_tendency.full_grid(r, self.names, self.nz, identity, self.ng._sha)
        ne_out = np.asarray(r['electron_density'], dtype=float)
        dom = slice(r['domain']['first'], r['domain']['last'] + 1)
        rel = float(np.max(np.abs(ne_out[dom] - ne_in[dom])/np.maximum(ne_out[dom], 1e-300)))
        held = (r.get('restart_state') or {}).get('held_outcomes') or {}
        info = dict(wall=time.monotonic()-t0, state_digest=identity,
                    source_hash=B.applied_source_hash(t), ne_in_hash=B.applied_source_hash(ne_in),
                    ne_in=np.array(ne_in, dtype=float, copy=True), ion_start=ion_start,
                    chemistry_state_hash=chemistry_state_hash,
                    ne_out=ne_out, ne_relative_change=rel, cold_restart=cold,
                    heat=np.asarray(r['heat'], dtype=float), dz=np.asarray(r['dz'], dtype=float),
                    domain=dict(r['domain']), domain_first=int(r['domain']['first']),
                    domain_last=int(r['domain']['last']), iterations=r.get('iterations'),
                    restart=r.get('restart_state'), q_abs=diag.get('q_abs'),
                    production=P, loss=L, uncertainty=U,
                    T=np.asarray(r['T'], dtype=float).copy(),
                    n_H2=np.asarray(r['n_H2'], dtype=float).copy(),
                    ions={sp: np.asarray(v, dtype=float).copy() for sp, v in r['ions'].items()},
                    b4=b4_outcome(r), rate_validity=rate_validity(r, self.ng), precheck=pre,
                    spencer_fano=dict(solves=r['sf_cache'].solves - sf0[0],
                                      hits=r['sf_cache'].hits - sf0[1]),
                    held_outcomes_reused=int(r.get('held_outcomes_reused', 0)),
                    held_global_digest=held.get('global_'),
                    held_layer_digests=list(held.get('layers', [])),
                    digests={k: r['digests'][k] for k in ('state', 'electron_density_input',
                                                          'exact', 'strict', 'driver')},
                    times=r.get('times'), trial=self.trial_context.get('label'))
        info['heat_column'] = math.fsum(info['heat']*info['dz'])
        if pre['kida_above_range_rows'] != info['rate_validity']['kida_above_range_rows'] or \
                pre['domain_first'] != info['domain_first']:
            raise FatalEvaluationError('driver record differs from the reaction set and domain rule')
        return (t, k, P, L, U), info

    def _finish(self, col, out, info, label):
        t, k, P, L, U = out
        self.entries.append(info)
        # bound the held restarts on every append: rejected trials append
        # entries without an acceptance
        self.release_superseded_restarts()
        self.calls.append((info['source_hash'], col.wrk.usol.copy()))
        rv = info['rate_validity']
        self.log(f'  refresh {len(self.entries)} ({label}): {info["wall"]:.1f} s, source '
                 f'{info["source_hash"][:16]}, heat {info["heat_column"]:.6e}, n_e change '
                 f'{info["ne_relative_change"]:.2e}, ion start {info["ion_start"]}, domain '
                 f'{info["domain_first"]}..{info["domain_last"]}, hottest {rv["hottest_T"]:.1f} K, '
                 f'KIDA above range {rv["kida_above_range_count"]}, Spencer-Fano '
                 f'{info["spencer_fano"]["solves"]} solved {info["spencer_fano"]["hits"]} reused, '
                 f'held outcomes reused {info["held_outcomes_reused"]}')
        return t, k, info['source_hash'], P, L, U

    def refresh(self, col):
        out, info = self.evaluate(col, self.ne_accepted, self.restart_for_reuse())
        return self._finish(col, out, info, 'trial')

    def on_accept(self, count):
        e = self.entries[count - 1]
        if count in self.released_restart_counts:
            raise FatalEvaluationError(f'the ion restart of refresh {count} was released; only the '
                                       f'latest and the accepted entry hold one')
        self.ne_accepted = e['ne_out']
        self.accept_restart(e['restart'], dict(kind='accepted refresh', refresh_index=count,
                                               source_hash=e['source_hash'],
                                               chemistry_state_hash=e['chemistry_state_hash'],
                                               state_digest=e['state_digest'],
                                               ne_in_hash=e['ne_in_hash'],
                                               manifest=self.driver['manifest_sha256']),
                            refresh_count=count)
        self.release_superseded_restarts()

    def release_superseded_restarts(self):
        """Replace by None the 'restart' of every entry other than the latest
        and the accepted one (by refresh count, never by source hash: two
        refreshes can share a net source).  Only the entry's reference is
        dropped; the restart dictionary itself, which the accepted restart or
        a caller may share, is never changed."""
        keep = {len(self.entries), self.accepted_refresh_count}
        for count, entry in enumerate(self.entries, 1):
            if count not in keep and entry.get('restart') is not None:
                entry['restart'] = None
                self.released_restart_counts.add(count)

    # the accepted ion restart: a fingerprint of its content (restart_fingerprint,
    # the held-outcome caches excluded) is taken once when it is accepted and
    # checked before every reuse and before it leaves the solver; on a mismatch
    # it is withdrawn and the next driver solve starts cold
    def accept_restart(self, restart, identity, refresh_count=None):
        # refresh_count: the entry this restart came from (None: given by the caller)
        self.restart_accepted = restart
        self.accepted_refresh_count = refresh_count
        self.restart_identity = copy.deepcopy(dict(identity))     # owned, nested content too
        self.restart_fingerprint = restart_fingerprint(restart)

    def withdraw_restart(self, reason):
        previous = copy.deepcopy(self.restart_identity)
        self.restart_accepted = None
        # the withdrawn restart loses its accepted role: its entry keeps it
        # only while it is the latest, and it is never reused from there
        self.accepted_refresh_count = None
        self.restart_fingerprint = None
        self.restart_identity = dict(kind='withdrawn', reason=reason, previous=previous)

    def restart_for_reuse(self):
        """The accepted restart if its content still has its fingerprint;
        otherwise it is withdrawn and None (a cold start) is returned."""
        if self.restart_accepted is None:
            return None
        if restart_fingerprint(self.restart_accepted) != self.restart_fingerprint:
            self.withdraw_restart('its content changed after it was accepted (fingerprint '
                                  'mismatch before reuse)')
            self.log('  ion restart withdrawn: content changed after acceptance; cold start')
            return None
        return self.restart_accepted

    def confirmation_refresh(self, col):
        ne, restart, history = self.ne_accepted, self.restart_for_reuse(), []
        for n in range(NE_SOLVES):
            out, info = self.evaluate(col, ne, restart)
            history.append(info['ne_relative_change'])
            if info['ne_relative_change'] <= NE_RTOL:
                info['ne_iterations'] = history
                return self._finish(col, out, info, f'confirmation, n_e solve {n + 1}')
            ne, restart = info['ne_out'], info['restart']
        raise B.NumericalCouplingRefusal(f'confirmation n_e not self-consistent within {NE_RTOL:g} '
                                         f'after {NE_SOLVES} solves: {history}')


# ------------------------------------------------------------------ pairs

def confirmed_pair_from_archive(path, names, nz, manifest):
    """The confirmed point of a strict run archive (e.g. strict_aa2c12.npz)
    as a start for solve_at_temperature: held source G (the confirmed held
    source, = the candidate refresh's fresh source), its mixed pair, the
    final state, the electron state of the final refresh (n_e out), and the
    ion restart state of <stem>_restart_state.pkl when the identity rule of
    ion_tendency (restart_identity_mismatch: refresh index, source,
    chemistry-state, native-state and electron digests and the manifest
    equal to the archive's last accepted refresh) holds and that refresh is
    the candidate of the confirmation; otherwise restart None (cold), with
    the reasons.  Every array is checked against its recorded hash."""
    import pickle
    from pathlib import Path
    from . import ion_tendency as RC
    path = Path(path)
    z = np.load(path, allow_pickle=False)
    nq = len(names)
    if [str(x) for x in z['species']] != list(names):
        raise ValueError('archive species differ')
    if str(z['driver_manifest']) != manifest:
        raise ValueError(f'archive driver manifest {z["driver_manifest"]} differs from {manifest}')
    held = ion_tendency._exact_float(z['held'], (nz, nq), 'held')
    state = ion_tendency._exact_float(z['final_state'], (nq, nz), 'final state')
    if B.applied_source_hash(held) != str(z['confirmation_held_hash']) or \
            B.applied_source_hash(held) != str(z['applied_source_hash']):
        raise ValueError('held source differs from the confirmation record')
    if B.state_hash(state) != str(z['confirmation_final_state_hash']):
        raise ValueError('final state differs from the confirmation record')
    if str(z['last_accepted_fresh_hash']) != str(z['confirmation_held_hash']):
        raise ValueError('the confirmed held source is not the last accepted fresh source')
    gamma = B.check_pair(z['last_accepted_fresh_gamma'], nz, nq, 'confirmed held source')
    ne = ion_tendency._exact_float(z['final_refresh_ne_out'], (nz,), 'final n_e')
    restart, note = None, 'no ion restart file: cold first refresh'
    rpath = path.parent/(path.stem + '_restart_state.pkl')
    if rpath.exists():
        with open(rpath, 'rb') as f:
            obj = pickle.load(f)
        reasons = RC.restart_identity_mismatch(z, obj, manifest)
        if int(z['last_accepted_refresh_index']) != int(z['candidate_refresh_index']):
            reasons.append('the last accepted refresh is not the candidate of the confirmation')
        if not reasons:
            restart = obj['restart']
            note = (f'ion restart of refresh {obj["refresh_index"]} (source {obj["source_hash"][:8]}, '
                    f'file {RC.sha_file(rpath)[:8]}): identity equal to the archive\'s last accepted '
                    f'(candidate) refresh; a starting iterate only')
        else:
            note = 'COLD first refresh: ' + '; '.join(reasons)
    return dict(held=held, held_gamma=gamma, state=state, ne=ne, restart=restart,
                restart_note=note, iterate=int(z['last_accepted_iterate']),
                label=f'confirmed point of {path.name} ({RC.sha_file(path)[:8]})',
                held_hash=B.applied_source_hash(held), state_hash=B.state_hash(state))


def confirmed_pair_from_solve(outcome, SR):
    """The confirmed point of an earlier solve_at_temperature outcome as the
    start of the next one (same process): held source, its mixed pair,
    returned state, n_e out and ion restart of the final refresh."""
    rec = outcome['record']
    if outcome.get('status') != 'confirmed' or not str(rec.get('outcome', '')).startswith('confirmed'):
        raise ValueError(f'the earlier solve was not confirmed (status {outcome.get("status")!r}); '
                         f'a REGRID or WORK_READY result is never a confirmed pair')
    c = rec['confirmation'][-1]
    fe = SR.entries[c['final_refresh_count'] - 1]
    if fe['source_hash'] != c['fresh_hash']:
        raise ValueError('final refresh entry differs from the confirmation record')
    # a StrictRefresh stand-in without the restart roles releases nothing
    if c['final_refresh_count'] in getattr(SR, 'released_restart_counts', ()):
        raise ValueError('the ion restart of the final refresh was released: a later refresh '
                         'superseded it')
    return dict(held=rec['held_tendency'].copy(), held_gamma=c['held_gamma'],
                state=rec['state'].copy(), ne=fe['ne_out'].copy(), restart=fe['restart'],
                restart_note=f'ion restart of the final refresh {c["final_refresh_count"]} of the '
                             f'earlier solve (source {fe["source_hash"][:8]}); a starting iterate only',
                iterate=int(rec['last_accepted']['iterate']), label=outcome.get('label'),
                held_hash=B.applied_source_hash(rec['held_tendency']),
                state_hash=B.state_hash(rec['state']))


# ------------------------------------------------------------------ solve

RESTART_FINGERPRINT_EXCLUDES = ('held_outcomes',)


def restart_fingerprint(restart):
    """content_digest of an ion restart without its held-outcome caches
    (RESTART_FINGERPRINT_EXCLUDES; 0.16 s on the aa2c12 restart against 7.5 s
    with them), or None for no restart.  The held outcomes are reused by the
    driver only under its own digests of their inputs."""
    if restart is None:
        return None
    if isinstance(restart, dict):
        return content_digest({k: v for k, v in restart.items()
                               if k not in RESTART_FINGERPRINT_EXCLUDES})
    return content_digest(restart)


def entry_without_restart(entry):
    """A refresh entry without its 'restart' member (shallow)."""
    return {k: v for k, v in entry.items() if k != 'restart'}


def content_digest(obj):
    """sha256 of the complete content of obj (dict keys sorted by repr,
    sequences in order, numpy arrays by dtype, shape and bytes, floats
    exactly, objects by their attributes; shared objects and cycles by back
    reference).  For comparing the same objects before and after a callback
    within one process: an object without readable content contributes its
    type and repr."""
    import hashlib
    h = hashlib.sha256()
    seen = {}

    def feed(o, depth):
        if depth > 80:
            raise ValueError('content_digest: nesting deeper than 80 levels')
        if isinstance(o, (float, np.floating)):
            h.update(b'f' + repr(float(o)).encode())
            return
        if isinstance(o, (bool, np.bool_, int, np.integer, str, bytes, type(None))):
            h.update(b's' + type(o).__name__.encode() + repr(o).encode())
            return
        if id(o) in seen:
            h.update(b'@%d' % seen[id(o)])
            return
        seen[id(o)] = len(seen)
        if isinstance(o, dict):
            h.update(b'{%d' % len(o))
            for k in sorted(o, key=repr):
                feed(k, depth + 1)
                feed(o[k], depth + 1)
            h.update(b'}')
        elif isinstance(o, (list, tuple)):
            h.update(b'(' + type(o).__name__.encode() + b'%d' % len(o))
            for v in o:
                feed(v, depth + 1)
            h.update(b')')
        elif isinstance(o, (set, frozenset)):
            h.update(b'set')
            feed(tuple(sorted(o, key=repr)), depth + 1)
        elif isinstance(o, np.ndarray):
            a = np.ascontiguousarray(o)
            h.update(b'A' + a.dtype.str.encode() + repr(a.shape).encode())
            if a.dtype == object:
                for v in a.ravel():
                    feed(v, depth + 1)
            else:
                h.update(a.tobytes())
        elif hasattr(o, '__dict__') and not callable(o):
            h.update(b'o' + type(o).__qualname__.encode())
            feed(vars(o), depth + 1)
        elif hasattr(o, '__slots__'):
            h.update(b'o' + type(o).__qualname__.encode())
            feed({k: getattr(o, k) for k in o.__slots__ if hasattr(o, k)}, depth + 1)
        else:
            h.update(b'r' + type(o).__qualname__.encode() + repr(o).encode())
    feed(obj, 0)
    return h.hexdigest()


def solve_at_temperature(pc, SR, pair, *, transport_time, atomization, wall_budget,
                         relaxation=0.25, adaptive=False, anderson_depth=2, label='',
                         install_state=True, start_rule='layers', on_retained=None,
                         mode='strict', grid_id=None, track=(), log=print):
    """The damped/Anderson strict solve (neutral_ion_forcing.
    solve_forced_damped, adopted settings: fixed relaxation 0.25, depth-2
    Anderson, cap 12, final confirmation) on the column pc at its present
    temperature, continued from an accepted pair (None: from the unforced
    control, S_0 = 0).  The pair is a start only: the exact map is
    re-evaluated at this temperature (the first held solve is that of the
    pair's held source from its state, then one refresh), with a new
    Anderson history and sigma; no earlier confirmation is inherited.  The
    pair's electron state and ion restart become SR's accepted ones.
    install_state: install pair['state'] in pc (exact); False when the
    caller has installed its own initial guess.
    Start rule (neutral_ion_forcing.START_RULES; default 'layers'): when the
    held solve of the pair's source fails the positivity test in this column
    (finite densities below -atol n_total), f S_held is held, f halved (1/2,
    1/4, 1/8, then 0) only in the layers named by that failure, then one
    all-zero attempt ('layers'), or f = theta in every layer ('global':
    1/2, 1/4, 1/8, then 0); the first f whose held solve passes starts the
    damped iteration.  A nonfinite held state refuses as a numerical
    failure (no smaller source).
    Returns dict(status, digest, record, configuration, label, start_rule,
    start_factors, start_scale, start_attempts); status 'confirmed' or
    'UNCONFIRMED: <reason>'; start_factors the layer factors used and
    start_scale the theta ('global'), None without a pair.  InvalidPhysics and other errors
    propagate (the solver has restored the last accepted pair first).

    Retained-state callback (INTERFACE_STEP4.txt section 5): on_retained
    (None: no call, the strict solve above), mode 'work' or 'strict',
    grid_id.  The callback receives small copies only: ne (SR.ne_accepted),
    restart_identity and, in the thermal phase, entry (a deep copy of the
    accepted strict refresh entry SR.entries[refresh_count - 1] without its
    'restart' member) with its heat, ions, ne_in, ne_out, T, n_H2, domain,
    B4 and rate validity.  The ion restart is never passed.  After each call
    (also when it raises) the solver's electron guess, restart (reference,
    identity, fingerprint) and entry (reference, content without 'restart')
    are compared; a change withdraws the restart (SR.restart_accepted =
    None, restart_identity kind 'withdrawn') and raises
    neutral_ion_forcing.RetainedStateChanged, or, when the callback raised,
    re-raises its own exception with a note.  mode='work' without a
    callback is a ValueError.  Further
    statuses: 'REGRID' (result['regrid']: owned copies of the retained
    state, held source, gross pair, n_e, ion restart and its identity,
    counts and budgets; the stepper is closed) and 'WORK_READY'
    (result['work']: the retained state, held and fresh sources
    separately, diagnostics; no confirmation) and 'WORK_CONFIRMED' (a
    confirmation reached in work mode; result['work'] as WORK_READY plus the
    confirmation; never a strict result).  Only a solve in strict mode at
    its confirmation returns 'confirmed'.  An exception raised by the
    callback propagates unchanged, even a NumericalCouplingRefusal."""
    start = None
    config = dict(SR.configuration, relaxation=relaxation,
                  relaxation_mode='adaptive' if adaptive else 'fixed', trial=SR.trial_context.get('label'),
                  continuation='none: started from the unforced control (S_0 = 0)')
    if pair is not None:
        if install_state:
            pc.initialize_robust_stepper(pair['state'])
            if not np.array_equal(pc.wrk.usol, pair['state']):
                raise FatalEvaluationError('the pair state was not installed exactly')
        SR.ne_accepted = np.array(pair['ne'], dtype=float, copy=True)
        SR.accept_restart(pair['restart'], dict(kind='given', note=pair['restart_note']))
        SR.restart_note = pair['restart_note']
        start = dict(held=pair['held'], held_gamma=pair['held_gamma'], iterate=pair['iterate'],
                     label=pair['label'])
        config['continuation'] = (f'{pair["label"]}: held {pair["held_hash"][:16]}, state '
                                  f'{"installed " + pair["state_hash"][:16] if install_state else "of the caller " + B.state_hash(pc.wrk.usol)[:16]}'
                                  f'; the exact map is re-evaluated at this temperature, a new Anderson '
                                  f'history and sigma; no earlier confirmation is inherited; '
                                  f'start rule {start_rule}: f S_held, f from {B.START_SCALES}, until the '
                                  f'held solve passes the positivity test; {pair["restart_note"]}')
    if log:
        log('# ' + config['continuation'], flush=True)
    rec = {}
    status = 'confirmed'
    retained = None
    if on_retained is not None:
        def retained(**kw):
            # The callback receives small owned copies only: the electron guess,
            # the restart identity and, in the thermal phase, a deep copy of the
            # accepted refresh entry WITHOUT its 'restart' member; the ion
            # restart itself is never passed.  Everything the guard after the
            # call needs is taken from solver-owned values BEFORE the call
            # (Codex r3 R1); the guard never reads the callback's objects.
            phase = kw['phase']
            ne0 = np.array(SR.ne_accepted, dtype=float, copy=True)
            restart0, identity0 = SR.restart_accepted, copy.deepcopy(SR.restart_identity)
            fingerprint0 = SR.restart_fingerprint
            index = None
            entry0 = entry_digest = None
            if phase == 'thermal':
                index = int(kw['fresh']['refresh_count']) - 1
                entry0 = SR.entries[index]
                if entry0['source_hash'] != kw['fresh']['fresh_hash']:
                    raise FatalEvaluationError('the accepted refresh entry differs from the thermal call')
                entry_view = copy.deepcopy(entry_without_restart(entry0))
                entry_digest = content_digest(entry_view)
                e = entry_view
                kw['fresh'].update(entry=e, heat=e['heat'], heat_column=e['heat_column'],
                                   ions=e['ions'], ne_in=e['ne_in'], ne_out=e['ne_out'], T=e['T'],
                                   n_H2=e['n_H2'], dz=e['dz'], domain=e['domain'], b4=e['b4'],
                                   rate_validity=e['rate_validity'], state_digest=e['state_digest'],
                                   chemistry_state_hash=e['chemistry_state_hash'],
                                   ne_in_hash=e['ne_in_hash'],
                                   driver_solve_count=SR.driver_solve_count)
            kw.update(ne=ne0.copy(), restart_identity=copy.deepcopy(identity0))

            def changes():
                """What changed in the solver-owned objects (captured above)."""
                changed = []
                if not np.array_equal(SR.ne_accepted, ne0):
                    changed.append('the electron guess')
                if SR.restart_accepted is not restart0 or SR.restart_identity != identity0:
                    changed.append('the ion restart reference or its identity')
                elif restart_fingerprint(restart0) != fingerprint0:
                    changed.append('the content of the ion restart')
                if entry0 is not None:
                    if index >= len(SR.entries) or SR.entries[index] is not entry0:
                        changed.append('the refresh entry reference')
                    elif content_digest(entry_without_restart(entry0)) != entry_digest:
                        changed.append('the content of the refresh entry')
                return changed

            def withdraw(changed):
                SR.withdraw_restart(f'changed by the {phase} callback: {", ".join(changed)}')
                SR.restart_identity['previous'] = copy.deepcopy(identity0)
            try:
                out = on_retained(**kw)
            except BaseException as exc:
                # the callback's own exception propagates unchanged; a change it
                # made first (or a failed inspection) withdraws the restart
                try:
                    changed = changes()
                except Exception as inspection:
                    changed = [f'integrity not established ({inspection!r})']
                if changed:
                    withdraw(changed)
                    exc.retained_state_changed = changed
                    exc.add_note(f'RetainedStateChanged: after the {phase} callback: '
                                 f'{", ".join(changed)}; the ion restart was withdrawn')
                raise
            try:
                changed = changes()
            except Exception as inspection:
                withdraw([f'integrity not established ({inspection!r})'])
                raise B.RetainedStateChanged(f'after the {phase} callback the integrity of the '
                                             f'solver state could not be established') from inspection
            if changed:
                withdraw(changed)
                raise B.RetainedStateChanged(f'the {phase} callback changed ' + ', '.join(changed))
            return out
    try:
        digest = B.solve_forced_damped(pc, SR.refresh, relaxation, transport_time=transport_time,
                                       adaptive=adaptive, require_cancellation_uncertainty=True,
                                       anderson_depth=anderson_depth, atomization=atomization,
                                       iteration_budget=400, refresh_budget=400,
                                       wall_budget=wall_budget, confirmation_reserve=2*SR.refresh_limit,
                                       driver_configuration=config, on_accept=SR.on_accept,
                                       confirmation_refresh=SR.confirmation_refresh,
                                       start=start, start_rule=start_rule, track=track, record=rec,
                                       log=log, on_retained=retained, mode=mode, grid_id=grid_id)
    except B.NumericalCouplingRefusal as exc:
        if getattr(exc, 'from_on_retained', False):
            raise                       # a callback's exception propagates unchanged
        status = exc.reason if 'UNCONFIRMED' in exc.reason else 'UNCONFIRMED: ' + exc.reason
        digest = None
    result = dict(status=status, digest=digest, record=rec, configuration=config, label=label,
                  start_rule=start_rule, start_factors=rec.get('start_factors'),
                  start_scale=rec.get('start_scale'), start_attempts=rec.get('start_attempts'))
    if isinstance(digest, dict):        # REGRID or WORK_READY (a callback's request)
        payload = digest
        # the solver's own restart, its fingerprint checked, deep-copied once here
        payload.update(ne=np.array(SR.ne_accepted, dtype=float, copy=True),
                       restart=copy.deepcopy(SR.restart_for_reuse()),
                       restart_identity=copy.deepcopy(SR.restart_identity),
                       driver_solve_count=SR.driver_solve_count)
        if payload['status'] == 'WORK_READY':
            payload['fresh_entry'] = copy.deepcopy(entry_without_restart(
                SR.entries[payload['refreshes'] - 1]))
        elif payload['status'] == 'WORK_CONFIRMED':
            payload['fresh_entry'] = copy.deepcopy(entry_without_restart(
                SR.entries[payload['confirmation']['final_refresh_count'] - 1]))
        result.update(status=payload['status'], digest=None,
                      **{'regrid' if payload['status'] == 'REGRID' else 'work': payload})
    if on_retained is not None:
        result['mode'] = rec.get('mode_at_confirmation', mode if not rec.get('mode_changes') else 'strict')
    if result['status'] == 'confirmed' and rec.get('mode_at_confirmation', 'strict') != 'strict':
        raise AssertionError('a confirmed status in work mode')     # never reached: WORK_CONFIRMED
    return result


def confirmed_refreshes(SR, rec):
    """(candidate index, candidate entry, final index, final entry) of the
    last confirmation of rec, by the refresh counts recorded at their call
    sites (ion_tendency.select_confirmation_refreshes)."""
    from . import ion_tendency as RC
    return RC.select_confirmation_refreshes(SR.entries, rec['confirmation'][-1])


def archive_record(SR, rec, *, accepted_state, dz, names, tau, atomization):
    """The arrays of a strict run archive (the NPZ fields of
    run_damped_strict.py, unchanged) and the identified ion restart record
    (<stem>_restart_state.pkl) of the last accepted refresh, or None."""
    manifest = SR.driver['manifest_sha256']
    keep = dict(accepted_state=accepted_state, dz=np.asarray(dz, dtype=float),
                species=np.array(names), driver_manifest=manifest, tau=tau,
                atomization=atomization)

    def save_refresh(tag, e):
        keep.update({f'{tag}_{k}': e[k] for k in ('heat', 'production', 'loss', 'ne_out',
                                                  'uncertainty', 'ne_in')})
        keep.update({f'{tag}_source_hash': e['source_hash'], f'{tag}_state_digest': e['state_digest'],
                     f'{tag}_ne_in_hash': e['ne_in_hash'],
                     f'{tag}_chemistry_state_hash': e['chemistry_state_hash']})
    if rec.get('confirmation'):
        c = rec['confirmation'][-1]
        if 'final_state_array' in c:
            ci, ce, fi, fe = confirmed_refreshes(SR, rec)
            keep.update(candidate_state=c['candidate_state_array'],
                        final_state=c['final_state_array'], held=c['held'], fresh=c['fresh'],
                        confirmation_held_hash=c['held_hash'],
                        confirmation_fresh_hash=c['fresh_hash'],
                        confirmation_start_state_hash=c['start_state'],
                        confirmation_final_state_hash=c['final_state'],
                        candidate_refresh_index=ci, final_refresh_index=fi)
            save_refresh('candidate_refresh', ce)
            save_refresh('final_refresh', fe)
    restart = None
    la = rec.get('last_accepted')
    if la is not None:     # what a continuation needs: the accepted pair, n_e and w
        keep.update(last_accepted_iterate=la['iterate'], last_accepted_w=la['w'],
                    last_accepted_held=la['held'], last_accepted_fresh=la['fresh'],
                    last_accepted_state=la['state'], last_accepted_ne=SR.ne_accepted,
                    last_accepted_held_hash=la['held_hash'], last_accepted_fresh_hash=la['fresh_hash'],
                    last_accepted_state_hash=la['state_hash'], last_accepted_sigma=la['sigma'])
        e = SR.entries[la['refresh_count'] - 1] if la.get('refresh_count') else None
        if e is not None and e['source_hash'] == la['fresh_hash']:
            save_refresh('last_accepted_refresh', e)
            keep.update(last_accepted_refresh_index=la['refresh_count'])
        if la['held_gamma'] is not None:
            keep.update(last_accepted_held_gamma=la['held_gamma'])
        if la['fresh_gamma'] is not None:
            keep.update(last_accepted_fresh_gamma=la['fresh_gamma'])
        e = e or {}
        restart = dict(source_hash=la['fresh_hash'], refresh_index=la.get('refresh_count'),
                       chemistry_state_hash=e.get('chemistry_state_hash'),
                       state_digest=e.get('state_digest'), ne_in_hash=e.get('ne_in_hash'),
                       manifest=manifest, restart=SR.restart_accepted)
    if rec.get('applied_source_hash') is not None and str(rec.get('outcome', '')).startswith('confirmed'):
        keep.update(applied_source_hash=rec['applied_source_hash'])
    return keep, restart
