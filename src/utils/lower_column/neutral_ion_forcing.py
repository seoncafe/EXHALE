"""Forcing of Photochem by the ion-chain neutral source (DESIGN_rev8 B6 and the
damped source iteration).

Frozen compiled Photochem v0.9.3 (EvoAtmosphere).  The ion source enters
through EvoAtmosphere.set_rate_fcn, whose callback receives (t, nz, rate)
only: the source is a prescribed array between two refreshes.  A refresh is
refresh(pc) -> (tendency [nz, nq], loss frequency [nz, nq], applied hash),
the d2_pair/neutral_pair.py contract.

Entry points
  solve_control(pc, ...)                  unforced steady state
  solve_forced_damped(pc, refresh, relaxation, ...)
      damped fixed-point iteration on held-source steady states:
      S_0 = 0 (the control); n_m = steady state with S_m held; G_m = refresh
      at n_m; S_{m+1} = S_m + w (G_m - S_m) (optional safeguarded Anderson
      mixing); accepted by the acceptance test of REVIEW_codex_step3.txt
      (addendum): undamped source defect, held and refreshed residuals
      against the drift bound B, final confirmation with one more refresh.
  solve_forced(pc, refresh, ...)          bounded segments of DESIGN_rev8 B6
                                          (held tendency over each segment)
  lagged_loss_experiment(pc, refresh, ...)  EXPERIMENT ONLY: production held,
      loss rewritten as frequency x density after every accepted step
      without re-initialization; returns (state, record), never a hash
      (REVIEW_codex_step3.txt 3: not an implicit right-hand side).

Every installed source is checked for local elemental closure (each layer,
each element, against the gross element flux of the source); an unbalanced
source is refused before it is applied unless the caller passes
allow_unbalanced_source=True, which marks the whole record DIAGNOSTIC.

The column must be a dedicated, caller-owned atmosphere: at entry no custom
rate may be active except one installed by this module; the step and error
budgets and max_dt that the module changes are restored on exit.

Refusals are NumericalCouplingRefusal ("numerical coupling refusal", not a
physical refusal of the wind or of He/H); contract errors raise ValueError;
an unbalanced physical source raises UnbalancedSource.
"""
import copy
import ctypes
import hashlib
import math
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
import numpy as np
from numba import cfunc, types, carray
from numba.extending import intrinsic
from llvmlite import ir
from . import ion_tendency

DEPLETION_FRACTION = 0.1          # c of B6
NONMONOTONE_WINDOW = 5            # backtracking reference: max of the last 5 accepted norms
CONFIRMATION_TOLERANCE = 0.05     # adopted source comparison tolerance (R1 rule)
MAX_HALVINGS = 3
# Start of a continuation at a changed temperature (proposed 2026-11-20;
# whole-layer scaling agreed in REVIEW_codex_start_rule.txt): the saved held
# source S is a guess only.  When the held solve of S fails the positivity
# test in the new column (InvalidTrial: finite densities below -atol
# n_total), a scaled source f S is held from the same state instead (f a
# factor for each layer; f = 1 keeps S):
#   start_rule 'layers' (default): f is halved (1/2, 1/4, 1/8, then 0) in
#     every layer named by the failure's cells (the terminal sequence of
#     rejected steps); when every such layer is already at 0 and some layer
#     is not, one all-zero attempt (the control from the same state) is made
#     and recorded as such;
#   start_rule 'global': f = theta in every layer, theta = 1/2, 1/4, 1/8,
#     then 0 (the zero-ion control).
# The first f whose held solve passes is the start.  A nonfinite held state
# refuses as a numerical failure; no smaller source is tried.  Scaling a
# layer's whole source keeps its elemental closure (closure is
# layer-local).  f S is only an initial guess for the neutral steady solve:
# the damped map, its Anderson history (which begins at the accepted start)
# and the confirmation are unchanged, and no heat, radiation or D2 is
# derived from it.
START_SCALES = (1., 0.5, 0.25, 0.125, 0.)
START_RULES = ('global', 'layers')
PRESSURE_BC = 5                   # photochem_enum.f90:48
VELOCITY_BC, FLUX_BC, DISTRIBUTED_BC = 0, 2, 3
DRIVER_TOLERANCE = 1e-10          # he_ion_chain/column_ion_chain_heating.py:518 (tol), the
                                  # outer-iteration stop on residual, ion change and event
                                  # mismatch (:2056-2059)
ROUNDING = 64*np.finfo(float).eps # rounding of the gross event sums
CANCELLATION_UNCERTAINTY = ion_tendency.CANCELLATION_UNCERTAINTY   # the driver's export factor (step 2e)
EPS = np.finfo(float).eps




class NumericalCouplingRefusal(RuntimeError):
    """Labeled numerical coupling refusal."""
    label = 'numerical coupling refusal'

    def __init__(self, reason, record=None):
        super().__init__(self.label + ': ' + reason)
        self.reason = reason
        self.record = record


class UnbalancedSource(ValueError):
    """An ion source that does not close the elements locally."""


class InvalidTrial(RuntimeError):
    """The held solve of this trial failed the positivity test: the final
    rejected step, after the step halvings, left a finite state with a
    finite density below -atol n_total; the state before the rejected step
    is restored.  Not evidence that no positive steady state exists, nor
    against a coupled solution.  .cells: [(species index, layer, value,
    threshold)] of the finite cells below -atol n_total in the terminal
    sequence of rejected steps (the rejections after the last accepted
    step), the first value seen for each cell.  A nonfinite state is a
    numerical failure, never an InvalidTrial (held_steady_state)."""

    def __init__(self, message, cells=()):
        super().__init__(message)
        self.cells = list(cells)


def applied_source_hash(tendency):
    """Same digest as codex_neutral_chemical_heat.neutral_chemical_heat."""
    arr = np.asarray(tendency, dtype='<f8', order='C')
    digest = hashlib.sha256(repr(arr.shape).encode('ascii') + b'\n')
    digest.update(arr.tobytes())
    return digest.hexdigest()


def state_hash(u):
    return applied_source_hash(np.asarray(u))


# --------------------------------------------------------------------------
# Callbacks reading one shared buffer
# --------------------------------------------------------------------------
@intrinsic
def _float64_pointer(typingctx, address):
    """Pointer to float64 at an integer address (the shared buffer row)."""
    sig = types.CPointer(types.float64)(types.int64)

    def codegen(context, builder, signature, args):
        return builder.inttoptr(args[0], ir.PointerType(ir.DoubleType()))
    return sig, codegen


def _row_callback(address, nz):
    @cfunc(types.void(types.double, types.int32, types.CPointer(types.double)))
    def rate(t, n, pointer):
        source = carray(_float64_pointer(address), (nz,))
        out = carray(pointer, (n,))
        for j in range(n):
            out[j] = source[j] if j < nz else 0.
    return rate


class SharedForcing:
    """Buffer [nq, nz] read by one compiled callback for every species; the
    buffer is written in place only, so the compiled addresses stay valid."""

    def __init__(self, pc):
        self.nq, self.nz = int(pc.dat.nq), int(pc.var.nz)
        self.names = list(pc.dat.species_names[:self.nq])
        self.values = np.zeros((self.nq, self.nz), dtype=np.float64, order='C')
        self.address = self.values.ctypes.data
        self.callbacks = []
        for i, name in enumerate(self.names):
            cb = _row_callback(self.address + 8*i*self.nz, self.nz)
            pc.set_rate_fcn(name, cb)
            self.callbacks.append(cb)

    def install(self, tendency):
        if self.values.ctypes.data != self.address:
            raise RuntimeError('Shared forcing buffer moved')
        self.values[...] = np.asarray(tendency).T

    def held(self):
        return np.ascontiguousarray(self.values.T)


_REGISTRY = {}


def shared_forcing(pc):
    entry = _REGISTRY.get(id(pc))
    if entry is None or entry[0] is not pc:
        entry = (pc, SharedForcing(pc))
        _REGISTRY[id(pc)] = entry
    return entry[1]


def release_forcing(pc):
    entry = _REGISTRY.pop(id(pc), None)
    if entry is not None:
        for name in entry[1].names:
            pc.set_rate_fcn(name, None)


def require_dedicated(pc):
    """No custom rate may act on pc except one installed by this module."""
    if id(pc) in _REGISTRY and _REGISTRY[id(pc)][0] is pc:
        return
    custom = native_readback(pc, pc.wrk.usol.copy())['custom']
    if np.any(custom):
        raise ValueError('the atmosphere carries a preexisting custom forcing; '
                         'use a dedicated caller-owned atmosphere')


# --------------------------------------------------------------------------
# Native readbacks
# --------------------------------------------------------------------------
def native_readback(pc, usol):
    """One production_and_loss pass over all species at usol [nq, nz]:
    custom (signed custom-rate tendency), native_loss (gross destruction by
    all processes but the custom rate), net (native total), gross (sum of
    all production and loss terms), recon (compensated sum of the signed
    terms), all [nz, nq] in cm^-3 s^-1."""
    nq, nz = int(pc.dat.nq), int(pc.var.nz)
    out = {k: np.zeros((nz, nq)) for k in ('custom', 'native_loss', 'net', 'gross', 'recon')}
    for i, name in enumerate(pc.dat.species_names[:nq]):
        pl = pc.production_and_loss(name, usol)
        out['net'][:, i] = pl.net
        prod, loss = np.asarray(pl.production), np.asarray(pl.loss)
        for k, label in enumerate(pl.production_rx):
            if label == 'custom rate':
                out['custom'][:, i] += prod[:, k]
        for k, label in enumerate(pl.loss_rx):
            if label == 'custom rate':
                out['custom'][:, i] -= loss[:, k]
            else:
                out['native_loss'][:, i] += loss[:, k]
        out['gross'][:, i] = np.abs(prod).sum(axis=1) + np.abs(loss).sum(axis=1)
        for j in range(nz):
            out['recon'][j, i] = math.fsum(list(prod[j]) + [-x for x in loss[j]])
    out['custom'][out['custom'] == 0.] = 0.
    return out


def native_custom_tendency(pc, usol):
    return native_readback(pc, usol)['custom']


_NATIVE = {}


def native_boundary(pc):
    """Imposed boundary conditions read from the native object by Codex's
    read-only accessor integration_step1/transport_faces/imposed_boundaries/
    boundary_values.imposed_boundaries (SHA256SUMS 9f6f9cce...): the lower
    and upper types, fixed density, fixed pressure, deposition velocity,
    flux, distributed-flux height, effusion velocity and upper flux; inactive
    fields are zero; nonfinite values refuse.  The values are read as
    imposed (right after the native setter, without a preparation)."""
    if not _NATIVE:
        from .atmospheric_boundaries import imposed_boundaries
        _NATIVE['read'] = imposed_boundaries
    out = _NATIVE['read'](pc)
    return {k: np.array(v, copy=True) for k, v in out.items()}


def column_invariant(pc):
    """Grid, temperature, K_zz, profile, TOA maintenance, spectrum scale and
    the native boundary types and parameters (call after a preparation)."""
    p = pc.var.press_temp_edd_profile
    inv = dict(z=pc.var.z.copy(), dz=pc.var.dz.copy(),
               top=pc.var.top_atmos, bottom=pc.var.bottom_atmos,
               temperature=pc.var.temperature.copy(), edd=pc.var.edd.copy(),
               profile_enabled=p.enabled, profile_mode=p.mode,
               profile_pressure=p.pressure.copy() if p.enabled else None,
               profile_temperature=p.temperature.copy() if p.enabled else None,
               profile_edd=p.edd.copy() if p.enabled else None,
               toa_enabled=pc.var.toa_pressure_maintenance.enabled,
               toa_target=pc.var.toa_pressure_maintenance.target_pressure,
               photon_flux=pc.var.photon_flux.copy(),
               diurnal_fac=pc.var.diurnal_fac,
               photon_scale_factor=pc.var.photon_scale_factor)
    inv.update({'bc_'+k: v for k, v in native_boundary(pc).items()})
    return inv


def check_invariant(pc, before, where):
    after = column_invariant(pc)
    for key, old in before.items():
        new = after[key]
        if not ((old is None and new is None) or np.array_equal(old, new)):
            raise NumericalCouplingRefusal(f'{key} changed ({where})')


def check_mode(pc):
    if pc.var.toa_pressure_maintenance.enabled:
        raise ValueError('requires TOA-pressure maintenance disabled')
    p = pc.var.press_temp_edd_profile
    if p.enabled and p.mode != 1:
        raise ValueError('requires the continuous (mode 1) P-T-K_zz profile or none')
    if not (0 < pc.var.rtol < 1) or pc.var.atol <= 0:
        raise ValueError('Invalid Photochem tolerances')


def finite_state(pc, u):
    return bool(np.isfinite(u).all() and np.isfinite(pc.wrk.density).all())


def negative_beyond_tolerance(pc, u):
    return u < -pc.var.atol*np.asarray(pc.wrk.density)[None, :]


def held_state_validity(pc, u):
    """(finite, negative) of a stepped state: finite when every abundance is
    finite and every total density finite and positive (the tolerance
    -atol n_total is then defined); negative the mask of finite densities
    below -atol n_total (None when not finite)."""
    density = np.asarray(pc.wrk.density, dtype=float)
    finite = bool(np.isfinite(u).all() and np.isfinite(density).all() and np.all(density > 0))
    return finite, (negative_beyond_tolerance(pc, u) if finite else None)


def depth_weighted_difference(dz, a, b):
    """For each species, sum dz|b-a| / max(sum dz|a|, sum dz|b|); two zero
    columns give zero (d2_pair.neutral_pair.source_confirmation)."""
    rel, absolute = np.zeros(a.shape[1]), np.zeros(a.shape[1])
    for i in range(a.shape[1]):
        scale = max(math.fsum(dz*abs(a[:, i])), math.fsum(dz*abs(b[:, i])))
        absolute[i] = math.fsum(dz*abs(a[:, i]-b[:, i]))
        rel[i] = absolute[i]/scale if scale else 0.
    return rel, absolute


# --------------------------------------------------------------------------
# Local elemental closure of a source
# --------------------------------------------------------------------------
def element_closure(pc, tendency, event_gross=None, driver_tolerance=DRIVER_TOLERANCE):
    """Each layer and element: net = sum_s A[a,s] T[j,s] (compensated) against
    the gross element flux of the EVENTS g = sum_s A[a,s] (P[j,s] + L[j,s])
    (event_gross = P + L of the ion driver, [nz, nq]).  The uncertainty of
    the cancellation is u = (driver_tolerance + 64 eps) g: the driver stops
    its outer iteration when residual, ion change and event mismatch are
    below driver_tolerance (relative), and the gross sums are rounded.
    This is a numerical consistency tolerance tied to the driver's stopping
    accuracy, not a rigorous local error bound (that would need the local
    rate-equation residuals and their propagation to the neutral source);
    the tolerance is bound to the driver configuration recorded by the
    caller (record['driver_configuration']).  Nonfinite gross or net sums
    and invalid tolerances refuse before any ratio is formed.
    Balanced when |net| <= u everywhere (g = 0 needs net = 0); a genuine
    imbalance above u refuses.  Without event_gross the gross is formed from
    the net tendencies, g = sum_s A[a,s] |T[j,s]|: a species produced and
    destroyed at nearly equal gross rates (He: ionization against
    recombination and charge transfer back to He) then reads |net|/g = 1
    although its net is a cancellation residual.  Column sums are recorded
    separately and do not decide.  The net is never altered here."""
    comp = np.asarray(pc.dat.species_composition, dtype=float)[:, :int(pc.dat.nq)]
    dz = np.asarray(pc.var.dz, dtype=float)
    atoms = list(pc.dat.atoms_names)
    nz = tendency.shape[0]
    net = np.zeros((nz, len(atoms)))
    gross = np.zeros_like(net)
    basis = 'net tendencies' if event_gross is None else 'driver events'
    if isinstance(driver_tolerance, bool) or not (np.isfinite(driver_tolerance)
                                                  and 0. < driver_tolerance < 1e-3):
        raise ValueError(f'invalid driver tolerance {driver_tolerance!r}')
    overflow = False
    with np.errstate(over='ignore', invalid='ignore'):
        for a in range(len(atoms)):
            terms = tendency*comp[a][None, :]
            if event_gross is None:
                gross[:, a] = np.abs(terms).sum(axis=1)
            else:
                gross[:, a] = (np.asarray(event_gross)*comp[a][None, :]).sum(axis=1)
            for j in range(nz):
                try:
                    net[j, a] = math.fsum(terms[j])
                except OverflowError:
                    overflow = True
    if overflow or not (np.isfinite(gross).all() and np.isfinite(net).all()):
        raise UnbalancedSource('nonfinite gross or net element flux (overflow in P + L or in '
                               'the element weighting)')
    tol = driver_tolerance + ROUNDING
    ratio = np.divide(np.abs(net), gross, out=np.where(net != 0, np.inf, 0.), where=gross > 0)
    j, a = np.unravel_index(int(np.argmax(ratio)), ratio.shape)
    column = {atom: (math.fsum(net[:, k]*dz), math.fsum(gross[:, k]*dz))
              for k, atom in enumerate(atoms)}
    return dict(balanced=bool(np.all(ratio <= tol)), tolerance=tol, basis=basis,
                worst_ratio=float(ratio[j, a]), worst_layer=int(j), worst_element=atoms[a],
                failing_cells=int((ratio > tol).sum()), column=column,
                largest_net={atom: float(np.abs(net[:, k]).max()) for k, atom in enumerate(atoms)})


def check_source(pc, tendency, rec, where, event_gross=None):
    """Local closure of a source before it is installed.  The source is applied
    as computed: a cancellation residual below the uncertainty is installed
    unchanged and recorded with its size (largest |net| for each element,
    column net), never zeroed by hand."""
    if not np.isfinite(tendency).all():
        raise ValueError(f'nonfinite source ({where})')
    if event_gross is not None and np.ndim(event_gross) == 3:
        event_gross = event_gross[0]
    closure = element_closure(pc, tendency, event_gross,
                              rec.get('driver_tolerance', DRIVER_TOLERANCE))
    rec.setdefault('element_closure', []).append(dict(where=where, **{
        k: closure[k] for k in ('balanced', 'basis', 'tolerance', 'worst_ratio', 'worst_layer',
                                'worst_element', 'failing_cells', 'largest_net')},
        column_net={a: v[0] for a, v in closure['column'].items()}))
    if not closure['balanced']:
        if not rec.get('allow_unbalanced_source'):
            raise UnbalancedSource(
                f'source not elementally balanced in layer {closure["worst_layer"]} '
                f'({closure["worst_element"]}: |net|/gross {closure["worst_ratio"]:.3e} > '
                f'{closure["tolerance"]:.3e}, gross from the {closure["basis"]}) ({where})')
        rec['DIAGNOSTIC'] = True
    return closure


# --------------------------------------------------------------------------
# Residual test of the addendum (REVIEW_codex_step3.txt, item 3)
# --------------------------------------------------------------------------
def residual_test(pc, u, held, transport_time, fresh=None, atomization=None):
    """Held residual F_native(n) + S_held and, with fresh, the refreshed
    residual F_native(n) + S_fresh on every evolved cell, against
    B_ji = (atol n_total,j + rtol |n_ji|)/tau_j with the resolution
    eta_ji = |native net - compensated reconstruction| + 16 eps x gross.
    A cell passes when |F| + eta <= B, fails when |F| - eta > B, and is
    unresolved otherwise.  The fresh residual is verified against a native
    evaluation with the fresh source installed at the same composition.
    The held source must be installed on pc on entry; it is on exit.
    Constrained cells: the bottom layer of a species with a fixed lower
    density or pressure (DensityBC 4, PressureBC 5) is not evolved freely;
    its native equation carries the realized boundary exchange, which takes
    up every other term (its net is zero by construction), so those cells
    are excluded from the classification and the imposed condition is
    reported separately by the caller (constrained_bottom)."""
    forcing = shared_forcing(pc)
    if applied_source_hash(forcing.held()) != applied_source_hash(held):
        raise ValueError('residual_test: held source not installed')
    rb = native_readback(pc, u)
    if applied_source_hash(rb['custom']) != applied_source_hash(held):
        raise NumericalCouplingRefusal('native readback differs from the held source')
    density = np.asarray(pc.wrk.density, dtype=float)
    tau = np.asarray(transport_time, dtype=float)
    if tau.shape != density.shape or not np.all(np.isfinite(tau) & (tau > 0)):
        raise ValueError('transport times must be positive and finite on every layer')
    B = (pc.var.atol*density[:, None] + pc.var.rtol*np.abs(u.T))/tau[:, None]
    eta = np.abs(rb['net'] - rb['recon']) + 16.*EPS*rb['gross']
    f_native = rb['net'] - rb['custom']
    bc = native_boundary(pc)
    constrained = np.zeros_like(B, dtype=bool)
    constrained[0, :] = np.isin(bc['lower_type'], (4, PRESSURE_BC))
    out = {'B_min': float(B.min()), 'tau_min': float(tau.min()), 'tau_max': float(tau.max()),
           'constrained_cells': int(constrained.sum())}
    cases = [('held', f_native + held, eta)]
    if fresh is not None:
        f_fresh = f_native + fresh
        try:
            forcing.install(fresh)
            rb2 = native_readback(pc, u)
        finally:
            forcing.install(held)
        eta2 = np.abs(rb2['net'] - rb2['recon']) + 16.*EPS*rb2['gross']
        mismatch = np.where(constrained, 0., np.abs(rb2['net'] - f_fresh))
        out['fresh_native_check_max_over_eta'] = float(np.max(mismatch/(eta + eta2 + 1e-300)))
        if np.any(mismatch > 2.*(eta + eta2) + 16.*EPS*np.abs(fresh)):
            raise NumericalCouplingRefusal('refreshed residual differs from the native evaluation '
                                           'with the fresh source installed')
        cases.append(('fresh', f_fresh, np.maximum(eta, eta2)))
    names = list(pc.dat.species_names[:pc.dat.nq])
    dz = np.asarray(pc.var.dz, dtype=float)
    for label, F, e in cases:
        # constrained cells are decided by their imposed condition (checked by
        # the stepper after every step), not by the differential equation
        a = np.where(constrained, 0., np.abs(F))
        passed = constrained | (a + e <= B)
        failed = ~constrained & (a - e > B)
        q = a/B
        order = np.argsort(q.ravel())[::-1][:2]
        worst = []
        for k in order:
            j, i = np.unravel_index(int(k), q.shape)
            worst.append(dict(species=names[i], layer=int(j), F=float(F[j, i]), B=float(B[j, i]),
                              eta=float(e[j, i]), ratio=float(q[j, i])))
        r = dict(status='pass' if passed.all() else ('fail' if failed.any() else 'unresolved'),
                 max_F_over_B=float(q.max()),
                 # (|F| + eta)/B, the quantity the pass test uses (eta included)
                 max_resolved_over_B=float(np.where(constrained, 0., (a + e)/B).max()),
                 failed_cells=int(failed.sum()),
                 unresolved_cells=int((~passed & ~failed).sum()), worst=worst)
        if atomization is not None:
            h = np.abs(np.asarray(atomization, dtype=float))[None, :]
            local = (h*a).sum(axis=1)
            r['energy_local_erg_cm3_s'] = local
            r['energy_column_erg_cm2_s'] = math.fsum(local*dz)
            r['energy_noise_column_erg_cm2_s'] = math.fsum((h*e).sum(axis=1)*dz)
        out[label] = r
    return out


# --------------------------------------------------------------------------
# Stepping with aggregate budgets
# --------------------------------------------------------------------------
@dataclass
class Totals:
    steps: int = 0
    errors: int = 0
    refreshes: int = 0
    rejections: int = 0
    clock: float = 0.
    wall_start: float = field(default_factory=time.monotonic)


KB = 1.380649e-16


def imposed_lower_condition(pc, imposed_lower_density=None):
    """The imposed lower-boundary conditions to verify on the bottom cell,
    with the values read by the native accessor: DensityBC (4) the fixed
    density, PressureBC (5) n k T = the fixed pressure.  A caller record
    (imposed_lower_density, e.g. the adapter input record) is optional; when
    given, each of its values must be finite, positive and equal to the
    accessor's value of a DensityBC species.  Distributed-flux and other
    boundaries have no bottom-cell condition; their parameters are bound by
    the invariant.  Returns [(index, kind, value)]."""
    bc = native_boundary(pc)
    names = list(pc.dat.species_names[:pc.dat.nq])
    given = dict(imposed_lower_density or {})
    out = []
    for i, name in enumerate(names):
        kind = int(bc['lower_type'][i])
        if kind == 4:
            value = float(bc['lower_fix_den'][i])
            if name in given:
                v = float(given.pop(name))
                if not (np.isfinite(v) and v > 0) or v != value:
                    raise ValueError(f'{name}: input-record density {v!r} differs from the '
                                     f'native fixed density {value!r}')
            out.append((i, 'density', value))
        elif kind == PRESSURE_BC:
            out.append((i, 'pressure', float(bc['lower_fix_press'][i])))
    if given:
        raise ValueError(f'imposed_lower_density given for species without DensityBC: {sorted(given)}')
    for i, kind, value in out:
        if not (np.isfinite(value) and value > 0):
            raise ValueError(f'invalid imposed lower {kind} {value!r} for {names[i]}')
    return out


def check_imposed(pc, u, imposed, where):
    """Bottom cells against the imposed values (1e-12 relative).  The imposed
    value itself must be finite and positive (a NaN or infinite value would
    otherwise pass a finite cell)."""
    T0 = float(pc.var.temperature[0])
    for i, kind, value in imposed:
        if not (np.isfinite(value) and value > 0):
            raise NumericalCouplingRefusal(f'invalid imposed lower {kind} {value!r} ({where})')
        x = u[i, 0] if kind == 'density' else u[i, 0]*KB*T0
        if not np.isfinite(x) or abs(x - value) > 1e-12*abs(value):
            raise NumericalCouplingRefusal(
                f'imposed lower {kind} of {pc.dat.species_names[i]} not met: {x:.6e} against '
                f'{value:.6e} ({where})')


class _Stepper:
    def __init__(self, pc, totals, step_budget, error_budget, wall_budget,
                 imposed_lower_density=None):
        self.pc, self.t = pc, totals
        self.step_budget, self.error_budget = int(step_budget), int(error_budget)
        self.wall_budget = float(wall_budget)
        pc.production_and_loss(pc.dat.species_names[0], pc.wrk.usol.copy())
        self.shape = column_invariant(pc)
        self.imposed = imposed_lower_condition(pc, imposed_lower_density)
        check_imposed(pc, pc.wrk.usol, self.imposed, 'at entry')

    def wall(self):
        return time.monotonic() - self.t.wall_start

    def check_budget(self):
        if self.t.steps >= self.step_budget:
            raise NumericalCouplingRefusal(f'aggregate step budget {self.step_budget} exhausted')
        if self.t.errors >= self.error_budget:
            raise NumericalCouplingRefusal(f'aggregate error budget {self.error_budget} exhausted')
        if self.wall() > self.wall_budget:
            raise NumericalCouplingRefusal(f'wall-time budget {self.wall_budget:g} s exhausted')

    def restart(self, usol, max_dt):
        self.check_budget()
        pc = self.pc
        pc.var.max_dt = max_dt
        pc.var.nsteps_before_giveup = self.step_budget - self.t.steps
        pc.var.nerrors_before_giveup = self.error_budget - self.t.errors
        pc.initialize_robust_stepper(usol)
        check_imposed(pc, pc.wrk.usol, self.imposed, 'at re-initialization')
        if not np.array_equal(pc.wrk.usol, usol):
            raise NumericalCouplingRefusal('re-initialization did not restore the state exactly')
        check_invariant(pc, self.shape, 'at re-initialization')

    def step(self):
        self.check_budget()
        pc = self.pc
        ns, ne, tn = pc.wrk.nsteps_total, pc.wrk.nerrors_total, pc.wrk.tn
        try:
            give_up, converged = pc.robust_step()
        except Exception as exc:
            raise NumericalCouplingRefusal('robust_step raised: ' + str(exc)) from exc
        ds, de = pc.wrk.nsteps_total - ns, pc.wrk.nerrors_total - ne
        if ds < 0 or de < 0:
            raise NumericalCouplingRefusal('Photochem step counters decreased inside robust_step')
        self.t.steps += ds
        self.t.errors += de
        check_invariant(pc, self.shape, 'after robust_step')
        if np.isfinite(pc.wrk.usol).all():
            check_imposed(pc, pc.wrk.usol, self.imposed, 'after robust_step')
        return give_up, converged, pc.wrk.tn - tn, ds, de


class _Settings:
    """Saves and restores the Photochem settings the module changes."""
    KEYS = ('max_dt', 'nsteps_before_giveup', 'nerrors_before_giveup')

    def __init__(self, pc):
        self.pc = pc
        self.saved = {k: getattr(pc.var, k) for k in self.KEYS}

    def restore(self):
        for k, v in self.saved.items():
            setattr(self.pc.var, k, v)


# --------------------------------------------------------------------------
# Control
# --------------------------------------------------------------------------
def solve_control(pc, *, step_budget=100000, error_budget=100, wall_budget=86400.,
                  imposed_lower_density=None, record=None):
    """Unforced steady state from the state pc holds: Photochem's convergence
    flag (elapsed-time cutoff refused), finiteness and positivity of
    accepted states, invariants and budgets.  A buffer of this module on pc
    is zeroed; any other custom rate refuses.  Returns the record."""
    check_mode(pc)
    require_dedicated(pc)
    if id(pc) in _REGISTRY:
        shared_forcing(pc).install(np.zeros((pc.var.nz, pc.dat.nq)))
    settings = _Settings(pc)
    totals = Totals()
    rec = record if record is not None else {}
    rec.update(kind='control', step_budget=step_budget, error_budget=error_budget,
               wall_budget=wall_budget)
    try:
        st = _Stepper(pc, totals, step_budget, error_budget, wall_budget, imposed_lower_density)
        u0 = pc.wrk.usol.copy()
        st.restart(u0, float(settings.saved['max_dt']))
        while True:
            pre = pc.wrk.usol.copy()
            give_up, converged, dt, _, _ = st.step()
            totals.clock += dt
            u = pc.wrk.usol
            if give_up:
                raise NumericalCouplingRefusal('Photochem gave up (budget)')
            if not finite_state(pc, u) or negative_beyond_tolerance(pc, u).any():
                st.restart(pre, float(pc.var.max_dt))
                raise NumericalCouplingRefusal('control state nonfinite or below the negative tolerance')
            if converged:
                if pc.wrk.tn > pc.var.equilibrium_time:
                    raise NumericalCouplingRefusal('elapsed-time cutoff, not a measured convergence')
                break
    except NumericalCouplingRefusal as exc:
        rec['outcome'] = 'refused: ' + exc.reason
        exc.record = rec
        raise
    finally:
        rec.update(steps=totals.steps, errors=totals.errors, clock=totals.clock,
                   wall=time.monotonic()-totals.wall_start,
                   longdy=float(pc.wrk.longdy), longdydt=float(pc.wrk.longdydt))
        settings.restore()
    if np.any(native_custom_tendency(pc, pc.wrk.usol.copy())):
        raise ValueError('Control has a custom source')
    rec['outcome'] = 'converged'
    rec['state'] = pc.wrk.usol.copy()
    return rec


# --------------------------------------------------------------------------
# Held-source steady state (one trial of the damped iteration)
# --------------------------------------------------------------------------
def _validated_refresh(pc, refresh, totals, refresh_budget, nz, nq, rec, where, raw=None):
    """raw: optional dict filled with the refresh's production, loss and
    cancellation uncertainty (validated, [nz, nq])."""
    if totals.refreshes >= refresh_budget:
        raise NumericalCouplingRefusal(f'refresh budget {refresh_budget} exhausted')
    out = refresh(pc)
    totals.refreshes += 1
    uncertainty = None
    if len(out) == 6:
        tendency, frequency, digest, production, loss, uncertainty = out
    elif len(out) == 5:
        tendency, frequency, digest, production, loss = out
    elif len(out) == 3:
        (tendency, frequency, digest), production, loss = out, None, None
    else:
        raise ValueError('refresh returns (tendency, frequency, hash[, production, loss'
                         '[, cancellation uncertainty]])')
    if uncertainty is None and rec.get('require_cancellation_uncertainty'):
        raise ValueError('strict use: the refresh carries no cancellation uncertainty')
    frequency = np.array(frequency, dtype=np.float64, copy=True)
    if frequency.shape != (nz, nq) or not np.isfinite(frequency).all():
        raise ValueError(f'refresh loss frequency must be finite, shape {(nz, nq)}')
    if np.any(frequency < 0):
        raise ValueError('negative loss frequency')
    tendency, gamma = ion_tendency.check_refresh_arrays(
        tendency, production, loss, uncertainty, nz, nq,
        bool(rec.get('require_cancellation_uncertainty')))
    tendency[tendency == 0.] = 0.
    if applied_source_hash(tendency) != digest:
        raise ValueError('refresh hash does not belong to its tendency')
    check_source(pc, tendency, rec, where, gamma)
    if raw is not None:
        raw.update(production=np.array(production, dtype=np.float64, copy=True),
                   loss=np.array(loss, dtype=np.float64, copy=True),
                   uncertainty=None if uncertainty is None else
                   np.array(uncertainty, dtype=np.float64, copy=True))
    return tendency, frequency, digest, gamma


def _install(pc, tendency, u, where, st=None):
    """Install, read back by hash (a preparation at u), check invariants."""
    shared_forcing(pc).install(tendency)
    rb = native_readback(pc, u)
    if applied_source_hash(rb['custom']) != applied_source_hash(tendency):
        raise NumericalCouplingRefusal('native custom-rate readback differs from the installed '
                                       'forcing ' + where)
    if st is not None:
        check_invariant(pc, st.shape, 'after refresh and installation ' + where)
    return rb


def held_steady_state(pc, st, source, u_start, transport_time, *, rec_trial,
                      max_halvings=MAX_HALVINGS, residual_every=300, max_evaluations=6,
                      atomization=None):
    """Steady state of the native system with `source` held (installed and
    read back by the caller): restart from u_start with Photochem's own
    max_dt; a step leaving a nonfinite state (abundances, or total density
    not finite and positive) or a finite density below -atol n_total is
    rolled back to the state before it, the step cap set to half the
    rejected step, and retried; a fourth rejection at one state restores
    that state and raises InvalidTrial when that final rejected step was
    finite (a positivity failure, with the finite negative cells of the
    terminal sequence) and NumericalCouplingRefusal when it was nonfinite
    (a numerical failure: no smaller source is tried).  Photochem's convergence flag only
    triggers the held residual test; if it fails or is unresolved the solve
    restarts from the current state (tn reset; the same source) and repeats,
    at most max_evaluations times (then a refusal)."""
    default_dt = rec_trial['default_max_dt']
    cap = default_dt
    st.restart(u_start, cap)
    halvings = 0
    evaluations = []
    rec_trial['evaluations'] = evaluations
    while True:
        pre = pc.wrk.usol.copy()
        pre_clock = st.t.clock
        give_up, converged, dt, ds, de = st.step()
        rec_trial['steps'] = rec_trial.get('steps', 0) + ds
        if give_up:
            raise NumericalCouplingRefusal('Photochem gave up (aggregate budget)')
        un = pc.wrk.usol
        finite, negative = held_state_validity(pc, un)
        if not finite or negative.any():
            if halvings == 0:
                cells = {}               # the terminal sequence of rejected steps
            if finite:
                for i, j in zip(*np.nonzero(negative)):
                    cells.setdefault((int(i), int(j)), (float(un[i, j]), float(
                        -pc.var.atol*np.asarray(pc.wrk.density, dtype=float)[j])))
            halvings += 1
            st.t.rejections += 1
            rec_trial['rejections'] = rec_trial.get('rejections', 0) + 1
            st.t.clock = pre_clock
            if halvings > max_halvings:
                st.restart(pre, cap)
                if not finite:
                    raise NumericalCouplingRefusal(
                        f'held solve: nonfinite state (abundances or total density) after '
                        f'{max_halvings} halvings; a numerical failure, not a positivity test')
                raise InvalidTrial(f'held solve failed the positivity test after {max_halvings} '
                                   f'halvings', [(i, j, v, t) for (i, j), (v, t) in sorted(cells.items())])
            cap = 0.5*dt if dt > 0 else 0.5*cap
            st.restart(pre, cap)
            continue
        halvings = 0
        st.t.clock += dt
        if converged:
            if pc.wrk.tn > pc.var.equilibrium_time:
                raise NumericalCouplingRefusal('elapsed-time cutoff, not a measured convergence')
            u = pc.wrk.usol.copy()
            res = residual_test(pc, u, source, transport_time, atomization=atomization)
            evaluations.append(dict(tn=float(pc.wrk.tn), status=res['held']['status'],
                                    max_F_over_B=res['held']['max_F_over_B'],
                                    worst=res['held']['worst']))
            if res['held']['status'] == 'pass':
                rec_trial['held_residual'] = res['held']
                return u
            if len(evaluations) >= max_evaluations:
                raise NumericalCouplingRefusal(
                    f'held residual {res["held"]["status"]} after {max_evaluations} evaluations '
                    f'(max |F|/B {res["held"]["max_F_over_B"]:.3e})')
            st.restart(u, default_dt)
            cap = default_dt


# --------------------------------------------------------------------------
# Damped fixed-point iteration
# --------------------------------------------------------------------------
def source_defect(dz, held, fresh, gamma_held=None, gamma_fresh=None,
                  tolerance=CONFIRMATION_TOLERANCE, detail=False):
    """Undamped source defect of each species with the driver's cancellation
    uncertainty applied LAYER BY LAYER: in each layer the resolved defect is
    e_js = max(0, |fresh - held| - U_held - U_fresh) (a lower estimate of the
    resolved absolute defect by the triangle inequality), U the absolute
    cancellation uncertainty exported by the driver (64 eps x (P + L)); for a
    held source made of several refreshes the same combination with absolute
    coefficients.  R_s = sum_j dz e_js is compared with tolerance M_s,
    M_s = max(sum dz |held|, sum dz |fresh|): a species passes when
    R_s <= tolerance M_s.  The allowance of one layer never excuses a defect
    resolved in another (a column-pooled U would).  Returns (excess, raw, D,
    U, passed), excess_s = R_s/M_s (inf when M_s = 0 and R_s > 0), raw_s =
    D_s/M_s with D_s = sum dz |fresh - held|, U_s = sum dz (U_held + U_fresh);
    detail=True adds R and the worst contributing layer of each species."""
    raw, D = depth_weighted_difference(dz, held, fresh)
    nz, nq = held.shape
    Uloc = np.zeros((nz, nq))
    for g in (gamma_held, gamma_fresh):
        if g is not None:
            Uloc = Uloc + np.asarray(g)[1]
    local = np.maximum(np.abs(fresh - held) - Uloc, 0.)*dz[:, None]
    R = np.array([math.fsum(local[:, i]) for i in range(nq)])
    U = np.array([math.fsum(Uloc[:, i]*dz) for i in range(nq)])
    M = np.array([max(math.fsum(dz*abs(held[:, i])), math.fsum(dz*abs(fresh[:, i])))
                  for i in range(nq)])
    if not (np.isfinite(R).all() and np.isfinite(M).all() and np.isfinite(U).all()):
        raise ValueError('nonfinite source defect')
    excess = np.divide(R, M, out=np.where(R > 0, np.inf, 0.), where=M > 0)
    passed = R <= tolerance*M
    if detail:
        return excess, raw, D, U, passed, R, np.argmax(local, axis=0)
    return excess, raw, D, U, passed


def _defect_norm(dz, held, fresh, gamma_held=None, gamma_fresh=None):
    excess, raw, D, U, _ = source_defect(dz, held, fresh, gamma_held, gamma_fresh)
    return excess, D, float(excess.max()), raw, U


def _scaled_norm(dz, D, sigma):
    """Global defect norm for the backtracking: sum_js dz_j |D_js| / sigma with
    sigma = sum_js dz_j |G_0,js| fixed from the first refresh (molecules
    cm^-2 s^-1 relative).  A maximum over species normalized by each
    species' own source is not used: a trace species whose ion loss responds
    to the other species' sources (CO2 on the real column) has a defect
    growing with w on the first step although the coupled defect falls."""
    return float((np.abs(D)*dz[:, None]).sum()/sigma)


ANDERSON_RCOND = 1e-8          # discard when s_min <= 1e-8 s_max (REVIEW_codex_r6.txt 3)
# Discard when sum |b_i| > 12 (option B, accepted by Codex after the strict_aa2
# run).  For consecutive signed residuals d and q d (0 < q < 1) the cancelling
# affine weights are (-q, 1)/(1 - q), sum |b| = (1 + q)/(1 - q); the plain
# contraction measured on the real column late in strict_aa2 is q = 0.81, which
# needs 9.53 (the earlier cap 8 admitted q <= 7/9 and discarded every proposal
# from its trial 3 on); 12 admits q up to 11/13 and still bounds the
# amplification of the largest stored allowance in one proposal to 12 for
# 0 <= w <= 1.  An experimental guard, not an error bound on the physical map;
# the SVD rank test, the propagated allowance, the exact-refresh decrease,
# positivity, rollback and the final confirmation are unchanged.
ANDERSON_COEFFICIENT_BOUND = 12.
ANDERSON_SUM_TOLERANCE = 32.*np.finfo(float).eps   # |sum b_i - 1| <= 32 eps max(1, sum |b_i|)


def anderson_proposal(history, w, weights, depth):
    """Depth-limited Anderson proposal from accepted exact points only
    (REVIEW_codex_r6.txt, Anderson items 1-3).

    history: chronological accepted points {S, G, gS, gG} (held and fresh
    sources and their [event gross, cancellation uncertainty] pairs).  With
    the last m + 1 points (m <= depth), D_i = G_i - S_i and
    H_i = (1 - w) S_i + w G_i; gamma is the weighted least-squares fit of D_m
    by the columns D_(i+1) - D_i (weights: the fixed layer weights), solved
    by SVD.  Affine weights b: depth 2 (gamma_0, gamma_1 - gamma_0,
    1 - gamma_1); depth 1 (gamma_0, 1 - gamma_0).  Proposal S = sum b_i H_i;
    its pair gamma = sum_i [|b_i (1 - w)| gS_i + |b_i w| gG_i] (the same
    nonnegative coefficients on the gross rates and on the stored
    allowances, earlier mixing included: a triangle bound conditional on the
    fitted coefficients).  Discarded (returns None with the reason) when:
    fewer than two points; nonfinite inputs or outputs; the weighted matrix
    is rank deficient or s_min <= 1e-8 s_max; sum |b_i| > 12; |sum b_i - 1| >
    32 eps max(1, sum |b_i|); the predicted weighted residual
    ||W (D_m - dD gamma)|| does not decrease from ||W D_m||.  The record
    holds b, sum |b|, the singular values and both residuals."""
    pts = history[-(depth + 1):]
    info = dict(points=len(pts))
    if len(pts) < 2:
        info['reason'] = 'fewer than two accepted points'
        return None, None, info
    D = [p['G'] - p['S'] for p in pts]
    H = [(1. - w)*p['S'] + w*p['G'] for p in pts]
    Wt = np.asarray(weights)
    A = np.column_stack([((D[k + 1] - D[k])*Wt).ravel() for k in range(len(D) - 1)])
    y = (D[-1]*Wt).ravel()
    if not (np.isfinite(A).all() and np.isfinite(y).all()):
        info['reason'] = 'nonfinite history'
        return None, None, info
    Um, sv, Vt = np.linalg.svd(A, full_matrices=False)
    info['singular_values'] = sv.tolist()
    if sv.size == 0 or not np.isfinite(sv).all() or sv.max() == 0. or sv.min() <= ANDERSON_RCOND*sv.max():
        info['reason'] = 'rank deficient or ill-conditioned history'
        return None, None, info
    gamma = Vt.T @ ((Um.T @ y)/sv)
    if len(gamma) == 2:
        b = np.array([gamma[0], gamma[1] - gamma[0], 1. - gamma[1]])
    else:
        b = np.array([gamma[0], 1. - gamma[0]])
    info.update(gamma=gamma.tolist(), b=b.tolist(), sum_abs_b=float(np.abs(b).sum()))
    r_last = float(np.linalg.norm(y))
    r_pred = float(np.linalg.norm(y - A @ gamma))
    info.update(predicted_residual=r_pred, last_residual=r_last)
    if not np.isfinite(b).all() or not np.isfinite(r_pred):
        info['reason'] = 'nonfinite coefficients'
        return None, None, info
    if np.abs(b).sum() > ANDERSON_COEFFICIENT_BOUND:
        info['reason'] = 'sum |b| above the bound'
        return None, None, info
    if abs(b.sum() - 1.) > ANDERSON_SUM_TOLERANCE*max(1., float(np.abs(b).sum())):
        info['reason'] = 'affine weights do not sum to one'
        return None, None, info
    if not r_pred < r_last:
        info['reason'] = 'no predicted decrease of the weighted residual'
        return None, None, info
    S_new = sum(bi*Hi for bi, Hi in zip(b, H))
    if any(p['gS'] is None or p['gG'] is None for p in pts):
        g_new = None
    else:
        g_new = sum(abs(bi*(1. - w))*p['gS'] + abs(bi*w)*p['gG'] for bi, p in zip(b, pts))
    if not np.isfinite(S_new).all() or (g_new is not None and not np.isfinite(g_new).all()):
        info['reason'] = 'nonfinite proposal or bound'
        return None, None, info
    info['reason'] = 'proposed'
    return S_new, g_new, info


def anderson_summary(info):
    """b, sum |b|, singular values and residuals of an attempt, as text."""
    parts = []
    if 'b' in info:
        parts.append(f'b {[round(x, 4) for x in info["b"]]} sum|b| {info["sum_abs_b"]:.3f}')
    if 'singular_values' in info:
        parts.append(f'singular values {[float(f"{x:.3e}") for x in info["singular_values"]]}')
    if 'predicted_residual' in info:
        parts.append(f'predicted {info["predicted_residual"]:.3e} last {info["last_residual"]:.3e}')
    return ', '.join(parts) or 'no fit'


def zero_pair(nz, nq):
    """[event gross, cancellation uncertainty] of the zero source (the control)."""
    return np.zeros((2, nz, nq))


def check_pair(gamma, nz, nq, where, rtol=1e-10):
    """A held source's [event gross, cancellation uncertainty] pair: shape
    (2, nz, nq), finite, nonnegative, and an allowance equal to 64 eps times
    the gross (exactly for one refresh; to accumulation roundoff, rtol, for
    a combination with absolute coefficients); exactly zero at zero gross.
    A historical two-dimensional all-zero array is recognized as the
    control's zero pair."""
    g = np.asarray(gamma, dtype=np.float64)
    if g.ndim == 2 and g.shape == (nz, nq) and not np.any(g):
        return zero_pair(nz, nq)
    if g.shape != (2, nz, nq) or not np.isfinite(g).all() or np.any(g < 0):
        raise ValueError(f'{where}: pair must be finite, nonnegative, shape {(2, nz, nq)}')
    expected = CANCELLATION_UNCERTAINTY*g[0]
    if np.any(np.abs(g[1] - expected) > rtol*expected) or np.any(g[1][expected == 0.] != 0.):
        raise ValueError(f'{where}: allowance differs from 64 eps x its gross')
    return g


# --------------------------------------------------------------------------
# Retained-state callback (inexact outer iteration, integration_step4/
# DESIGN_inexact.txt section 4; REVIEW_claude_inexact_design_r2.txt items 1-12)
# --------------------------------------------------------------------------
MODES = ('work', 'strict')
RETAINED_ACTIONS = {'placement': ('CONTINUE', 'REGRID'),
                    'thermal': ('CONTINUE', 'WORK_READY', 'REQUEST_STRICT')}
WORK_ONLY_ACTIONS = ('WORK_READY', 'REQUEST_STRICT')


class RetainedStateChanged(RuntimeError):
    """A retained-state callback changed the live state, the installed
    source or the electron guess (fatal; not a NumericalCouplingRefusal)."""


def _retained_call(on_retained, *, phase, mode, pc, held, held_gamma, grid_id, iterate,
                   resets, rec, wall, fresh=None):
    """One callback on a retained state: validation, the N1 check (state
    hash and installed-source readback hash before and after), the record.
    Returns (action, diagnostics).  An exception of the callback propagates
    unchanged, marked from_on_retained = True."""
    if phase not in RETAINED_ACTIONS:
        raise ValueError(f'on_retained phase {phase!r}: one of {tuple(RETAINED_ACTIONS)}')
    if mode not in MODES:
        raise ValueError(f'on_retained mode {mode!r}: one of {MODES}')
    if (phase == 'placement') != (fresh is None):
        raise ValueError('on_retained: fresh is given in the thermal phase only')
    u0 = pc.wrk.usol.copy()
    before = (state_hash(u0), applied_source_hash(native_custom_tendency(pc, u0)))
    if before[1] != applied_source_hash(held):
        raise RetainedStateChanged('installed source differs from the held source before the '
                                   f'{phase} call')
    kw = dict(phase=phase, mode=mode, pc=pc, held=held, held_gamma=held_gamma, ne=None,
              restart_identity=None, grid_id=grid_id, iterate=iterate, resets=resets)
    if fresh is not None:
        kw['fresh'] = fresh
    t0 = wall()
    try:
        out = on_retained(**kw)
    except BaseException as exc:
        exc.from_on_retained = True
        raise
    u1 = pc.wrk.usol.copy()
    after = (state_hash(u1), applied_source_hash(native_custom_tendency(pc, u1)))
    if after != before:
        raise RetainedStateChanged(f'the {phase} callback changed the '
                                   + ('state' if after[0] != before[0] else 'installed source'))
    if not (isinstance(out, tuple) and len(out) == 2 and isinstance(out[0], str)
            and (out[1] is None or isinstance(out[1], dict))):
        raise ValueError('on_retained returns (action, diagnostics dict or None)')
    action, diagnostics = out
    if action not in RETAINED_ACTIONS[phase]:
        raise ValueError(f'on_retained action {action!r} in phase {phase!r}: one of '
                         f'{RETAINED_ACTIONS[phase]}')
    if mode == 'strict' and action in WORK_ONLY_ACTIONS:
        raise ValueError(f'on_retained action {action} is allowed in work mode only')
    rec.setdefault('retained_calls', []).append(dict(phase=phase, mode=mode, iterate=iterate,
                                                     grid_id=grid_id, action=action,
                                                     diagnostics=diagnostics,
                                                     wall_before=t0, wall_after=wall()))
    return action, diagnostics


def solve_forced_damped(pc, refresh, relaxation, *, transport_time, adaptive=True,
                        anderson_depth=0, confirmation_tolerance=CONFIRMATION_TOLERANCE,
                        minimum_relaxation=1e-4, iteration_budget=200, refresh_budget=400,
                        step_budget=2000000, error_budget=500, wall_budget=86400.,
                        confirmation_reserve=0., allow_unbalanced_source=False,
                        atomization=None, driver_tolerance=DRIVER_TOLERANCE,
                        imposed_lower_density=None, max_confirmations=5,
                        driver_configuration=None, on_accept=None, confirmation_refresh=None,
                        require_cancellation_uncertainty=False, start=None,
                        start_scales=START_SCALES, start_rule='layers', on_retained=None,
                        mode='strict', grid_id=None, track=(), record=None, log=print):
    """Damped source iteration (acceptance test of
    the addendum of REVIEW_codex_step3.txt).

    Start: S_0 = 0, the first held solve is the undisturbed control; or, with
    start = {held, held_gamma, iterate, label}, a CONTINUATION: the first held
    solve is that of the saved accepted held source from the state pc holds
    (the saved accepted state), and the exact map is re-evaluated there (one
    refresh), which pairs the held source with a fresh source of this run.
    Either first point is accepted as the start of the history.
    Start rule of a continuation (start_rule, start_scales; see START_RULES):
    when the held solve of the saved source S fails the positivity test
    (InvalidTrial), f S is held from the same state, f the layer factors of
    the rule ('global': the next theta of start_scales in every layer;
    'layers': the next value of start_scales in each layer named by the
    failure's cells, then one all-zero attempt); the first f whose held
    solve passes is the start (record['start_factors'],
    record['start_scale'] = theta for 'global', every attempt in
    record['start_attempts'], record['start_all_zero_after_exhaustion']);
    when the factors are exhausted the call refuses.  A nonfinite held
    state refuses (NumericalCouplingRefusal) without a smaller source.
    From the last accepted pair (S_m, n_m) with refresh G_m and undamped defect
    D_m = G_m - S_m, a trial S = S_m + w D_m is held to its steady state n
    (held_steady_state, started from n_m) and refreshed (G, D = G - S).
      - invalid trial (a held sink exhausts a reactant: positivity rejected
        after the step halvings): n_m restored, w halved, retried;
      - adaptive=True (non-monotone backtracking): a valid plain trial whose
        defect norm N(D) = sum_js dz |D_js| / sum_js dz |G_0,js| exceeds the
        largest N of the last 5 accepted iterates is rejected, n_m restored, w
        halved; an accepted trial raises w to min(w0, 1.5 w);
      - adaptive=False (fixed factor): every valid plain trial is accepted at
        the constant w, never increased; only an invalid trial halves it;
      - below minimum_relaxation: refusal.
    Anderson (anderson_depth 1 or 2, REVIEW_codex_r6.txt): from the accepted
    exact points only (anderson_proposal); an accelerated trial is retained
    only if the actual weighted undamped defect N decreases from the last
    accepted point and the worst refreshed max |F|/B does not grow (both at
    or below 1, the resolved level, also retains); otherwise, and for an
    invalid accelerated trial, the last accepted atmosphere and source are
    restored, the history cleared and the plain trial made from that point.
    A rejected trial never enters the history (nor changes the launcher's
    accepted electron input or ion restart: on_accept is not called).
    Every acceleration attempt is recorded in record['anderson'].

    Candidate: every species passes the layer-local source test of
    source_defect (R_s <= 0.05 M_s) and the refreshed residual
    F_native(n) + G passes (the held one passed inside the held solve) with
    max |F|/B <= the candidate limit (1, then 0.1 x that of the last failed
    candidate).  A failed confirmation is recorded, the accepted candidate
    state and source restored, and the iteration continues; max_confirmations
    failures refuse.  Final confirmation (_final_confirmation): G installed,
    restart, reconverged, one more refresh at the returned state, all tests
    repeated; its allowance is that of the two exact driver outputs only.
    Returns applied_source_hash(G).

    Retained-state callback (on_retained, mode 'work' or 'strict', grid_id;
    INTERFACE_STEP4.txt section 5).  None (default): no call, the solve as
    above.  Otherwise, keyword-only calls
      on_retained(phase, mode, pc, held, held_gamma, ne, restart_identity,
                  grid_id, iterate, resets[, fresh]) -> (action, diagnostics)
    with ne = restart_identity = None at this level (ion_chemical_equilibrium.solve_at_temperature
    supplies them):
      'placement': after every held steady state of an iteration trial that
        passed the held solve, before its exact refresh (not after an invalid
        held solve, a failed start attempt, or in the confirmation); actions
        CONTINUE, REGRID;
      'thermal': after every accepted iterate (its exact refresh accepted on
        that same state), before the candidate test; fresh holds the refresh
        (G, its gross pair, P, L, U, the held and refreshed residual tests,
        identities, refresh count); actions CONTINUE, WORK_READY,
        REQUEST_STRICT (the last two in work mode only).
    resets: {'count': events so far, 'since_last_call': [events]}, the
    rejected trials, restorations and failed confirmations since the
    previous call.  REGRID returns {'status': 'REGRID', ...} (stepper
    closed, owned copies), WORK_READY returns {'status': 'WORK_READY', ...};
    REQUEST_STRICT continues this solve in strict mode.  A confirmation
    reached in work mode returns {'status': 'WORK_CONFIRMED', ...}: only a
    solve in strict mode at its confirmation returns the digest of a
    confirmed (strict) result.  A callback that
    changes the state or the installed source raises RetainedStateChanged.
    """
    if not (0 < relaxation <= 1):
        raise ValueError('relaxation must lie in (0, 1]')
    if anderson_depth not in (0, 1, 2):
        raise ValueError('anderson_depth must be 0, 1 or 2')
    scales = [float(x) for x in start_scales]
    if not scales or scales[0] != 1. or scales[-1] != 0. or \
            any(not (b < a) for a, b in zip(scales, scales[1:])):
        raise ValueError('start_scales: strictly decreasing from 1 to 0')
    if start_rule not in START_RULES:
        raise ValueError(f'start_rule: one of {START_RULES}')
    if mode not in MODES:
        raise ValueError(f'mode: one of {MODES}')
    if mode == 'work' and on_retained is None:
        raise ValueError("mode 'work' needs an on_retained callback (it would end WORK_CONFIRMED "
                         "with nothing to act on the work phase)")
    if on_retained is not None and not callable(on_retained):
        raise ValueError('on_retained: a callable or None')
    check_mode(pc)
    require_dedicated(pc)
    nq, nz = int(pc.dat.nq), int(pc.var.nz)
    names = list(pc.dat.species_names[:nq])
    dz = np.asarray(pc.var.dz, dtype=float)
    rec = record if record is not None else {}
    settings = _Settings(pc)
    totals = Totals()
    rec.update(kind='damped', relaxation=relaxation, adaptive=adaptive,
               anderson_depth=anderson_depth, confirmation_tolerance=confirmation_tolerance,
               iteration_budget=iteration_budget, refresh_budget=refresh_budget,
               step_budget=step_budget, error_budget=error_budget, wall_budget=wall_budget,
               confirmation_reserve=confirmation_reserve,
               allow_unbalanced_source=allow_unbalanced_source, DIAGNOSTIC=False,
               driver_tolerance=driver_tolerance, driver_configuration=driver_configuration,
               require_cancellation_uncertainty=require_cancellation_uncertainty,
               anderson_settings=dict(rcond=ANDERSON_RCOND, coefficient_bound=ANDERSON_COEFFICIENT_BOUND,
                                      sum_tolerance=ANDERSON_SUM_TOLERANCE),
               default_max_dt=float(settings.saved['max_dt']), iterates=[], rejected=[],
               anderson=[], outcome='')
    if on_retained is not None:
        rec.update(mode=mode, mode_changes=[], grid_id=grid_id, retained_calls=[])
    st = _Stepper(pc, totals, step_budget, error_budget, wall_budget, imposed_lower_density)
    tau = np.asarray(transport_time, dtype=float)

    def log_line(text):
        if log:
            log(text, flush=True)

    def tracked(u):
        return {f'{s}@{j}': float(u[names.index(s), j]) for s, j in track}

    seen = dict(rejected=0, restored=0, confirmation=0, count=0)

    def resets_since_last_call():
        """The rejected trials, restorations and failed confirmations since
        the previous callback (each once)."""
        events = []
        for r in rec['rejected'][seen['rejected']:]:
            events.append(dict(event='rejected trial', iterate=r.get('iterate'), kind=r.get('kind'),
                               reason=r.get('invalid', r.get('reason'))))
        for r in rec.get('restored', [])[seen['restored']:]:
            events.append(dict(event='restored', where=r['where'], state=r['state']))
        for c in rec.get('confirmation', [])[seen['confirmation']:]:
            events.append(dict(event='failed confirmation', held_hash=c.get('held_hash')))
        seen.update(rejected=len(rec['rejected']), restored=len(rec.get('restored', [])),
                    confirmation=len(rec.get('confirmation', [])))
        seen['count'] += len(events)
        return dict(count=seen['count'], since_last_call=events)

    def solve_trial(S, gam, u_from, kind, w, m):
        """Held solve and refresh of a trial; None when invalid; a _Regrid
        when the placement callback asks for a new grid."""
        check_source(pc, S, rec, f'held source of trial {m}', gam)
        _install(pc, S, u_from, f'(trial {m})', st)
        trial = dict(iterate=m, w=w, kind=kind, held_hash=applied_source_hash(S),
                     start_state=state_hash(u_from), default_max_dt=rec['default_max_dt'])
        try:
            u = held_steady_state(pc, st, S, u_from, tau, rec_trial=trial, atomization=atomization)
        except InvalidTrial as exc:
            trial['invalid'] = str(exc)
            trial['invalid_cells'] = [(names[i], j, v, t) for i, j, v, t in exc.cells]
            rec['rejected'].append(trial)
            log_line(f'trial {m}: invalid at w {w:g} ({kind}): {exc}')
            return None
        if on_retained is not None:
            action, diag = _retained_call(on_retained, phase='placement', mode=state['mode'],
                                          pc=pc, held=S.copy(), held_gamma=_owned(gam),
                                          grid_id=grid_id, iterate=m,
                                          resets=resets_since_last_call(), rec=rec, wall=st.wall)
            if action == 'REGRID':
                return _Regrid(trial=trial, u=u.copy(), S=S.copy(), gamma=_owned(gam),
                               iterate=m, kind=kind, diagnostics=diag)
        if on_retained is None:      # the call without a callback, as before
            G, _, gh, gG = _validated_refresh(pc, refresh, totals, refresh_budget, nz, nq, rec,
                                              f'refresh of trial {m}')
        else:
            trial['raw'] = {}
            G, _, gh, gG = _validated_refresh(pc, refresh, totals, refresh_budget, nz, nq, rec,
                                              f'refresh of trial {m}', raw=trial['raw'])
        _install(pc, S, u, f'(after refresh {m})', st)
        return trial, u, G, gh, gG

    def combine(*terms):
        """sum |c| pair; None if any refresh lacked production and loss."""
        if any(g is None for _, g in terms):
            return None
        return sum(abs(c)*g for c, g in terms)

    # first point: the control or the saved accepted held source
    S = np.zeros((nz, nq))
    gam = zero_pair(nz, nq)
    kind = 'control'
    if start is not None:
        S = np.array(start['held'], dtype=np.float64, copy=True)
        if S.shape != (nz, nq) or not np.isfinite(S).all():
            raise ValueError(f'continuation held source must be finite, shape {(nz, nq)}')
        gam = check_pair(start['held_gamma'], nz, nq, 'continuation held source')
        kind = 'continuation'
        rec['continuation'] = dict(from_iterate=int(start['iterate']), label=start.get('label'),
                                   held_hash=applied_source_hash(S),
                                   state_hash=state_hash(pc.wrk.usol))
    S_start, gam_start = S.copy(), gam
    level = np.zeros(nz, dtype=int)      # index into scales for each layer
    all_zero = []                        # the all-zero attempt after layer exhaustion
    if start is not None:
        rec['start_attempts'] = []

    def start_factors():
        return np.array([scales[k] for k in level])

    def start_kind(f):
        if np.all(f == 1.):
            return 'continuation'
        if not np.any(f):
            return ('control (all-zero start after layer exhaustion)' if all_zero
                    else 'control (theta 0)')
        if start_rule == 'global':
            return f'continuation (theta {f[0]:g})'
        return f'continuation (layer factors {start_factor_text(f)})'

    def start_factor_text(f):
        return ', '.join(f'{j}:{f[j]:g}' for j in np.flatnonzero(f < 1.)) or 'all 1'

    def next_start_level(cells):
        """Advance the factors after a refused start; False when exhausted."""
        top = len(scales) - 1
        if not cells:
            return False
        if start_rule == 'global':
            if level[0] >= top:
                return False
            level[:] += 1
            return True
        layers = sorted({c[1] for c in cells})
        if not layers:
            return False
        if all(level[j] >= top for j in layers):
            if all_zero or np.all(level >= top):
                return False
            all_zero.append(True)
            level[:] = top
            return True
        for j in layers:
            level[j] = min(level[j] + 1, top)
        return True
    last = dict(S=S.copy(), u=pc.wrk.usol.copy())   # last accepted pair
    state = dict(mode=mode)
    confirmations = 0
    candidate_limit = 1.
    accepted_norms = []
    try:
        u_acc = pc.wrk.usol.copy()
        if not finite_state(pc, u_acc) or negative_beyond_tolerance(pc, u_acc).any():
            raise ValueError('initial state nonfinite or below the negative tolerance')
        w = float(relaxation)
        acc = None            # last accepted dict
        sigma = None
        history = []
        m = 0
        while True:
            if m >= iteration_budget:
                raise NumericalCouplingRefusal(f'iteration budget {iteration_budget} exhausted')
            if st.wall() > wall_budget - confirmation_reserve:
                raise NumericalCouplingRefusal('UNCONFIRMED: wall budget reached the '
                                               'confirmation reserve')
            if acc is not None:
                kind = 'plain'
                if anderson_depth and len(history) >= 2:
                    weights = np.broadcast_to(dz[:, None]/sigma, (nz, nq))
                    S_a, g_a, info = anderson_proposal(history, w, weights, anderson_depth)
                    info.update(iterate=m, w=w)
                    rec['anderson'].append(info)
                    if S_a is not None:
                        kind, S, gam = 'anderson', S_a, g_a
                        log_line(f'trial {m}: Anderson b {np.round(info["b"], 4).tolist()}, '
                                 f'sum|b| {info["sum_abs_b"]:.3f}, singular values '
                                 f'{[f"{x:.3e}" for x in info["singular_values"]]}')
                    else:
                        log_line(f'trial {m}: Anderson proposal discarded ({info["reason"]}); '
                                 + anderson_summary(info))
                if kind == 'plain':
                    S = acc['S'] + w*acc['D']
                    gam = combine((1. - w, acc['gS']), (w, acc['gG']))
                S[S == 0.] = 0.
            elif start is not None:
                f = start_factors()
                S = f[:, None]*S_start
                S[S == 0.] = 0.
                gam = f[None, :, None]*gam_start if np.any(f) else zero_pair(nz, nq)
                kind = start_kind(f)
            out = solve_trial(S, gam, u_acc, kind, w, m)
            m += 1
            if isinstance(out, _Regrid):
                payload = dict(status='REGRID', state=out.u, held=out.S, held_gamma=out.gamma,
                               grid_id=grid_id, iterate=out.iterate, kind=out.kind,
                               held_residual=copy.deepcopy(out.trial.get('held_residual')),
                               diagnostics=out.diagnostics, refreshes=totals.refreshes,
                               steps=totals.steps, errors=totals.errors, wall=st.wall(),
                               budgets=dict(iteration_budget=iteration_budget,
                                            refresh_budget=refresh_budget, step_budget=step_budget,
                                            error_budget=error_budget, wall_budget=wall_budget,
                                            confirmation_reserve=confirmation_reserve),
                               iterations_used=m, mode=state['mode'])
                pc.destroy_stepper()
                rec['outcome'] = 'REGRID'
                rec['regrid'] = dict((k, v) for k, v in payload.items()
                                     if k not in ('state', 'held', 'held_gamma'))
                log_line(f'trial {m-1}: placement callback asks for a new grid (REGRID)')
                return payload
            if out is None:
                if acc is None and start is not None:
                    f = start_factors()
                    cells = rec['rejected'][-1]['invalid_cells']
                    rec['start_attempts'].append(dict(factors=f, iterate=m-1, cells=cells,
                                                      all_zero_after_exhaustion=bool(all_zero),
                                                      outcome=rec['rejected'][-1]['invalid']))
                    if next_start_level(cells):
                        log_line(f'start: factors {start_factor_text(f)}: held solve failed the '
                                 f'positivity test (below tolerance: {cells[:6]}); factors '
                                 f'{start_factor_text(start_factors())} next')
                        continue
                if acc is None:
                    raise NumericalCouplingRefusal(f'the {kind} source: the held solve failed the '
                                                   f'positivity test')
                if kind == 'anderson':
                    history = []
                    rec['anderson'][-1]['outcome'] = 'invalid trial'
                    _restore_accepted(pc, last['S'], last['u'], rec, 'after an invalid Anderson trial')
                else:
                    w *= 0.5
                if w < minimum_relaxation:
                    raise NumericalCouplingRefusal(f'relaxation below {minimum_relaxation:g}')
                continue
            trial, u, G, gh, gG = out
            D = G - S
            if sigma is None:
                sigma = float((np.abs(G)*dz[:, None]).sum()) or 1.
            N = _scaled_norm(dz, D, sigma)
            res = residual_test(pc, u, S, tau, fresh=G, atomization=atomization)
            F = res['fresh']['max_F_over_B']
            if acc is not None and kind == 'anderson':
                grew = F > acc['F'] and not (F <= 1. and acc['F'] <= 1.)
                rec['anderson'][-1].update(actual_norm=N, previous_norm=acc['N'],
                                           refreshed_F_over_B=F, previous_F_over_B=acc['F'])
                if not N < acc['N'] or grew:
                    rec['anderson'][-1]['outcome'] = 'rejected'
                    rec['rejected'].append(dict(iterate=m-1, w=w, kind=kind, scaled_norm=N,
                                                previous=acc['N'], F_over_B=F,
                                                reason='Anderson trial: defect did not decrease '
                                                       'or refreshed residual grew'))
                    log_line(f'trial {m-1}: Anderson rejected (N {acc["N"]:.3e} -> {N:.3e}, '
                             f'refreshed {acc["F"]:.3e} -> {F:.3e} B)')
                    history = []
                    _restore_accepted(pc, last['S'], last['u'], rec, 'after a rejected Anderson trial')
                    continue
                rec['anderson'][-1]['outcome'] = 'retained'
            reference = max(accepted_norms[-NONMONOTONE_WINDOW:]) if accepted_norms else np.inf
            if acc is not None and kind == 'plain' and adaptive and N > reference:
                rec['rejected'].append(dict(iterate=m-1, w=w, kind=kind, scaled_norm=N,
                                            previous=reference, reason='defect norm grew'))
                log_line(f'trial {m-1}: defect norm grew {reference:.3e} -> {N:.3e} at w {w:g} '
                         f'({kind}); rejected')
                w *= 0.5
                if w < minimum_relaxation:
                    raise NumericalCouplingRefusal(f'relaxation below {minimum_relaxation:g}')
                continue
            rel, absolute, norm, raw, Ucol = _defect_norm(dz, S, G, gam, gG)
            k = int(np.argmax(rel))
            jj, ii = np.unravel_index(int(np.argmax(np.abs(D)*dz[:, None])), D.shape)
            it = dict(iterate=m-1, w=w, kind=kind, held_hash=applied_source_hash(S),
                      fresh_hash=gh, state_hash=state_hash(u), steps=trial.get('steps', 0),
                      rejections=trial.get('rejections', 0), defect_max=norm,
                      defect_raw_max=float(raw.max()), defect_raw_species=names[int(np.argmax(raw))],
                      scaled_norm=N, defect_species=names[k],
                      defect_absolute=float(absolute[k]),
                      largest_local_defect=(names[ii], int(jj), float(D[jj, ii])),
                      held_residual=trial['held_residual'], fresh_residual=res['fresh'],
                      evaluations=trial['evaluations'], tracked=tracked(u),
                      wall=st.wall(), refreshes=totals.refreshes)
            rec['iterates'].append(it)
            log_line(f'iterate {m-1} ({kind}, w {w:.4g}): defect max {norm:.3e} ({names[k]}), '
                     f'scaled {N:.3e}, held {trial["held_residual"]["status"]} '
                     f'{trial["held_residual"]["max_F_over_B"]:.2e}, refreshed '
                     f'{res["fresh"]["status"]} {F:.2e}; steps '
                     f'{totals.steps}, refreshes {totals.refreshes}, wall {st.wall():.1f} s; '
                     + ' '.join(f'{a}={b:.4e}' for a, b in it['tracked'].items()))
            if acc is None and start is not None:
                f = start_factors()
                rec['start_factors'] = f
                if start_rule == 'global':
                    rec['start_scale'] = float(f[0])
                rec['start_all_zero_after_exhaustion'] = bool(all_zero)
                rec['start_attempts'].append(dict(factors=f, iterate=m-1, cells=[],
                                                  all_zero_after_exhaustion=bool(all_zero),
                                                  outcome='held solve passed'))
            u_acc = u
            acc = dict(S=S.copy(), D=D.copy(), G=G.copy(), N=N, F=F, gS=gam, gG=gG)
            rec['last_accepted'] = dict(iterate=m-1, w=w, held=S.copy(), fresh=G.copy(),
                                        state=u.copy(), held_gamma=gam, fresh_gamma=gG,
                                        scaled_norm=N, sigma=sigma, held_hash=applied_source_hash(S),
                                        fresh_hash=gh, state_hash=state_hash(u),
                                        refresh_count=totals.refreshes)
            accepted_norms.append(N)
            if on_accept is not None:
                on_accept(totals.refreshes)      # the refresh (by count) now accepted
            last.update(S=S.copy(), u=u.copy())
            if anderson_depth:
                history = (history + [dict(S=S.copy(), G=G.copy(), gS=gam, gG=gG)])[-(anderson_depth + 1):]
            if adaptive and kind == 'plain':
                w = min(float(relaxation), 1.5*w)
            if on_retained is not None:
                raw = trial['raw']
                # the callback's payload is built from fresh copies only (Codex
                # r3 R2): the solver keeps reading its own res, trial and raw
                owned = copy.deepcopy(dict(raw=raw, held_residual=trial['held_residual'],
                                           residual=res))
                fresh = dict(G=G.copy(), G_gamma=_owned(gG), P=owned['raw']['production'],
                             L=owned['raw']['loss'], U=owned['raw']['uncertainty'],
                             held_residual=owned['held_residual'],
                             fresh_residual=owned['residual']['fresh'], residual=owned['residual'],
                             held_hash=applied_source_hash(S), fresh_hash=gh,
                             state_hash=state_hash(u), refresh_count=totals.refreshes,
                             defect_max=norm, scaled_norm=N, kind=kind, w=w)
                action, diag = _retained_call(on_retained, phase='thermal', mode=state['mode'],
                                              pc=pc, held=S.copy(),
                                              held_gamma=_owned(gam),
                                              grid_id=grid_id, iterate=m-1,
                                              resets=resets_since_last_call(), rec=rec,
                                              wall=st.wall, fresh=fresh)
                if action == 'REQUEST_STRICT':
                    state['mode'] = 'strict'
                    rec['mode_changes'].append(dict(iterate=m-1, to='strict', wall=st.wall()))
                    log_line(f'iterate {m-1}: thermal callback requests strict mode')
                elif action == 'WORK_READY':
                    rec['outcome'] = 'WORK_READY'
                    log_line(f'iterate {m-1}: thermal callback returns a work estimate (WORK_READY)')
                    return dict(status='WORK_READY', state=u.copy(), held=S.copy(),
                                held_gamma=_owned(gam), fresh=G.copy(), fresh_gamma=_owned(gG),
                                fresh_raw=copy.deepcopy(raw),
                                held_residual=copy.deepcopy(trial['held_residual']),
                                fresh_residual=copy.deepcopy(res['fresh']), iterate=m-1,
                                grid_id=grid_id,
                                diagnostics=diag, refreshes=totals.refreshes, steps=totals.steps,
                                wall=st.wall(), mode=state['mode'])
            if (norm <= confirmation_tolerance and res['fresh']['status'] == 'pass'
                    and F <= candidate_limit):
                confirmed = _final_confirmation(pc, st, confirmation_refresh or refresh, totals,
                                                refresh_budget, rec, G, u_acc, tau, dz, names,
                                                confirmation_tolerance, atomization, log_line, gG)
                if confirmed is not None:
                    if on_retained is not None:
                        rec['mode_at_confirmation'] = state['mode']
                    if state['mode'] == 'work':
                        # confirmed chemistry on a grid checked at work tolerances
                        # only: never a strict result; the payload of WORK_READY plus the
                        # confirmation diagnostics
                        c = rec['confirmation'][-1]
                        rec['outcome'] = 'WORK_CONFIRMED'
                        log_line('confirmation reached in work mode: WORK_CONFIRMED (not a strict '
                                 'result)')
                        return dict(status='WORK_CONFIRMED', state=rec['state'].copy(),
                                    held=rec['held_tendency'].copy(), held_gamma=_owned(gG),
                                    fresh=rec['final_tendency'].copy(),
                                    fresh_gamma=_owned(c.get('fresh_gamma')), fresh_raw=None,
                                    held_residual=copy.deepcopy(c['held_residual']),
                                    fresh_residual=copy.deepcopy(c['fresh_residual']),
                                    confirmation=copy.deepcopy(c),
                                    iterate=m-1, grid_id=grid_id, diagnostics=None,
                                    refreshes=totals.refreshes, steps=totals.steps,
                                    wall=st.wall(), mode='work')
                    rec['outcome'] = 'confirmed' + (' (DIAGNOSTIC)' if rec['DIAGNOSTIC'] else '')
                    return confirmed
                confirmations += 1
                candidate_limit = 0.1*F
                try:
                    _restore_accepted(pc, last['S'], last['u'], rec, 'after a failed confirmation')
                except RestorationFailed as exc:
                    raise NumericalCouplingRefusal('stopped: ' + str(exc)) from exc
                if confirmations >= max_confirmations:
                    raise NumericalCouplingRefusal(
                        f'{confirmations} confirmations failed (max_confirmations)')
                history = []
    except Exception as exc:
        if 'atmosphere_invalid' not in rec:
            try:
                _restore_accepted(pc, last['S'], last['u'], rec, 'on exit')
            except RestorationFailed:
                pass
        if 'atmosphere_invalid' in rec:
            rec['cleanup'] = rec['atmosphere_invalid']
        if isinstance(exc, NumericalCouplingRefusal):
            rec['outcome'] = 'refused: ' + exc.reason
            exc.record = rec
        else:
            rec['outcome'] = 'error: ' + repr(exc)
        raise
    finally:
        rec.update(steps=totals.steps, errors=totals.errors, refreshes=totals.refreshes,
                   rejections=totals.rejections, clock=totals.clock,
                   wall=time.monotonic()-totals.wall_start)
        settings.restore()


def _owned(a):
    """An owned float copy of an array, or None."""
    return None if a is None else np.array(a, dtype=np.float64, copy=True)


class _Regrid:
    """A placement callback's REGRID request (internal to solve_forced_damped)."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


class RestorationFailed(RuntimeError):
    """The last accepted state and source could not be restored."""


def _verify_restoration(pc, S, u):
    if not np.array_equal(pc.wrk.usol, u):
        raise RuntimeError('state not restored exactly')
    if applied_source_hash(native_custom_tendency(pc, u)) != applied_source_hash(S):
        raise RuntimeError('source readback differs')


def _restore_accepted(pc, S, u, rec, where):
    """Install the last accepted source and re-initialize at the last accepted
    state (no budget check: this is a restoration); verified by array
    equality and the native readback hash.  On failure the atmosphere is
    marked invalid in the record and RestorationFailed is raised."""
    try:
        shared_forcing(pc).install(S)
        pc.initialize_robust_stepper(u)
        _verify_restoration(pc, S, u)
        pc.initialize_robust_stepper(u)
        rec.setdefault('restored', []).append(dict(where=where, state=state_hash(u),
                                                   source=applied_source_hash(S)))
    except Exception as exc:
        rec['atmosphere_invalid'] = f'restoration failed {where}: {exc!r}'
        raise RestorationFailed(rec['atmosphere_invalid']) from exc


def _final_confirmation(pc, st, refresh, totals, refresh_budget, rec, G, u_acc, tau, dz, names,
                        tolerance, atomization, log_line, gamma=None):
    """Install the candidate fresh source G, restart, reconverge, refresh
    once more at the returned state and repeat the tests.  Returns the hash
    of G on success; None (with the record) when a test fails."""
    nq, nz = len(names), len(dz)
    check_source(pc, G, rec, 'confirmation source', gamma)
    _install(pc, G, u_acc, '(confirmation)', st)
    trial = dict(kind='confirmation', default_max_dt=rec['default_max_dt'])
    try:
        u = held_steady_state(pc, st, G, u_acc, tau, rec_trial=trial, atomization=atomization)
    except InvalidTrial as exc:
        rec.setdefault('confirmation', []).append(dict(held_hash=applied_source_hash(G),
                                                       start_state=state_hash(u_acc),
                                                       invalid=str(exc)))
        log_line(f'confirmation: invalid held solve ({exc}): not confirmed')
        return None
    # readback at the returned state BEFORE the final refresh
    _install(pc, G, u, '(end of confirmation)', st)
    Gf, _, fh, gf = _validated_refresh(pc, refresh, totals, refresh_budget, nz, nq, rec,
                                       'final refresh')
    if st.wall() > st.wall_budget:
        raise NumericalCouplingRefusal(f'late completion: the final refresh ended at '
                                       f'{st.wall():.0f} s, after the wall budget '
                                       f'{st.wall_budget:g} s')
    rel, raw, absolute, Ucol, _, resolved, worst_layer = source_defect(dz, G, Gf, gamma, gf,
                                                                       tolerance, detail=True)
    res = residual_test(pc, u, G, tau, fresh=Gf, atomization=atomization)
    density = np.asarray(pc.wrk.density, dtype=float)
    scale = pc.var.atol*density[None, :] + pc.var.rtol*np.maximum(np.abs(u), np.abs(u_acc))
    drift = float(np.max(np.abs(u - u_acc)/scale))
    if not np.isfinite(drift):
        drift = np.inf
    k = int(np.argmax(rel))
    conf = dict(held=G.copy(), fresh=Gf.copy(), fresh_gamma=gf, held_gamma=gamma,
                candidate_refresh_count=rec['last_accepted'].get('refresh_count'),
                final_refresh_count=totals.refreshes,
                resolved_defect=resolved, worst_layer=worst_layer, defect_D=absolute,
                defect_U=Ucol, held_hash=applied_source_hash(G), fresh_hash=fh,
                start_state=state_hash(u_acc), final_state=state_hash(u),
                defect_max=float(rel.max()), defect_species=names[k],
                defect_raw_max=float(raw.max()), defect_raw_species=names[int(np.argmax(raw))],
                defect_absolute=float(absolute[k]), held_residual=res['held'],
                fresh_residual=res['fresh'], state_change_over_tolerance=drift,
                steps=trial.get('steps', 0), candidate_state_array=u_acc.copy(),
                final_state_array=u.copy())
    rec.setdefault('confirmation', []).append(conf)
    ok = (rel.max() <= tolerance and res['held']['status'] == 'pass'
          and res['fresh']['status'] == 'pass' and drift <= 1.)
    log_line(f'confirmation: defect max {rel.max():.3e} ({names[k]}), held '
             f'{res["held"]["status"]} {res["held"]["max_F_over_B"]:.2e}, refreshed '
             f'{res["fresh"]["status"]} {res["fresh"]["max_F_over_B"]:.2e}, state change '
             f'{drift:.2e} x (atol n + rtol n): {"CONFIRMED" if ok else "not confirmed"}')
    if not ok:
        return None
    if applied_source_hash(shared_forcing(pc).held()) != applied_source_hash(G):
        raise NumericalCouplingRefusal('held buffer differs from the confirmed source')
    rec['applied_source_hash'] = applied_source_hash(G)
    rec['final_fresh_hash'] = fh
    rec['candidate_state'] = u_acc.copy()
    rec['state'] = u.copy()
    rec['held_tendency'] = G.copy()
    rec['final_tendency'] = Gf.copy()
    return applied_source_hash(G)


# --------------------------------------------------------------------------
# Bounded segments of DESIGN_rev8 B6 (held tendency over each segment)
# --------------------------------------------------------------------------
@dataclass
class Segment:
    index: int
    kind: str
    start_clock: float
    refresh_hash: str
    step_cap: float
    max_loss_frequency: float
    steps: int = 0
    errors: int = 0
    rejections: int = 0
    final_step_cap: float = 0.
    duration: float = 0.
    end: str = ''
    nearest: tuple = ()
    forced_entries: int = 0
    tracked: dict = field(default_factory=dict)


def _segment_run(pc, refresh, u_init, c, *, confirmation_tolerance, max_halvings, st, totals,
                 refresh_budget, rec, run_label, track, log, loss_update):
    """One B6 solve from u_init.  Segment rules, stated for what they bound:
    for every (species, layer) entry with loss frequency k > 0 that is
    material in the segment-start state OR the current state (density above
    the floor atol x n_total, each state with its own n_total), the segment
    ends when n/n0 < e_c or n/n0 > 1/e_c, or when an entry immaterial at the
    start becomes material, with e_c = min(1 - c, f/(f + c)) and f the ion
    share of that entry's destruction at the segment start; a step with
    n/n0 < min(1 - 3c, f/(f + 3c)) or n <= 0 for a forced entry, or any
    density nonfinite or below -atol n_total, is rejected.  These bound the
    relative change of each forced density within a segment, hence the
    relative misstatement of that entry's own ion loss k n0 against k n; they
    do not bound native production, transport, or the change of f."""
    nq, nz = int(pc.dat.nq), int(pc.var.nz)
    names = list(pc.dat.species_names[:nq])
    dz = np.asarray(pc.var.dz, dtype=float)
    forcing = shared_forcing(pc)
    default_dt = rec['default_max_dt']
    rtol = float(pc.var.rtol)
    st.restart(u_init, default_dt)
    u = u_init.copy()
    tendency, frequency, digest, _ = _validated_refresh(pc, refresh, totals, refresh_budget,
                                                        nz, nq, rec, 'segment refresh')
    kind = 'search'
    segments = rec['runs'][run_label]['segments']
    while True:
        rb = _install(pc, tendency, u, f'(segment {len(segments)})', st)
        lmax = float(frequency.max())
        cap = min(default_dt, c/lmax) if lmax > 0 else default_dt
        st.restart(u, cap)
        floor0 = pc.var.atol*np.asarray(pc.wrk.density, dtype=float)
        ion_loss = frequency.T*np.maximum(u, 0.)
        share = np.divide(ion_loss, ion_loss + rb['native_loss'].T, out=np.zeros_like(ion_loss),
                          where=ion_loss > 0)
        forced = frequency.T > 0
        material0 = forced & (u > floor0[None, :])
        end_fraction = np.minimum(1. - c, share/(share + c))
        reject_fraction = np.minimum(1. - 3.*c, share/(share + 3.*c))
        n0 = u.copy()
        seg = Segment(len(segments), kind, totals.clock, digest, cap, lmax)
        seg.forced_entries = int(material0.sum())
        segments.append(seg)
        for name, j in track:
            seg.tracked[f'{name}@{j}'] = [float(u[names.index(name), j])]
        u_seg_start = u.copy()
        density0 = np.asarray(pc.wrk.density, dtype=float).copy()
        halvings = 0
        if loss_update == 'step':
            production = tendency + frequency*np.maximum(u, 0.).T
        try:
            while True:
                pre = pc.wrk.usol.copy()
                pre_forcing = forcing.values.copy()
                pre_clock = totals.clock
                give_up, converged, dt, ds, de = st.step()
                seg.steps += ds
                seg.errors += de
                if give_up:
                    raise NumericalCouplingRefusal('Photochem gave up (aggregate budget)')
                un = pc.wrk.usol
                finite = finite_state(pc, un)
                ratio = np.divide(un, n0, out=np.ones_like(un), where=material0) if finite else None
                reject = (not finite or bool(negative_beyond_tolerance(pc, un).any())
                          or bool((ratio[material0] < reject_fraction[material0]).any())
                          or bool((un[material0] <= 0.).any()))
                if reject:
                    halvings += 1
                    seg.rejections += 1
                    totals.rejections += 1
                    totals.clock = pre_clock
                    forcing.values[...] = pre_forcing
                    if halvings > max_halvings:
                        st.restart(pre, cap)
                        raise NumericalCouplingRefusal(
                            f'step rejected after {max_halvings} halvings of the step cap at one state')
                    cap *= 0.5
                    st.restart(pre, cap)
                    continue
                halvings = 0
                totals.clock += dt
                seg.duration += dt
                floor = pc.var.atol*np.asarray(pc.wrk.density, dtype=float)
                newly = forced & ~material0 & (un > floor[None, :])
                low = material0 & (ratio < end_fraction)
                high = material0 & (ratio*end_fraction > 1.)
                if material0.any():
                    prog = np.where(material0, np.minimum(ratio/np.maximum(end_fraction, 1e-300),
                                                          1./np.maximum(ratio*end_fraction, 1e-300)),
                                    np.inf)
                    k = int(np.argmin(prog))
                    i, j = np.unravel_index(k, ratio.shape)
                    seg.nearest = (names[i], int(j), float(ratio[i, j]), float(end_fraction[i, j]))
                if loss_update == 'step':
                    lagged = production - frequency*np.maximum(un, 0.).T
                    lagged[lagged == 0.] = 0.
                    forcing.install(lagged)
                if low.any() or high.any() or newly.any():
                    seg.end = 'depletion' if low.any() else ('growth' if high.any() else 'newly material')
                    break
                if converged:
                    if pc.wrk.tn > pc.var.equilibrium_time:
                        raise NumericalCouplingRefusal('elapsed-time cutoff, not a measured convergence')
                    seg.end = 'converged'
                    break
        except NumericalCouplingRefusal as exc:
            seg.end = 'refused: ' + exc.reason
            seg.final_step_cap = cap
            raise
        seg.final_step_cap = cap
        u = pc.wrk.usol.copy()
        for name, j in track:
            seg.tracked[f'{name}@{j}'].append(float(u[names.index(name), j]))
        if log:
            log(f'  {run_label} segment {seg.index} {kind}: {seg.end} after {seg.steps} steps, '
                f'{seg.duration:.4e} s, nearest {seg.nearest}; totals steps {totals.steps} '
                f'refreshes {totals.refreshes}', flush=True)
        held_t, held_h = tendency, digest
        if kind == 'confirmation' and seg.end == 'converged':
            mix0 = u_seg_start/density0[None, :]
            sel = mix0 > pc.var.conv_min_mix
            change = float(np.max(np.abs(u[sel]-u_seg_start[sel])/np.abs(u_seg_start[sel]))) if sel.any() else 0.
            if loss_update == 'step':
                lag, _ = depth_weighted_difference(dz, held_t, forcing.held())
                rec['runs'][run_label].setdefault('step_mode_lag', []).append(float(lag.max()))
            _install(pc, held_t, u, '(end of confirmation)', st)
            new_t, new_f, new_h, _ = _validated_refresh(pc, refresh, totals, refresh_budget, nz, nq,
                                                     rec, 'confirmation refresh')
            rel, _ = depth_weighted_difference(dz, held_t, new_t)
            worst = int(np.argmax(rel))
            conf = dict(segment=seg.index, density_change=change, rtol=rtol,
                        worst_species=names[worst], worst_difference=float(rel[worst]),
                        tolerance=confirmation_tolerance, held_hash=held_h, final_hash=new_h)
            rec['runs'][run_label]['confirmations'].append(conf)
            if change < rtol and rel[worst] <= confirmation_tolerance:
                return u, held_t, held_h, new_t, conf
            tendency, frequency, digest = new_t, new_f, new_h
            kind = 'confirmation'
            continue
        tendency, frequency, digest, _ = _validated_refresh(pc, refresh, totals, refresh_budget,
                                                            nz, nq, rec, 'segment refresh')
        kind = 'confirmation' if seg.end == 'converged' else 'search'


def _segments(pc, refresh, *, c, confirmation_tolerance, max_halvings, step_budget, error_budget,
              refresh_budget, wall_budget, interval_check, allow_unbalanced_source, track, record,
              log, loss_update, imposed_lower_density=None):
    if not (0 < c < 1./3.):
        raise ValueError('c must lie in (0, 1/3)')
    check_mode(pc)
    require_dedicated(pc)
    rec = record if record is not None else {}
    settings = _Settings(pc)
    totals = Totals()
    rec.update(kind='segments', c=c, confirmation_tolerance=confirmation_tolerance,
               max_halvings=max_halvings, step_budget=step_budget, error_budget=error_budget,
               refresh_budget=refresh_budget, wall_budget=wall_budget,
               interval_check=interval_check, default_max_dt=float(settings.saved['max_dt']),
               allow_unbalanced_source=allow_unbalanced_source, DIAGNOSTIC=False,
               loss_update=loss_update, runs={}, outcome='')
    results = {}
    try:
        st = _Stepper(pc, totals, step_budget, error_budget, wall_budget, imposed_lower_density)
        u_init = pc.wrk.usol.copy()
        if not finite_state(pc, u_init) or negative_beyond_tolerance(pc, u_init).any():
            raise ValueError('Initial state nonfinite or below the negative tolerance')
        labels = [('c', c)] + ([('c/2', c/2)] if interval_check else [])
        for label, cc in labels:
            rec['runs'][label] = dict(c=cc, segments=[], confirmations=[])
            results[label] = _segment_run(pc, refresh, u_init, cc,
                                          confirmation_tolerance=confirmation_tolerance,
                                          max_halvings=max_halvings, st=st, totals=totals,
                                          refresh_budget=refresh_budget, rec=rec, run_label=label,
                                          track=track, log=log, loss_update=loss_update)
        if interval_check:
            u1, t1 = results['c'][0], results['c'][3]
            u2, t2 = results['c/2'][0], results['c/2'][3]
            rel, _ = depth_weighted_difference(np.asarray(pc.var.dz, float), t1, t2)
            density = np.asarray(pc.wrk.density, float)
            sel = (u1/density[None, :] > pc.var.conv_min_mix)
            dmax = float(np.max(np.abs(u2[sel]-u1[sel])/np.abs(u1[sel]))) if sel.any() else 0.
            rec['interval_check'] = dict(tendency_difference_max=float(rel.max()),
                                         density_difference_max=dmax,
                                         tolerance=confirmation_tolerance)
            if rel.max() > confirmation_tolerance or dmax > confirmation_tolerance:
                raise NumericalCouplingRefusal(
                    f'interval-size check failed: tendency {rel.max():.3e}, density {dmax:.3e}')
    except NumericalCouplingRefusal as exc:
        rec['outcome'] = 'refused: ' + exc.reason
        exc.record = rec
        raise
    finally:
        rec.update(steps=totals.steps, errors=totals.errors, refreshes=totals.refreshes,
                   rejections=totals.rejections, clock=totals.clock,
                   wall=time.monotonic()-totals.wall_start)
        settings.restore()
    final = results[labels[-1][0]]
    rec['outcome'] = 'confirmed' + (' (DIAGNOSTIC)' if rec['DIAGNOSTIC'] else '')
    rec['state'] = final[0].copy()
    rec['held_tendency'] = final[1].copy()
    rec['final_tendency'] = final[3].copy()
    rec['applied_source_hash'] = final[2]
    return final


def solve_forced(pc, refresh, *, c=DEPLETION_FRACTION, confirmation_tolerance=CONFIRMATION_TOLERANCE,
                 max_halvings=MAX_HALVINGS, step_budget=200000, error_budget=200,
                 refresh_budget=1000, wall_budget=86400., interval_check=True,
                 allow_unbalanced_source=False, imposed_lower_density=None, track=(),
                 record=None, log=print):
    """Bounded segments of DESIGN_rev8 B6 with the signed tendency held over
    each segment.  Returns the hash of the tendency held in the accepted
    confirmation segment (the d2_pair contract)."""
    final = _segments(pc, refresh, c=c, confirmation_tolerance=confirmation_tolerance,
                      max_halvings=max_halvings, step_budget=step_budget,
                      error_budget=error_budget, refresh_budget=refresh_budget,
                      wall_budget=wall_budget, interval_check=interval_check,
                      allow_unbalanced_source=allow_unbalanced_source, track=track,
                      record=record, log=log, loss_update='held',
                      imposed_lower_density=imposed_lower_density)
    return final[2]


def lagged_loss_experiment(pc, refresh, *, record=None, **kw):
    """EXPERIMENT ONLY (REVIEW_codex_step3.txt 3): production held and the
    loss rewritten as frequency x density after every accepted step, without
    re-initialization; the compiled callback never sees CVODE's trial
    densities, so this is not an implicit right-hand side and the reinstalled
    hash does not certify the forcing trajectory.  Returns (state, record);
    never a hash for the pair harness."""
    rec = record if record is not None else {}
    final = _segments(pc, refresh, record=rec, loss_update='step',
                      **{k: kw.get(k, d) for k, d in (
                          ('c', DEPLETION_FRACTION),
                          ('confirmation_tolerance', CONFIRMATION_TOLERANCE),
                          ('max_halvings', MAX_HALVINGS), ('step_budget', 200000),
                          ('error_budget', 200), ('refresh_budget', 1000),
                          ('wall_budget', 86400.), ('interval_check', True),
                          ('allow_unbalanced_source', False), ('track', ()), ('log', print),
                          ('imposed_lower_density', None))})
    rec['EXPERIMENT'] = 'lagged loss, not certified by a hash'
    rec.pop('applied_source_hash', None)
    return final[0].copy(), rec


def iterates_table(rec):
    """Plain-text table of the damped iterates and rejected trials."""
    lines = ['iterate kind w steps rejections defect_max defect_species defect_abs_cm2_s '
             'held_status held_max_F_over_B fresh_status fresh_max_F_over_B '
             'largest_local_defect wall_s refreshes']
    for it in rec.get('iterates', []):
        lines.append(f'{it["iterate"]} {it["kind"]} {it["w"]:.6g} {it["steps"]} {it["rejections"]} '
                     f'{it["defect_max"]:.6e} {it["defect_species"]} {it["defect_absolute"]:.6e} '
                     f'{it["held_residual"]["status"]} {it["held_residual"]["max_F_over_B"]:.4e} '
                     f'{it["fresh_residual"]["status"]} {it["fresh_residual"]["max_F_over_B"]:.4e} '
                     f'{it["largest_local_defect"][0]}:{it["largest_local_defect"][1]}:'
                     f'{it["largest_local_defect"][2]:.4e} {it["wall"]:.1f} {it["refreshes"]}')
    for r in rec.get('rejected', []):
        lines.append(f'# rejected trial: iterate {r.get("iterate")} {r.get("kind")} w {r.get("w")} '
                     f'{r.get("invalid", r.get("reason"))}')
    for a in rec.get('anderson', []):
        lines.append(f'# Anderson attempt at trial {a.get("iterate")}: {a.get("reason")}'
                     f'{", outcome " + a["outcome"] if "outcome" in a else ""}; '
                     + anderson_summary(a))
    return '\n'.join(lines)
