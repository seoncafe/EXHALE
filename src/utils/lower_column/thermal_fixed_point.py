"""Bounded exact chemistry/thermal iteration at a fixed wind face.

The evaluator must independently validate inner chemistry, source identities,
physical rate validity, conservative remapping, and local/boundary thermal
balances before returning. Its state is a complete immutable checkpoint of the
pair, grids, heating, and boundary settings. ``restore`` restores all of it.
This module emits diagnostics only; publishing records belongs to the caller
and must wait for the subsequent carrier-boundary consistency check.
"""
from contextlib import contextmanager
from dataclasses import dataclass
from typing import ClassVar
import time
import numpy as np


class NumericalRefusal(RuntimeError):
    """A numerical solve failed; damping from the accepted state is allowed."""

    def __init__(self, message, diagnostics=None):
        super().__init__(message)
        self.diagnostics = dict(diagnostics or {})


class FatalEvaluationError(RuntimeError):
    """Identity, physics (including rate validity), coverage, or conservation failed."""

    def __init__(self, message, diagnostics=None):
        super().__init__(message)
        self.diagnostics = dict(diagnostics or {})


class ThermalTimeout(NumericalRefusal):
    """The bounded experiment ended without a publishable result."""


# Outer residual (K) below which the strict thermal map is used: work
# estimates are refused there, and the first outer step is damped (below).
STRICT_RESIDUAL_K = 2.


def initial_relaxation(residual_K):
    """Relaxation of the first outer step from a state with this residual.

    Above 2 K, start with a full step. The 6(d) residual sequence is
    consistent with a scalar affine model of slope 0.06 to 0.09. In that
    model relaxation w multiplies the signed residual by 1 - w(1 - s).
    The real map acts on the whole profile and its contraction is tested
    after each trial. B4 and rate-range refusals remain fatal.

    At or below 2 K, start with a half step. In Task A this choice reached
    residuals of 1.82, 1.18 and 0.78 K. The map image at the top changed
    from 657.52 to 655.98 K as the input rose from 655.70 to 656.61 K.
    These measurements at different states do not isolate inner-solve
    scatter or establish whether an undamped step would be rejected.
    """
    return 1. if residual_K > STRICT_RESIDUAL_K else .5


def chemistry_refusal(reason, diagnostics):
    """Translate time limits reported as text by the pinned step-3 interface.

    Step-3 returns an UNCONFIRMED status for its own numerical exceptions.
    Elapsed-time exhaustion and the time reserved for a final refresh both
    stop the thermal run, even if the outer clock has time left.
    """
    wall_markers = ('wall-time budget', 'wall budget', 'driver solve exceeded')
    refusal = ThermalTimeout if any(marker in reason for marker in wall_markers) else NumericalRefusal
    return refusal(reason, diagnostics)


@contextmanager
def adapter_refusals():
    """Preserve the adapter refusal message and the controller's fatal event."""
    try:
        yield
    except SystemExit as exc:
        if not str(exc).startswith('REFUSED:'):
            raise
        raise FatalEvaluationError(str(exc)) from exc


def _array(value):
    result = np.array(value, dtype=float, copy=True)
    if result.ndim != 1 or not np.all(np.isfinite(result)):
        raise FatalEvaluationError('expected a finite one-dimensional array')
    result.flags.writeable = False
    return result


def _temperature_knot_indices(p):
    """Group pressures by their actual float64 interpolation coordinate."""
    if not np.all(np.isfinite(p)) or np.any(p <= 0):
        raise FatalEvaluationError('temperature knots require finite positive pressures')
    _, first, group = np.unique(np.log(p), return_index=True, return_inverse=True)
    return first, group


def temperature_pressure_nodes(*grids):
    """Sorted temperature knots in bar, preferring an existing node of the first grid."""
    p = np.asarray(np.concatenate(grids), dtype=np.float64)
    first, _ = _temperature_knot_indices(p)
    return p[first]


@dataclass(frozen=True)
class ThermalProfile:
    pressure_bar: np.ndarray
    temperature_K: np.ndarray

    def __post_init__(self):
        p, t = _array(self.pressure_bar), _array(self.temperature_K)
        if len(p) < 2 or len(t) != len(p) or np.any(p <= 0) or np.any(t <= 0):
            raise FatalEvaluationError('invalid pressure-temperature profile')
        first, group = _temperature_knot_indices(p)
        if len(first) < 2:
            raise FatalEvaluationError('temperature profile needs two distinct log pressures')
        low = np.full(len(first), np.inf)
        high = np.zeros(len(first))
        np.minimum.at(low, group, t)
        np.maximum.at(high, group, t)
        # Agree within four float64 temperature spacings at the lower value.
        spacing = low - np.nextafter(low, 0.)
        if np.any(high - low > 4 * spacing):
            raise FatalEvaluationError('conflicting temperatures at coincident log pressure')
        p, t = p[first], t[first]
        p.flags.writeable = t.flags.writeable = False
        object.__setattr__(self, 'pressure_bar', p)
        object.__setattr__(self, 'temperature_K', t)

    def at(self, pressure_bar):
        p = np.asarray(pressure_bar)
        if not np.all(np.isfinite(p)) or np.any(p <= 0):
            raise FatalEvaluationError('invalid query pressure for temperature')
        x = np.log(p)
        knots = np.log(self.pressure_bar)
        if np.any(x < knots[0]) or np.any(x > knots[-1]):
            raise FatalEvaluationError(
                f'incomplete active pressure coverage: requested [{p.min():.17g}, {p.max():.17g}] bar, '
                f'available [{self.pressure_bar[0]:.17g}, {self.pressure_bar[-1]:.17g}] bar')
        return np.interp(x, knots, self.temperature_K)


@dataclass(frozen=True)
class ThermalEvaluation:
    kind: ClassVar[str] = 'strict'
    profile: ThermalProfile
    thermal_star: ThermalProfile
    pressure_faces_bar: np.ndarray
    shell_power: np.ndarray
    components: dict
    state: object
    diagnostics: dict

    def __post_init__(self):
        edges, power = _array(self.pressure_faces_bar), _array(self.shell_power)
        if len(edges) != len(power) + 1 or len(power) == 0 or edges[-1] <= 0 or np.any(np.diff(edges) >= 0):
            raise FatalEvaluationError('invalid pressure shells')
        components = {key: _array(value) for key, value in self.components.items()}
        if any(len(value) != len(power) for value in components.values()):
            raise FatalEvaluationError('component shell count differs')
        object.__setattr__(self, 'pressure_faces_bar', edges)
        object.__setattr__(self, 'shell_power', power)
        object.__setattr__(self, 'components', components)
        object.__setattr__(self, 'diagnostics', dict(self.diagnostics))


@dataclass(frozen=True)
class ThermalLimits:
    wall_seconds: float = 12 * 3600
    placement_seconds: float = wall_seconds
    temperature_tolerance_K: float = 1.0
    heating_tolerance: float = 0.05
    minimum_relaxation: float = 1 / 16
    maximum_evaluations: int = 100

    def placement_budget(self, deadline, now):
        """Seconds available to the next placement inside the active deadline."""
        remaining = min(self.placement_seconds, deadline - now)
        if remaining <= 0:
            raise ThermalTimeout('Chemistry placement wall budget exhausted')
        return remaining


@dataclass(frozen=True)
class ThermalResult:
    evaluation: ThermalEvaluation
    residual_K: float
    heating_difference: float
    component_differences: dict
    evaluations: int
    elapsed_seconds: float


def temperature_residual(evaluation):
    """Undamped max norm on the union, including both active endpoints.

    The prescribed profile defines the complete active pressure interval.
    Extra thermal nodes outside it may represent a deeper prescribed region.
    """
    profile, star = evaluation.profile, evaluation.thermal_star
    lo, hi = profile.pressure_bar[[0, -1]]
    if np.log(star.pressure_bar[0]) > np.log(lo) or np.log(star.pressure_bar[-1]) < np.log(hi):
        raise FatalEvaluationError('thermal solution lacks active pressure coverage')
    nodes = temperature_pressure_nodes(profile.pressure_bar, star.pressure_bar)
    nodes = nodes[(nodes >= lo) & (nodes <= hi)]
    difference = star.at(nodes) - profile.at(nodes)
    actual = evaluation.diagnostics.get('realized_thermal_residual_K', 0.)
    if not np.isfinite(actual) or actual < 0:
        raise FatalEvaluationError('Invalid realized native thermal residual')
    return max(float(np.max(np.abs(difference))), actual), nodes, difference


def _shell_power_at(edges, power, common):
    result = np.zeros(len(common) - 1)
    for a, b, value in zip(edges[:-1], edges[1:], power):
        left, right = np.maximum(common[:-1], a), np.minimum(common[1:], b)
        selected = right > left
        result[selected] += value * (right[selected]-left[selected]) / (b-a)
    return result


def heating_difference(previous, current):
    """Signed L1 differences on common pressure intervals with uniform power per unit column mass in each shell."""
    old, new = -previous.pressure_faces_bar, -current.pressure_faces_bar
    if old[-1] != new[-1]:
        raise FatalEvaluationError('confirmation matching face differs')
    # Depth selection can move the prescribed bottom. A shell outside the
    # other solved interval contributes its full applied power to the defect.
    # The remap checks all native power outside each solved interval separately.
    if set(previous.components) != set(current.components):
        raise FatalEvaluationError('confirmation heating components differ')
    common = np.union1d(old, new)
    def difference(a, b):
        a = _shell_power_at(old, a, common)
        b = _shell_power_at(new, b, common)
        scale = max(float(np.sum(np.abs(a))), float(np.sum(np.abs(b))))
        return float(np.sum(np.abs(b-a))) / scale if scale else 0.0
    return difference(previous.shell_power, current.shell_power), {
        name: difference(previous.components[name], current.components[name])
        for name in previous.components}


def iterate_thermal(initial, evaluate, restore, report=lambda event: None,
                    limits=ThermalLimits(), clock=time.monotonic, on_accepted=None):
    """Return only an independently confirmed evaluation.

    ``evaluate(profile, previous_state, independent=..., timeout_seconds=...)``
    must honor the supplied timeout; the elapsed-time check also rejects a
    late return. Fatal errors never enter the damping branch. Warm starts are
    guesses only; independent=True requires freshly constructed atmospheres.
    """
    if (limits.wall_seconds <= 0 or limits.placement_seconds <= 0 or
            limits.temperature_tolerance_K <= 0 or limits.heating_tolerance < 0 or
            not 0 < limits.minimum_relaxation <= 0.5 or limits.maximum_evaluations < 1):
        raise ValueError('invalid thermal iteration limits')
    started = clock()
    evaluations = 0
    first_changed_reported = False
    accepted = initial
    active_bounds = initial.profile.pressure_bar[[0, -1]]

    def remaining():
        available = limits.wall_seconds - (clock() - started)
        if available <= 0:
            raise ThermalTimeout('total thermal wall budget exhausted; unconfirmed')
        return available

    def diagnose(value, elapsed, independent):
        if isinstance(value, WorkThermalEvaluation):
            raise FatalEvaluationError('exact thermal iteration refuses work estimates')
        diag = value.diagnostics
        required = ('domain_first', 'b4_valid', 'ion_domain_max_temperature_K',
                    'extended_rate_rows', 'solve_count')
        if any(key not in diag for key in required):
            raise FatalEvaluationError('missing trial domain/rate diagnostics')
        if not diag['b4_valid']:
            raise FatalEvaluationError('B4 validity failed')
        for key in ('domain_first', 'extended_rate_rows', 'solve_count'):
            if not isinstance(diag[key], (int, np.integer)) or diag[key] < 0:
                raise FatalEvaluationError('invalid trial diagnostic: ' + key)
        if not np.isfinite(diag['ion_domain_max_temperature_K']) or diag['ion_domain_max_temperature_K'] <= 0:
            raise FatalEvaluationError('invalid ion-domain temperature')
        if not np.array_equal(value.profile.pressure_bar[[0, -1]], active_bounds):
            raise FatalEvaluationError('trial active pressure interval changed')
        report(dict(event='evaluation', evaluation=evaluations,
                    independent=independent, elapsed_seconds=elapsed,
                    domain_changed=diag['domain_first'] != accepted.diagnostics['domain_first'],
                    **diag))

    # Validate initial metadata too: the fixed-T benchmark is not exempt.
    diagnose(initial, 0.0, False)
    error, _, _ = temperature_residual(accepted)
    relaxation, contractions = initial_relaxation(error), 0

    def run(profile, independent):
        nonlocal evaluations, first_changed_reported
        if evaluations >= limits.maximum_evaluations:
            raise NumericalRefusal('thermal evaluation count exhausted; unconfirmed')
        restore(accepted.state)
        allowed = remaining()
        before = clock()
        evaluations += 1
        changed = not (np.array_equal(profile.pressure_bar, initial.profile.pressure_bar)
                       and np.array_equal(profile.temperature_K, initial.profile.temperature_K))
        try:
            with adapter_refusals():
                value = evaluate(profile, accepted.state, independent=independent,
                                 timeout_seconds=allowed)
        except (NumericalRefusal, FatalEvaluationError) as exc:
            elapsed = clock() - before
            report(dict(event='evaluation_refused', evaluation=evaluations,
                        independent=independent, elapsed_seconds=elapsed,
                        reason=str(exc), diagnostics=exc.diagnostics))
            if changed and not first_changed_reported:
                first_changed_reported = True
                report(dict(event='first_changed_evaluation', elapsed_seconds=elapsed,
                            solve_count=exc.diagnostics.get('solve_count'),
                            evaluation=evaluations, outcome='refused'))
            if isinstance(exc, FatalEvaluationError):
                raise
            if elapsed >= allowed:
                raise ThermalTimeout('total thermal wall budget exhausted; unconfirmed') from exc
            remaining()
            raise
        elapsed = clock() - before
        if elapsed >= allowed:
            raise ThermalTimeout('total thermal wall budget exhausted; unconfirmed')
        remaining()
        # A returned chemistry state must have seen exactly the requested T.
        nodes = temperature_pressure_nodes(profile.pressure_bar, value.profile.pressure_bar)
        if not np.array_equal(profile.at(nodes), value.profile.at(nodes)):
            raise FatalEvaluationError('evaluation temperature differs from requested profile')
        diagnose(value, elapsed, independent)
        if changed and not first_changed_reported:
            first_changed_reported = True
            report(dict(event='first_changed_evaluation', elapsed_seconds=elapsed,
                        solve_count=value.diagnostics['solve_count'], evaluation=evaluations,
                        outcome='completed'))
        return value

    def reject(reason):
        nonlocal relaxation, contractions
        restore(accepted.state)
        relaxation *= 0.5
        contractions = 0
        report(dict(event='rollback', reason=reason, relaxation=relaxation,
                    residual_K=error))
        if relaxation < limits.minimum_relaxation:
            raise NumericalRefusal('thermal relaxation below minimum; unconfirmed')

    try:
        while True:
            remaining()
            if error <= limits.temperature_tolerance_K:
                try:
                    # Confirm at the undamped solution, rather than at the
                    # damped input or by reusing its convergence flag.
                    _, nodes, delta = temperature_residual(accepted)
                    target = ThermalProfile(nodes, accepted.profile.at(nodes) + delta)
                    confirmed = run(target, True)
                    confirmed_error, _, _ = temperature_residual(confirmed)
                    heat, parts = heating_difference(accepted, confirmed)
                    report(dict(event='confirmation', residual_K=confirmed_error,
                                heating_difference=heat, component_differences=parts))
                    if confirmed_error <= limits.temperature_tolerance_K and heat <= limits.heating_tolerance:
                        if on_accepted is not None:
                            on_accepted(confirmed, evaluations, True)
                        return ThermalResult(confirmed, confirmed_error, heat, parts,
                                             evaluations, clock() - started)
                    failure = 'independent confirmation failed'
                except ThermalTimeout:
                    raise
                except NumericalRefusal as exc:
                    failure = str(exc)
                reject(failure)
            _, nodes, delta = temperature_residual(accepted)
            proposal = ThermalProfile(nodes, accepted.profile.at(nodes) + relaxation*delta)
            try:
                trial = run(proposal, False)
                trial_error, _, _ = temperature_residual(trial)
            except ThermalTimeout:
                raise
            except NumericalRefusal as exc:
                reject(str(exc))
                continue
            if trial_error >= error:
                reject('undamped residual did not contract')
                continue
            accepted, error = trial, trial_error
            if on_accepted is not None:
                on_accepted(accepted, evaluations, False)
            contractions += 1
            report(dict(event='accepted', residual_K=error, relaxation=relaxation,
                        evaluation=evaluations))
            if contractions >= 2:
                relaxation = 1.0
    except BaseException:
        restore(accepted.state)
        raise


@dataclass(frozen=True)
class WorkThermalEvaluation(ThermalEvaluation):
    """An unconfirmed thermal estimate, usable only as a guess or update.

    The extrapolated bias is an estimate, not an error bound. This distinct
    type must never be accepted by a strict checkpoint or product writer.
    """
    kind: ClassVar[str] = 'work'
    temperature_bias_K: float
    eta: float
    dT_work_K: float

    def __post_init__(self):
        super().__post_init__()
        if (not np.isfinite(self.temperature_bias_K) or self.temperature_bias_K < 0
                or not np.isfinite(self.eta) or not 0 < self.eta <= 0.2
                or not np.isfinite(self.dT_work_K) or not 0 < self.dT_work_K <= 5
                or self.temperature_bias_K > self.dT_work_K):
            raise FatalEvaluationError('invalid work thermal estimate or bias')


@dataclass(frozen=True)
class ThermalRequest:
    """Frozen intermediate work targets, or the unchanged strict criteria."""
    mode: str
    eta: float = 0.
    dT_work_K: float = 0.

    def __post_init__(self):
        if self.mode not in ('work', 'strict'):
            raise ValueError('unknown thermal request mode')
        if self.mode == 'strict':
            if self.eta != 0 or self.dT_work_K != 0:
                raise ValueError('strict thermal request has work tolerances')
        elif (not np.isfinite(self.eta) or not 0 < self.eta <= .2
              or not np.isfinite(self.dT_work_K) or not 0 < self.dT_work_K <= 5):
            raise ValueError('invalid thermal work tolerances')


def iterate_inexact_thermal(initial, evaluate, restore, report=lambda event: None,
                            limits=ThermalLimits(), clock=time.monotonic,
                            on_accepted=None, on_work=None, invocation_started=None,
                            resume_guess=None, shadow_first_work=False):
    """Advance with measured work maps; return only two strict evaluations.

    The evaluator accepts ``request=ThermalRequest`` as well as the existing
    independent and timeout_seconds keywords. A strict request may return only
    ThermalEvaluation; a work request may finish strictly or return the distinct
    WorkThermalEvaluation type. Every returned state must pass the evaluator's
    mandatory physics, placement and energy tests.

    ``initial`` is the current strict anchor. ``resume_guess=(profile, state)`` is a separately authenticated guess,
    never a passing measurement. The initial strict defect still sets E_initial. A WorkThermalEvaluation initial is also remeasured
    strictly. The optional invocation_started uses the same monotonic clock and
    includes caller startup in this invocation's budget. Cumulative timing and
    durable work-guess authentication belong to the caller.

    on_accepted(value, count, independent) receives strict states only;
    on_work(value, count, False) receives unpublishable retained guesses.
    The rollback point may be working, independently of the strict archive.
    """
    if (not np.isfinite(limits.wall_seconds) or limits.wall_seconds <= 0
            or not np.isfinite(limits.placement_seconds) or limits.placement_seconds <= 0
            or not np.isfinite(limits.temperature_tolerance_K)
            or limits.temperature_tolerance_K <= 0
            or not np.isfinite(limits.heating_tolerance) or limits.heating_tolerance < 0
            or not 0 < limits.minimum_relaxation <= .5
            or limits.maximum_evaluations < 1):
        raise ValueError('invalid inexact thermal iteration limits')
    started = clock() if invocation_started is None else invocation_started
    if not np.isfinite(started) or started > clock():
        raise ValueError('invalid invocation start time')
    last_strict_seconds = None
    work_scale = 1.
    evaluations = 0
    accepted = initial
    active_bounds = initial.profile.pressure_bar[[0, -1]]
    strict = ThermalRequest('strict')
    contractions = 0
    first_changed_reported = False

    def remaining():
        available = limits.wall_seconds - (clock() - started)
        if available <= 0:
            raise ThermalTimeout('total thermal wall budget exhausted; unconfirmed')
        return available

    shadow_first_empirical = shadow_first_work

    def bias(value):
        return value.temperature_bias_K if isinstance(value, WorkThermalEvaluation) else 0.

    def diagnose(value, elapsed, independent, request):
        if not isinstance(value, ThermalEvaluation):
            raise FatalEvaluationError('evaluator returned no thermal evaluation')
        if request.mode == 'strict' and isinstance(value, WorkThermalEvaluation):
            raise FatalEvaluationError('strict thermal request returned a work estimate')
        if isinstance(value, WorkThermalEvaluation):
            if value.eta > request.eta or value.dT_work_K > request.dT_work_K:
                raise FatalEvaluationError('work estimate exceeded requested tolerances')
        diag = value.diagnostics
        required = ('domain_first', 'b4_valid', 'ion_domain_max_temperature_K',
                    'extended_rate_rows', 'solve_count')
        if any(key not in diag for key in required):
            raise FatalEvaluationError('missing trial domain/rate diagnostics')
        if not diag['b4_valid']:
            raise FatalEvaluationError('B4 validity failed')
        for key in ('domain_first', 'extended_rate_rows', 'solve_count'):
            if not isinstance(diag[key], (int, np.integer)) or diag[key] < 0:
                raise FatalEvaluationError('invalid trial diagnostic: ' + key)
        if not np.isfinite(diag['ion_domain_max_temperature_K']) or diag['ion_domain_max_temperature_K'] <= 0:
            raise FatalEvaluationError('invalid ion-domain temperature')
        if not np.array_equal(value.profile.pressure_bar[[0, -1]], active_bounds):
            raise FatalEvaluationError('trial active pressure interval changed')
        report(dict(diag, event='evaluation', evaluation=evaluations,
                    mode='work' if isinstance(value, WorkThermalEvaluation) else 'strict',
                    requested_mode=request.mode, independent=independent,
                    elapsed_seconds=elapsed, temperature_bias_K=bias(value),
                    domain_changed=diag['domain_first'] != accepted.diagnostics['domain_first']))

    def run(profile, request, independent=False, seed=None):
        nonlocal evaluations, first_changed_reported, last_strict_seconds
        if independent and request.mode != 'strict':
            raise FatalEvaluationError('independent confirmation requires strict mode')
        if evaluations >= limits.maximum_evaluations:
            raise NumericalRefusal('thermal evaluation count exhausted; unconfirmed')
        restore(accepted.state)
        allowed = remaining()
        if request.mode == 'work':
            reserve = max(4800., 14400. if last_strict_seconds is None else last_strict_seconds)
            report(dict(event='work_time_reserve', reserve_seconds=reserve,
                        last_strict_seconds=last_strict_seconds, remaining_seconds=allowed))
            allowed -= reserve
            if allowed <= 0:
                raise ThermalTimeout('thermal wall budget reached strict confirmation reserve; unconfirmed')
        before = clock()
        evaluations += 1
        changed = not (np.array_equal(profile.pressure_bar, initial.profile.pressure_bar)
                       and np.array_equal(profile.temperature_K, initial.profile.temperature_K))
        try:
            with adapter_refusals():
                value = evaluate(profile, accepted.state if seed is None else seed,
                                 request=request, independent=independent,
                                 timeout_seconds=allowed)
        except (NumericalRefusal, FatalEvaluationError) as exc:
            elapsed = clock() - before
            report(dict(event='evaluation_refused', evaluation=evaluations,
                        mode=request.mode, independent=independent, elapsed_seconds=elapsed,
                        reason=str(exc), diagnostics=exc.diagnostics))
            if changed and not first_changed_reported:
                first_changed_reported = True
                report(dict(event='first_changed_evaluation', elapsed_seconds=elapsed,
                            solve_count=exc.diagnostics.get('solve_count'),
                            evaluation=evaluations, outcome='refused'))
            if isinstance(exc, FatalEvaluationError):
                raise
            if elapsed >= allowed:
                raise ThermalTimeout('thermal evaluation wall budget exhausted; unconfirmed') from exc
            remaining()
            raise
        elapsed = clock() - before
        if elapsed >= allowed:
            raise ThermalTimeout('thermal evaluation wall budget exhausted; unconfirmed')
        remaining()
        nodes = temperature_pressure_nodes(profile.pressure_bar, value.profile.pressure_bar)
        if not np.array_equal(profile.at(nodes), value.profile.at(nodes)):
            raise FatalEvaluationError('evaluation temperature differs from requested profile')
        diagnose(value, elapsed, independent, request)
        # A disk-started solve may be nearly converged. Its wall time does
        # not estimate the time needed by an independent strict evaluation.
        if (value.kind == 'strict' and value.diagnostics['solve_count'] > 0
                and not value.diagnostics.get('disk_started', False)):
            last_strict_seconds = elapsed
        if changed and not first_changed_reported:
            first_changed_reported = True
            report(dict(event='first_changed_evaluation', elapsed_seconds=elapsed,
                        solve_count=value.diagnostics['solve_count'], evaluation=evaluations,
                        outcome='completed'))
        if isinstance(value, WorkThermalEvaluation) and on_work is not None:
            on_work(value, evaluations, False)
        return value

    def retain(value, independent=False):
        nonlocal accepted, error
        accepted = value
        error = temperature_residual(value)[0]
        if not isinstance(value, WorkThermalEvaluation) and on_accepted is not None:
            on_accepted(value, evaluations, independent)

    def reject(reason):
        nonlocal relaxation, contractions
        restore(accepted.state)
        relaxation *= .5
        contractions = 0
        report(dict(event='rollback', reason=reason, relaxation=relaxation,
                    residual_K=error, mode='work' if isinstance(accepted, WorkThermalEvaluation) else 'strict'))
        if relaxation < limits.minimum_relaxation:
            raise NumericalRefusal('thermal relaxation below minimum; unconfirmed')

    try:
        remaining()
        if isinstance(initial, WorkThermalEvaluation):
            retain(run(initial.profile, strict, seed=initial.state))
        else:
            diagnose(initial, 0., False, strict)
        error = temperature_residual(accepted)[0]
        initial_error = error
        if resume_guess is not None:
            # Resume only supplies a state guess; all acceptance observations
            # and map histories are newly measured in this invocation.
            target, guess = resume_guess
            retain(run(target, strict, seed=guess))
            report(dict(event='resume_remeasured', evaluation=evaluations))
        strict_mode = error <= STRICT_RESIDUAL_K or initial_error <= STRICT_RESIDUAL_K
        relaxation = initial_relaxation(error)
        while True:
            remaining()
            if isinstance(accepted, WorkThermalEvaluation) and error <= STRICT_RESIDUAL_K:
                strict_mode = True
                retain(run(accepted.profile, strict, seed=accepted.state))
            if error <= limits.temperature_tolerance_K:
                # Both members of the heat comparison must be strict.
                if isinstance(accepted, WorkThermalEvaluation):
                    raise FatalEvaluationError('work estimate reached strict acceptance branch')
                try:
                    _, nodes, delta = temperature_residual(accepted)
                    target = ThermalProfile(nodes, accepted.profile.at(nodes) + delta)
                    confirmed = run(target, strict, True)
                    confirmed_error = temperature_residual(confirmed)[0]
                    heat, parts = heating_difference(accepted, confirmed)
                    report(dict(event='confirmation', residual_K=confirmed_error,
                                heating_difference=heat, component_differences=parts,
                                mode='strict'))
                    if (confirmed_error <= limits.temperature_tolerance_K
                            and heat <= limits.heating_tolerance):
                        retain(confirmed, True)
                        return ThermalResult(confirmed, confirmed_error, heat, parts,
                                             evaluations, clock()-started)
                    failure = 'independent confirmation failed'
                except ThermalTimeout:
                    raise
                except NumericalRefusal as exc:
                    failure = str(exc)
                reject(failure)
            _, nodes, delta = temperature_residual(accepted)
            proposal = ThermalProfile(nodes, accepted.profile.at(nodes) + relaxation*delta)
            request = strict if strict_mode else ThermalRequest(
                'work', work_scale*min(.2, .2*error/initial_error), work_scale*min(5., .1*error))
            try:
                trial = run(proposal, request)
                empirical = trial.diagnostics.get('empirical_work_stop', False)
                if isinstance(trial, WorkThermalEvaluation) and (
                        shadow_first_work or (empirical and shadow_first_empirical)):
                    measured = run(proposal, strict, seed=trial.state)
                    audit = compare_work_to_strict(trial, measured)
                    report(dict(event='work_strict_shadow', attempt=1, empirical_work_stop=empirical, **audit))
                    if not audit['passed']:
                        # Keep the strict map at this T and repeat from the same parent.
                        work_scale = .5
                        request = ThermalRequest('work', request.eta/2., request.dT_work_K/2.)
                        try:
                            retry = run(proposal, request)
                        except ThermalTimeout:
                            raise
                        except NumericalRefusal as exc:
                            raise FatalEvaluationError('Refined shadow evaluation failed',
                                                       exc.diagnostics) from exc
                        if isinstance(retry, WorkThermalEvaluation):
                            audit = compare_work_to_strict(retry, measured)
                            report(dict(event='work_strict_shadow', attempt=2, **audit))
                            if not audit['passed']:
                                raise FatalEvaluationError('Refined working map failed strict shadow', audit)
                        else:
                            # The retry reached strict convergence without producing a
                            # work estimate. Further temperature evaluations stay strict.
                            strict_mode = True
                            report(dict(event='shadow_retry_completed_strictly', attempt=2))
                    if empirical:
                        shadow_first_empirical = False
                    shadow_first_work = False
                    trial = measured
                trial_error = temperature_residual(trial)[0]
                if trial_error <= STRICT_RESIDUAL_K and isinstance(trial, WorkThermalEvaluation):
                    strict_mode = True
                    trial = run(proposal, strict, seed=trial.state)
                    trial_error = temperature_residual(trial)[0]
                contracts = trial_error + bias(trial) < error - bias(accepted)
                if not contracts and isinstance(trial, WorkThermalEvaluation):
                    refined = ThermalRequest('work', request.eta/2., request.dT_work_K/2.)
                    report(dict(event='refine_same_temperature', residual_K=trial_error,
                                eta=refined.eta, dT_work_K=refined.dT_work_K))
                    trial = run(proposal, refined, seed=trial.state)
                    trial_error = temperature_residual(trial)[0]
                    contracts = trial_error + bias(trial) < error - bias(accepted)
                if not contracts and (isinstance(trial, WorkThermalEvaluation)
                                      or isinstance(accepted, WorkThermalEvaluation)):
                    strict_mode = True
                    report(dict(event='resolve_contraction_strictly'))
                    if isinstance(trial, WorkThermalEvaluation):
                        trial = run(proposal, strict, seed=trial.state)
                        trial_error = temperature_residual(trial)[0]
                    if isinstance(accepted, WorkThermalEvaluation):
                        retain(run(accepted.profile, strict, seed=accepted.state))
                    contracts = trial_error < error
            except ThermalTimeout:
                raise
            except NumericalRefusal as exc:
                reject(str(exc))
                continue
            if not contracts:
                reject('undamped residual did not contract after resolving work uncertainty')
                continue
            retain(trial)
            strict_mode = strict_mode or error <= STRICT_RESIDUAL_K
            contractions += 1
            report(dict(event='accepted', residual_K=error, relaxation=relaxation,
                        evaluation=evaluations, temperature_bias_K=bias(accepted),
                        mode='work' if isinstance(accepted, WorkThermalEvaluation) else 'strict'))
            if contractions >= 2:
                relaxation = 1.
    except BaseException:
        restore(accepted.state)
        raise


def compare_work_to_strict(work, exact):
    if work.kind != 'work' or exact.kind != 'strict':
        raise FatalEvaluationError('Shadow check requires working and strict thermal maps')
    nodes = temperature_pressure_nodes(work.profile.pressure_bar, exact.profile.pressure_bar)
    if not np.array_equal(work.profile.at(nodes), exact.profile.at(nodes)):
        raise FatalEvaluationError('Shadow check temperature inputs differ')
    lo, hi = nodes[[0, -1]]
    nodes = temperature_pressure_nodes(nodes, work.thermal_star.pressure_bar, exact.thermal_star.pressure_bar)
    nodes = nodes[(lo <= nodes) & (nodes <= hi)]
    change = float(max(abs(work.thermal_star.at(nodes) - exact.thermal_star.at(nodes))))
    total, components = heating_difference(work, exact)
    return dict(passed=change <= work.dT_work_K and max([total, *components.values()]) <= .05,
                measured_temperature_difference_K=change, estimated_temperature_bias_K=work.temperature_bias_K,
                working_tolerance_K=work.dT_work_K, shell_power_difference=total,
                component_differences=components, work_E_K=temperature_residual(work)[0],
                strict_E_K=temperature_residual(exact)[0], work_solves=work.diagnostics['solve_count'],
                strict_solves=exact.diagnostics['solve_count'])
