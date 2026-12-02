"""Independent matched native atmospheres and full-column D2 measurements.

No CLI parsing, driver selection, scientific execution, or file output occurs
on import. The caller supplies the selected chemistry/runtime modules.
"""
import math
import time
import numpy as np
from .thermal_fixed_point import FatalEvaluationError, NumericalRefusal, ThermalTimeout, chemistry_refusal


def _equal_mapping(a, b, label):
    if set(a) != set(b) or any(not np.array_equal(a[k], b[k]) for k in a):
        raise FatalEvaluationError(label + ' changed')


def _native_grid(pc):
    return {k: np.asarray(getattr(pc.var, k)).copy()
            for k in ('z', 'dz', 'temperature', 'edd')}


def check_matched_pair(control, forced, *, chemistry):
    """Require actual physical grids, species, field, and imposed BCs to match."""
    if control is forced:
        raise FatalEvaluationError('control and forced share an atmosphere')
    _equal_mapping(_native_grid(control), _native_grid(forced), 'native pair grid')
    a, b = chemistry.column_invariant(control), chemistry.column_invariant(forced)
    _equal_mapping(a, b, 'physical pair conditions')
    if list(control.dat.species_names) != list(forced.dat.species_names):
        raise FatalEvaluationError('native pair species order differs')


def initialize_trial_pair(restore, grid, control_usol, forced_usol, *, chemistry):
    """Fresh instances, respective warm guesses, fixed native faces and T(z).

    ``grid`` is TrialGrid. The parent maps the proposed T(p) onto this single
    prescribed physical grid before this call. Composition-dependent pressure
    remapping on each atmosphere separately would violate the matched pair.
    Density evolves freely except for each unchanged physical imposed BC.
    """
    moving = getattr(restore, 'restores_warm_state', False)
    guesses = (control_usol, forced_usol)
    columns = [restore(warm_state=guess) for guess in guesses] if moving else [restore(), restore()]
    if columns[0] is columns[1]:
        raise FatalEvaluationError('restore returned a shared atmosphere')
    for pc, guess in zip(columns, guesses):
        if moving:
            # Moving factory already transferred this old-grid warm guess.
            guess = pc.wrk.usol.copy()
        boundary = chemistry.native_boundary(pc)
        radiation = {k: chemistry.column_invariant(pc)[k] for k in
                     ('photon_flux', 'diurnal_fac', 'photon_scale_factor')}
        guess = np.array(guess, dtype=float, copy=True, order='F')
        if guess.shape != pc.wrk.usol.shape or not np.all(np.isfinite(guess)):
            raise FatalEvaluationError('invalid native warm-start state')
        for key in ('z', 'dz', 'edd'):
            if not np.array_equal(getattr(pc.var, key), grid.fields[key]):
                raise FatalEvaluationError('trial ' + key + ' differs from restored physical grid')
        chemistry.require_dedicated(pc)
        # Native setter refuses a live integrator or persistent profile.
        pc.destroy_stepper()
        pc.clear_press_temp_edd_profile()
        pc.var.toa_pressure_maintenance.enabled = False
        pc.set_temperature(np.array(grid.fields['temperature'], copy=True))
        pc.initialize_robust_stepper(guess)
        pc.production_and_loss(str(pc.dat.species_names[0]), pc.wrk.usol.copy())
        chemistry.check_mode(pc)
        chemistry.check_imposed(pc, pc.wrk.usol, chemistry.imposed_lower_condition(pc),
                                'trial initialization')
        grid.radiation_reference(pc, {})
        _equal_mapping(boundary, chemistry.native_boundary(pc), 'imposed boundary')
        _equal_mapping(radiation, {k: chemistry.column_invariant(pc)[k] for k in radiation},
                       'incident radiation')
    check_matched_pair(*columns, chemistry=chemistry)
    return tuple(columns)


def solve_control_accepted(pc, transport_time, *, chemistry, step_budget=100000,
                           error_budget=100, wall_budget=3600., record=None):
    """Photochem convergence AND compensated native RHS tolerance, no source."""
    before = chemistry.column_invariant(pc)
    record = {} if record is None else record
    start = time.monotonic()
    try:
        chemistry.solve_control(pc, step_budget=step_budget, error_budget=error_budget,
                                wall_budget=wall_budget, record=record)
        zero = np.zeros((pc.var.nz, pc.dat.nq))
        chemistry.shared_forcing(pc).install(zero)
        residual = chemistry.residual_test(pc, pc.wrk.usol.copy(), zero, transport_time)
    except chemistry.NumericalCouplingRefusal as exc:
        raise chemistry_refusal(str(exc), {'control_record': record}) from exc
    _equal_mapping(before, chemistry.column_invariant(pc), 'control conditions')
    if time.monotonic() - start >= wall_budget:
        raise ThermalTimeout('control wall budget exhausted', {'control_record': record})
    if residual['held']['status'] != 'pass':
        raise NumericalRefusal('control native RHS tolerance not satisfied',
                               {'control_record': record, 'native_residual': residual})
    if np.any(chemistry.native_custom_tendency(pc, pc.wrk.usol.copy())):
        raise FatalEvaluationError('zero-ion control has a custom source')
    record['native_residual'] = residual
    return record


def native_face_fluxes(pc, measurement, *, runtime):
    """The measure_pair.face_fluxes formula on this actual trial atmosphere.

    The archived function restores the archive internally, which is unsuitable
    at changed T. Read its identical transport stencil from the live object.
    """
    from .atmospheric_transport import interior_faces
    pc.production_and_loss(str(pc.dat.species_names[0]), measurement['usol'])
    coefficients, state, *_ = runtime.extract.coefficients(pc)
    if not np.array_equal(state, measurement['usol']):
        raise FatalEvaluationError('transport coefficient state differs from measured state')
    flux, *_ = interior_faces(coefficients, state, np.asarray(pc.var.dz))
    flux[[0, -1]] = measurement['face_flux'][[0, -1]]
    return flux


def measure_d2_pair(snapshot, control_pc, forced_pc, held, *, runtime, chemistry,
                    closure_rtol=1e-8, closure_atol=1e-12):
    """Full native-column D2, retaining stock rate and both boundary fluxes.

    ``held`` is the tendency actually installed, not the final exact refresh.
    No ion-domain slice is applied to the neutral difference.
    """
    from .ion_induced_neutral_heat import pair_heat
    from .neutral_enthalpy import formation_enthalpy
    check_matched_pair(control_pc, forced_pc, chemistry=chemistry)
    common = {key: snapshot[key] for key in
              ('stoich', 'photon', 'photonums', 'radiative', 'pairs')}
    common['dz'] = np.asarray(control_pc.var.dz).copy()
    common['h0'] = h0 = formation_enthalpy(snapshot)
    control = runtime.measurement(snapshot, control_pc)
    forced = runtime.measurement(snapshot, forced_pc)
    if np.any(control['process_custom_rate']):
        raise FatalEvaluationError('D2 control has a custom source')
    held = np.asarray(held, dtype=float)
    if held.shape != (len(common['dz']), len(h0)) or not np.all(np.isfinite(held)):
        raise FatalEvaluationError('invalid D2 held source')
    if not np.array_equal(forced['process_custom_rate'], held):
        raise FatalEvaluationError('D2 held source differs from native custom-rate readback')
    if set(control) != set(forced):
        raise FatalEvaluationError('native process measurement fields differ')
    pair = pair_heat(common, control, forced)
    def enthalpy(values):
        return np.array([math.fsum(row*h0) for row in values])
    dh = common['stoich'] @ h0
    photon = common['photon']
    photo = (forced['signed']-control['signed'])[:, photon] @ dh[photon]
    other_keys = [key for key in control if key.startswith('process_') and key not in (
        'process_custom_rate', 'process_vertical_transport', 'process_lower_boundary_flux',
        'process_upper_boundary_flux')]
    other = np.zeros(len(common['dz']))
    for key in other_keys:
        other += enthalpy(forced[key] - control[key])
    fc = native_face_fluxes(control_pc, control, runtime=runtime)
    ff = native_face_fluxes(forced_pc, forced, runtime=runtime)
    face = enthalpy(ff-fc)
    terms = dict(delta_R=pair['release'], delta_S_UV=pair['storage_uv'],
                 d2_net=pair['neutral_heat'], h0_S_ion=enthalpy(held),
                 delta_subedge_storage=photo-pair['storage_uv'],
                 delta_RHS_h0=enthalpy(forced['rhs_reported']-control['rhs_reported']),
                 delta_other_process_h0=other)
    dz = common['dz']
    column = {key: math.fsum(value*dz) for key, value in terms.items()}
    pieces = [terms['d2_net'], -terms['h0_S_ion'], -terms['delta_subedge_storage'],
              terms['delta_RHS_h0'], -other]
    closure = math.fsum(math.fsum(row*dz) for row in pieces) - face[0] + face[-1]
    scale = math.fsum(math.fsum(abs(row)*dz) for row in pieces) + abs(face[0]) + abs(face[-1])
    tolerance = closure_atol + closure_rtol*scale + 64*np.finfo(float).eps*scale
    if not np.isfinite(closure) or abs(closure) > tolerance:
        raise FatalEvaluationError(f'D2 energy closure failed: {closure:g} > {tolerance:g}')
    return dict(terms=terms, column=column, closure_residual=closure,
                closure_tolerance=tolerance, face_enthalpy_difference=face,
                control_face_flux=fc, forced_face_flux=ff,
                control=control, forced=forced)
