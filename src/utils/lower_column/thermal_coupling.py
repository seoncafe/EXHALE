"""Map one accepted strict chemistry pair into a thermal equilibrium profile."""
import math
import numpy as np

from .thermal_fixed_point import ThermalEvaluation, ThermalProfile, FatalEvaluationError, NumericalRefusal, temperature_pressure_nodes
from .thermal_shell_power import ChemicalHeating, native_pressure_faces, thermal_pressure_faces


def validate_refresh(pc, held, info, confirmation, *, chemistry, state_provider, state_digest):
    """Require the final exact refresh and the source installed in chemistry."""
    if chemistry.state_hash(pc.wrk.usol) != confirmation['final_state']:
        raise FatalEvaluationError('Confirmed Photochem state differs from current state')
    if info['chemistry_state_hash'] != confirmation['final_state']:
        raise FatalEvaluationError('Driver heat belongs to another chemistry state')
    if info['source_hash'] != confirmation['fresh_hash']:
        raise FatalEvaluationError('Ion heat belongs to another refresh')
    if (chemistry.applied_source_hash(held) != confirmation['held_hash']
            or not np.array_equal(held, chemistry.native_custom_tendency(pc, pc.wrk.usol.copy()))):
        raise FatalEvaluationError('Installed ion source differs from the held source')
    ne = info['ne_in']
    if chemistry.applied_source_hash(ne) != info['ne_in_hash']:
        raise FatalEvaluationError('Electron input binding failed')
    state = state_provider(pc, electron_density=ne)
    if state_digest(state) != info['state_digest']:
        raise FatalEvaluationError('Native irradiation or electron input changed')
    return state


def validity_diagnostics(temperature, domain, b4_pass, extended_ids_at_hottest, solves):
    """Record the actual retained block and the rate decisions on the hottest node."""
    t = np.asarray(temperature)
    first, last = domain['first'], domain['last']
    if any(type(i) is bool or not isinstance(i, (int, np.integer)) for i in (first, last)):
        raise FatalEvaluationError('Nonintegral domain bounds')
    if t.ndim != 1 or last != len(t)-1 or not 0 <= first <= last or not np.all(np.isfinite(t) & (t > 0)):
        raise FatalEvaluationError('Invalid ion domain or temperatures')
    flags = np.asarray(b4_pass)
    if flags.dtype != bool or flags.shape != (last-first+1,) or not np.all(flags):
        raise FatalEvaluationError('A retained layer failed B4 or lacks a B4 result')
    ids = tuple(extended_ids_at_hottest)
    if (isinstance(extended_ids_at_hottest, str) or any(not isinstance(s, str) or not s for s in ids)
            or len(set(ids)) != len(ids)):
        raise FatalEvaluationError('Expected distinct identifiers of evaluated rates')
    return dict(domain_first=int(first), domain_last=int(last), b4_valid=True,
                b4_layers=flags.tolist(), ion_domain_max_temperature_K=float(max(t[first:])),
                hottest_native_layer=int(first+np.argmax(t[first:])),
                extended_rate_rows=len(ids), extended_rate_ids=sorted(ids), solve_count=solves)


def thermal_evaluation(profile, state, diagnostics, *, pc, heating, args, column, p_floor_bar,
                       adapter, emission):
    """Use the same conducted/exchange equations as the adapter at fixed composition."""
    T_reference, _, _, _ = adapter.reference_column_on_chemistry_grid(pc, args, column)
    z, dz = pc.var.z, pc.var.dz
    native_faces = pc.dat.planet_radius + np.r_[z-dz/2, z[-1]+dz[-1]/2]
    source = ChemicalHeating(native_faces, native_pressure_faces(pc), heating)
    from conducted_heat_column_balance import ThermalConvergenceError
    try:
        result = adapter.conducted_heat_column_state(pc, args, adapter.species_element_counts(pc),
                                                      emission, T_reference, p_floor_bar,
                                                      native_heating=source)
    except (ThermalConvergenceError, np.linalg.LinAlgError) as exc:
        raise NumericalRefusal('Thermal equation: '+str(exc),
                               {'solve_count': diagnostics['solve_count']}) from exc
    domain = result['domain']
    # Postprocessing can query other grids. Re-evaluate on the returned domain.
    power = source(domain)
    edges = thermal_pressure_faces(domain)
    remap = source.last_remap
    budget = result['budget']['relative_error']
    if not np.isfinite(budget) or abs(budget) > 1e-6:
        raise FatalEvaluationError(f'Thermal energy balance failed ({budget:g})')
    chemistry_p = adapter.chemistry_temperature_pressures(args, column, result)
    pn = temperature_pressure_nodes(profile.pressure_bar, chemistry_p)
    t_star = T_reference(pn*adapter.sch.BAR) + adapter.temperature_rise_at(result, pn*adapter.sch.BAR)
    result['T_reference_fn'] = T_reference
    state = dict(state, thermal_result=result)
    diagnostics = dict(diagnostics, thermal_energy_residual=float(budget),
                       outside_deep=dict(remap.below), prescribed_bottom=dict(remap.bottom),
                       above_face=dict(remap.above), remap_residual=dict(remap.residual))
    # The bottom half-cell is prescribed, hence zero applied power in every component.
    components = {k: np.r_[0., v[1:]] for k, v in remap.powers.items()}
    return ThermalEvaluation(profile, ThermalProfile(pn, t_star), edges, power, components,
                             state, diagnostics)


def adapter_result(outcome, history, *, reference_temperature=None, prescribed_deep_bar=None):
    evaluation = outcome.evaluation
    from .thermal_records import require_strict_evaluation
    proof = require_strict_evaluation(evaluation)
    res = dict(evaluation.state['thermal_result'], strict_proof=proof,
               outer_confirmation=dict(independent=True,state_hash=proof['state_hash'],
                   residual_K=float(outcome.residual_K), shell_power_difference=float(outcome.heating_difference),
                   thermal_energy_residual=float(evaluation.diagnostics['thermal_energy_residual'])))
    # Output temperature and match belong to the final accepted chemistry profile.
    from functools import partial
    from ._temperature_grid import temperature_at_pressure
    res['chemistry_temperature_at_pressure'] = partial(
        temperature_at_pressure, evaluation.profile, reference_temperature=reference_temperature,
        prescribed_deep_bar=prescribed_deep_bar)
    res['iterations'] = len(history)
    res['T_match_history'] = list(history)
    res['T_match'] = float(evaluation.profile.at(res['domain']['p_bar'][-1]))
    res['dT_match'] = float(res['T_match']-res['domain']['T0'][-1])
    return evaluation.state['forced_pc'], res


def verify_thermal_balance(thermal_module, column, result, heating):
    """Recompute the local residual and boundary budget on the returned T."""
    d = result['domain']
    geom = d['geom']
    transfer = result['transfer']
    D = column.net_cooling_function(d, result['treatment'], transfer)
    if 'exchange_heating' in result:
        exchange = np.asarray(result['exchange_heating'])
        D = column._with_heating(d, D, lambda dd: exchange)
    if heating is not None:
        D = column._with_heating(d, D, heating)
    c = column.face_coefficient_function(d)
    b = column.face_offset_function(d)
    terms = thermal_module.balance_terms(geom, result['F'], result['T'], c, D,
                                        d['T0'], b, d['H0'])
    scale = thermal_module.balance_scale(geom, result['F'], d['T0'], c, D,
                                        d['T0'], b, d['H0'])
    local = float(np.max(abs(terms['R'][1:]))/scale)
    excess, bottom, top = thermal_module.discrete_energy_budget(
        geom, result['T'], terms['q'], result['F'], D)
    held_reference = math.fsum(d['H0'][1:]) if d['H0'] is not None else 0.
    budget = math.fsum([excess, bottom, -top, -held_reference])/scale
    # The implemented Newton solver allows 1e-10 normally and <1e-6 only
    # with its independently checked relative correction <1e-12. No Newton
    # correction is returned, so this verifies the maximal allowed residual;
    # acceptance of the rounding-floor branch remains the solver's check.
    from .thermal_fixed_point import FatalEvaluationError
    if not (local < 1e-6 and abs(budget) < 1e-6):
        raise FatalEvaluationError('Returned thermal state fails local or boundary energy balance')
    return dict(local_residual_relative=local, boundary_residual_relative=budget,
                nominal_newton_tolerance=1e-10, rounding_residual_limit=1e-6,
                rounding_temperature_correction_limit=1e-12,
                scale_r2_units=scale, bottom_flux_r2_units=bottom,
                prescribed_bottom_heat_r2_units=float(heating(d)[0]) if heating else 0.,
                top_flux_r2_units=top, net_cooling_r2_units=excess,
                reference_radiative_heating_r2_units=held_reference)

