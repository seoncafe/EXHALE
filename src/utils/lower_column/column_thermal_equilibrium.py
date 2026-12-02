"""Thermal iteration with measured chemistry truncation and in-solve grid placement."""
from functools import partial
from pathlib import Path
import time
import numpy as np

from .thermal_fixed_point import (iterate_inexact_thermal, ThermalRequest, ThermalProfile,
                                FatalEvaluationError, NumericalRefusal, ThermalTimeout)
from .thermal_coupling import thermal_evaluation, adapter_result
from .thermal_records import save_thermal_checkpoint
from ._strict_thermal_trial import chemistry_at_temperature
from ._retained_thermal_map import RetainedThermalMap
from ._work_thermal_map import placement_errors
from ._moving_grid import make_moving_restore
from ._temperature_grid import predict_native_grid, sample_native_grid, temperature_at_pressure
from ._strict_pair_index import placement_identity, encoded, digest
from ._chemistry_guess import ChemistryGuesses, check_start, pair_from_guess
from .pressure_grid import TrialGrid


def next_placement(state, error, parent, half, corrections, mode, solve_count):
    if mode == 'work' and corrections >= 3:
        raise NumericalRefusal('Grid placement correction limit reached',dict(solve_count=solve_count))
    if parent is not None and error >= parent[0]:
        if half:
            raise NumericalRefusal('Half placement correction did not contract',dict(solve_count=solve_count))
        return parent[1],parent,True
    return state,(error,state),False


def solve_lower_column(initial, *, snapshot, driver, runtime, chemistry, refresh_module,
                       q_ir, atomization, restore_archive, adapter, args, column, floor,
                       emission, report, limits, deep_reference, pair_index, guesses,
                       invocation_started=None):
    match = float(args.p_match)
    deep = dict(reference_temperature=deep_reference, prescribed_deep_bar=floor)
    p_ref = np.asarray(column[0])/adapter.sch.BAR
    def eddy(p):
        k = adapter.sch.eddy_diffusion_coefficient(p,args)
        return (np.broadcast_to(k,p.shape).copy() if k is not None else
                np.interp(np.log(p),np.log(p_ref[::-1]),column[2][::-1]))
    root = Path(getattr(args, '_thermal_restart_dir', args.run_dir))
    strict_dir = root/'thermal_trials'
    strict_dir.mkdir(parents=True, exist_ok=True)
    seed = initial.state
    history = []
    sequence = max([int(x.stem.split('_')[-1]) for x in strict_dir.glob('trial_[0-9]*.npz')] or [0])
    installed = [seed['forced_pc']]
    def restore(state):
        pc = state['forced_pc']
        for old in installed[:]:
            if old is not pc:
                chemistry.release_forcing(old)
                installed.remove(old)
        if not np.array_equal(pc.wrk.usol, state['ion_pair']['state']):
            raise FatalEvaluationError('Rollback chemistry state identity differs')
        chemistry.shared_forcing(pc).install(state['ion_pair']['held'])
        if not np.array_equal(chemistry.native_custom_tendency(pc, pc.wrk.usol.copy()),
                              state['ion_pair']['held']):
            raise FatalEvaluationError('Rollback ion source readback differs')
        if all(old is not pc for old in installed):
            installed.append(pc)
        if 'radiation_response' in state:
            adapter.FACE_RADIATION['response'] = state['radiation_response']

    def validate_placement(data):
        # Recreate the native nodes, T and eddy diffusion from the saved hydrostatic
        # prediction under the live target profile and physical adapter settings.
        check_start(data, seed['forced_pc'], chemistry)
        conditions = data['conditions']
        z, ln_p = (np.asarray(x, dtype=float) for x in conditions['placement']['prediction'])
        top = conditions['geometry']['top']
        if (z.ndim != 1 or len(z) < 2 or z.shape != ln_p.shape or abs(z[-1]-top) > 1.e-6
                or not np.all(np.isfinite([z, ln_p])) or np.any(np.diff(z) <= 0)
                or np.any(np.diff(ln_p) >= 0)):
            raise FatalEvaluationError('Invalid saved hydrostatic placement')
        prescribed = ThermalProfile(*data['target_profile'])
        if not np.array_equal(prescribed.pressure_bar[[0,-1]], initial.profile.pressure_bar[[0,-1]]):
            raise FatalEvaluationError('Saved target has a different prescribed active interval')
        rebuilt = sample_native_grid(restore_archive(), (top, z, ln_p), prescribed, eddy, **deep)
        if any(not np.array_equal(value, data['grid'][key]) for key, value in rebuilt.fields.items()):
            raise FatalEvaluationError('Restored placement differs from physical target')

    # Select before this invocation writes new iterates. All records used here
    # are guesses; the restored target will get a fresh strict measurement.
    saved = guesses.latest('placed', validate=validate_placement)
    sequence = max(sequence, guesses.max_evaluation)

    def same_target(data, profile):
        return all(np.array_equal(saved_nodes, live_nodes) for saved_nodes, live_nodes in
                   zip(data['target_profile'], (profile.pressure_bar, profile.temperature_K)))

    def warm_guess(selected):
        if selected is None:
            return None
        data, _, _ = selected
        top = data['conditions']['geometry']['top']
        grid = TrialGrid(**data['grid'])
        profile = ThermalProfile(*data['target_profile'])
        pc = make_moving_restore(restore_archive, grid, chemistry=chemistry,
                                 previous_grid=grid, previous_top_cm=top, target_top_cm=top)()
        pc.initialize_robust_stepper(data['forced_usol'])
        pc.production_and_loss(str(pc.dat.species_names[0]), pc.wrk.usol.copy())
        pair = pair_from_guess(data, chemistry)
        if not np.array_equal(pc.wrk.usol, pair['state']):
            raise FatalEvaluationError('Numerical start changed on its authenticated grid')
        chemistry.check_source(pc, pair['held'], {}, 'saved ion source', pair['held_gamma'])
        prediction = (top, *(np.asarray(a) for a in data['conditions']['placement']['prediction']))
        return profile, dict(forced_pc=pc, control_usol=data['control_usol'], grid=grid, ion_pair=pair,
                             saved_prediction=prediction, disk_start=True, wind_face_radius_cm=seed['wind_face_radius_cm'])

    def evaluate(profile, previous, *, request, independent, timeout_seconds, initial_placement=False):
        nonlocal sequence
        sequence += 1
        deadline = time.monotonic()+timeout_seconds
        warm = previous
        calls = corrections = 0
        ceiling = float('inf')
        parent = None
        half = False
        started_from_disk = bool(warm.get('disk_start'))
        retained = [warm['forced_pc']] if started_from_disk else []
        result_pc = None
        try:
            while True:
                now = time.monotonic()
                placement_deadline = now + limits.placement_budget(deadline, now)
                pc = warm['forced_pc']
                prediction = warm.get('saved_prediction') if not independent and corrections == 0 else None
                restored_placement = prediction is not None
                if prediction is None:
                    prediction = predict_native_grid(pc,profile,match,adapter,**deep)
                if half:
                    # Scale the altitude displacement from the actual pressure knots,
                    # then place and converge the two atmospheres on the resulting grid.
                    z = prediction[1]
                    base = pc.var.bottom_atmos
                    top = .5*(prediction[0]+pc.var.top_atmos)
                    prediction = (top,base+(z-base)*(top-base)/(z[-1]-base),prediction[2])
                template = restore_archive()
                grid = sample_native_grid(template,prediction,profile,eddy,**deep)
                del template
                if initial_placement and saved is not None and corrections == 0 and not restored_placement:
                    # Authenticate on the original faces. A nearby prediction may
                    # initialize the same prescribed T(p); placement is measured again.
                    def nearby_prediction(data):
                        validate_placement(data)
                        if not same_target(data, profile):
                            raise FatalEvaluationError('Different prescribed temperature profile')
                        old_z, old_ln_p = (np.asarray(a) for a in data['conditions']['placement']['prediction'])
                        new_z, new_ln_p = prediction[1:]
                        if old_z[0] != new_z[0]:
                            raise FatalEvaluationError('Hydrostatic bottom altitude differs')
                        # The displacement in log pressure is piecewise linear. Its
                        # extrema occur at knots, including the larger top altitude.
                        z = np.union1d(old_z, new_z)
                        def log_pressure(knots, values):
                            return (np.interp(z, knots, values) + np.maximum(0., z-knots[-1])
                                    * (values[-1]-values[-2])/(knots[-1]-knots[-2]))
                        offset = np.max(abs(log_pressure(old_z, old_ln_p)-log_pressure(new_z,new_ln_p)))
                        if (offset > adapter.TOP_FACE_TOL or
                            np.max(abs(data['grid']['temperature']-grid.fields['temperature'])) > 1.):
                            raise FatalEvaluationError('Initial hydrostatic prediction exceeds strict placement scale')
                    match_start = guesses.latest('placed', validate=nearby_prediction)
                    if match_start is not None:
                        _, warm = warm_guess(match_start)
                        pc = warm['forced_pc']
                        retained.append(pc)
                        restored_placement = started_from_disk = True
                        prediction = warm['saved_prediction']
                        grid = warm['grid']
                factory = make_moving_restore(restore_archive,grid,chemistry=chemistry,
                              previous_grid=warm['grid'],target_top_cm=prediction[0],previous_top_cm=pc.var.top_atmos)
                if restored_placement:
                    # Saved densities already belong to these faces; install them after
                    # placing the fresh atmosphere. Omitting restores_warm_state
                    # tells initialize_trial_pair to install these exact samples.
                    placed_factory = factory
                    def factory():
                        return placed_factory()
                binding = placement_identity(pair_index.configuration,profile,warm,grid,prediction[0],independent)
                binding.update(evaluation=sequence,placement=corrections+1,mode=request.mode)
                location = dict(prediction=[knots.tolist() for knots in prediction[1:]],
                                evaluation=sequence, placement=corrections+1, independent=independent)
                target = dict(role='placed', grid=grid, profile=profile, top=prediction[0],
                              placement=location)
                binding = guesses.bind(binding, **target)
                grid_id = digest(encoded(binding))
                def placement(col, mode, n):
                    error = placement_errors(col,profile,match,prediction,adapter,deep,
                                            request.dT_work_K if mode=='work' else None)
                    report(dict(event='physical_grid_check',evaluation=sequence,placement=corrections+1,
                                mode=mode, independent=independent,placement_solve_count=n,
                                cumulative_solve_count=calls+n,**error))
                    return error
                def measure(col,heat,diag):
                    return thermal_evaluation(profile,dict(heating=heat),diag,pc=col,heating=heat,
                            args=args,column=column,p_floor_bar=floor,adapter=adapter,emission=emission)
                monitor = RetainedThermalMap(request,placement,measure,snapshot,chemistry,runtime,driver,
                                             q_ir,report,ceiling)
                available = placement_deadline-time.monotonic()
                if available <= 0:
                    raise ThermalTimeout('Moving chemistry evaluation wall budget exhausted')
                try:
                    state = chemistry_at_temperature(snapshot,driver,grid,factory,warm,runtime=runtime,
                        chemistry=chemistry,refresh_module=refresh_module,q_ir=q_ir,atomization=atomization,
                        timeout_seconds=available,report=report,checkpoint=(pair_index,binding),
                        monitor=monitor,mode=request.mode,grid_id=grid_id,
                        guess_callback=partial(guesses.callback, expected_grid_id=grid_id, solve_sequence=binding['guess_sequence'], **target))
                except (FatalEvaluationError,NumericalRefusal) as error:
                    error.diagnostics['solve_count'] = calls + error.diagnostics.get('solve_count',0)
                    raise
                col = state['forced_pc']
                retained.append(col)
                state['wind_face_radius_cm'] = seed['wind_face_radius_cm']
                count = state['diagnostics']['solve_count']
                status = state.get('status','confirmed')
                if status == 'WORK_CONFIRMED':
                    report(dict(event='work_confirmation_requires_strict_grid',evaluation=sequence))
                    request = ThermalRequest('strict')
                    warm = state
                    calls += count
                    continue
                mode = 'strict' if status=='confirmed' else state['mode']
                check = placement(col,mode,count)
                calls += count
                if time.monotonic() >= deadline:
                    raise ThermalTimeout('Moving chemistry evaluation wall budget exhausted',dict(solve_count=calls))
                if status=='REGRID' or check['normalized_placement_error']>1:
                    if mode == 'strict':
                        request = ThermalRequest('strict')
                    warm,parent,half = next_placement(state,check['normalized_placement_error'],
                                            parent,half,corrections,mode,calls)
                    corrections += 1
                    ceiling = min(ceiling,monitor.ceiling)
                    continue
                if status == 'WORK_READY':
                    value = monitor.working_evaluation(state)
                else:
                    value = thermal_evaluation(profile,state,state['diagnostics'],pc=col,heating=state['heating'],
                                    args=args,column=column,p_floor_bar=floor,adapter=adapter,emission=emission)
                native = col.wrk.pressure_hydro/adapter.sch.BAR
                value.diagnostics.update(check,solve_count=calls, disk_started=started_from_disk,
                    realized_thermal_residual_K=float(max(abs(col.var.temperature-
                        temperature_at_pressure(value.thermal_star,native,**deep)))))
                value.state['radiation_response'] = adapter.FACE_RADIATION.get('response')
                history.append(float(profile.at(match)))
                result_pc = col
                return value
        finally:
            # Returning columns are used for hydrostatic predictions and saved
            # densities. Keep their physical source until that use is complete.
            for col in retained:
                if col is not result_pc:
                    chemistry.release_forcing(col)
            if previous.get('disk_start') and previous.get('forced_pc') is not result_pc:
                previous.pop('forced_pc', None)
            if result_pc is not None:
                installed.append(result_pc)

    strict_records = []
    def persist_strict(ev, count, confirmed):
        record = save_thermal_checkpoint(strict_dir, ev, sequence, confirmed)
        strict_records.append((bool(confirmed), record))

    # A fresh strict placement is required for the initial candidate too.
    initial = evaluate(initial.profile, initial.state, request=ThermalRequest('strict'),
                       independent=False, initial_placement=True, timeout_seconds=limits.wall_seconds-(time.monotonic()-(invocation_started or time.monotonic())))
    persist_strict(initial, sequence, False)
    # The initial placement has already measured this prescribed T(p) strictly.
    resumed = warm_guess(saved) if saved is not None and not same_target(saved[0], initial.profile) else None
    try:
        result = iterate_inexact_thermal(initial,evaluate,restore,report=report,limits=limits,
                      on_accepted=persist_strict,resume_guess=resumed,invocation_started=invocation_started,
                      shadow_first_work=True)
    finally:
        if resumed is not None and 'forced_pc' in resumed[1]:
            chemistry.release_forcing(resumed[1]['forced_pc'])
    accepted = result.evaluation.state
    restore(accepted)
    if not np.array_equal(chemistry.native_custom_tendency(accepted['forced_pc'],accepted['ion_pair']['state']),
                          accepted['ion_pair']['held']):
        raise FatalEvaluationError('Final strict held-source readback differs')
    report(dict(event='thermal_confirmation',temperature_residual_K=result.residual_K,
                heating_difference=result.heating_difference,evaluations=result.evaluations))
    forced, record = adapter_result(result,history, reference_temperature=deep_reference,prescribed_deep_bar=floor)
    candidates = [item for confirmed, item in strict_records if not confirmed]
    # The fresh initial strict state may itself meet the outer tolerance.
    if not candidates and 'evaluation_checkpoint' in initial.diagnostics:
        candidates = [initial.diagnostics['evaluation_checkpoint']]
    if not candidates or not strict_records or not strict_records[-1][0]:
        raise FatalEvaluationError('Candidate and independent strict checkpoint digests are required')
    record['candidate_evaluation_sha256'] = candidates[-1]['sha256']
    record['independent_evaluation_sha256'] = strict_records[-1][1]['sha256']
    record['completion_diagnostics'] = dict(result.evaluation.diagnostics)
    record['final_evaluation'] = result.evaluation
    record['trial_fingerprint'] = getattr(args, '_trial_fingerprint', None)
    return forced, record



def thermal_boundary_configuration(pc, chemistry, trial_fingerprint):
    """Bind numerical starts to imposed boundaries and deep composition."""
    from .thermal_checkpoints import array_identity
    from .chemical_state import equilibrium_reference_identity
    boundary=chemistry.native_boundary(pc)
    return dict(trial_fingerprint=trial_fingerprint,
                equilibrium_reference=equilibrium_reference_identity(pc),
                imposed_boundary_sha256=digest(encoded(
                    {key:array_identity(value) for key,value in boundary.items()})))


def run_coupled_column(pc, args, column, floor, emission, *, adapter, runtime, report=None,
                       limits=None):
    """Solve a live matched control/forced column and independently confirm its heat.

    ``runtime.restore`` returns a fresh copy of this trial's physical atmosphere;
    persisted records supply guesses only and never certify convergence.
    """
    from . import neutral_ion_forcing as chemistry
    from . import ion_chemical_equilibrium as refresh
    from .ion_reaction_data import load_driver
    from . import h3p_ir_loss
    from .neutral_enthalpy import formation_enthalpy
    from .column_diagnostics import atomization_energy
    from .thermal_fixed_point import ThermalLimits, adapter_refusals
    from .thermal_checkpoints import StrictPairIndex
    started = getattr(args, '_thermal_invocation_started', time.monotonic())
    limits = limits or ThermalLimits()
    report = report or (lambda event: print('thermal feedback', event, flush=True))
    fingerprint = getattr(args, '_trial_fingerprint', None)
    if not isinstance(fingerprint, str) or len(fingerprint) != 64:
        raise FatalEvaluationError('A bound physical trial fingerprint is required')
    if column is None or floor is None or not np.isfinite(floor) or floor <= args.p_match:
        raise FatalEvaluationError('Coupled thermal solution requires its live climate and deep boundary')
    snapshot = runtime.snapshot
    driver = load_driver()
    grid = TrialGrid(pc.var.z, pc.var.dz, pc.var.temperature, pc.var.edd)
    usol = pc.wrk.usol.copy()
    held = np.zeros((pc.var.nz, pc.dat.nq))
    pair = dict(state=usol, state_hash=chemistry.state_hash(usol), held=held,
                held_hash=chemistry.applied_source_hash(held),
                held_gamma=np.zeros((2,)+held.shape), ne=np.zeros(pc.var.nz),
                restart=None, restart_note='fresh physical trial', label='initial guess', iterate=0)
    seed = dict(forced_pc=pc, grid=grid, control_usol=usol.copy(), ion_pair=pair)
    root = Path(getattr(args, '_thermal_restart_dir', args.run_dir))
    root.mkdir(parents=True, exist_ok=True)
    configuration = thermal_boundary_configuration(pc,chemistry,fingerprint)
    index = StrictPairIndex(root/'inner_pairs', configuration)
    atomization = atomization_energy(snapshot, formation_enthalpy(snapshot))
    # The pristine physical input is the anchor throughout both invocations;
    # converged densities vary slightly with the numerical starting point.
    names = list(pc.dat.species_names[:pc.dat.nq])
    anchor = dict(state_hash=pair['state_hash'], held_hash=pair['held_hash'])
    guesses = ChemistryGuesses(root, configuration, anchor, names, report)
    climate_profile = ThermalProfile(pc.wrk.pressure_hydro / adapter.sch.BAR, pc.var.temperature)
    top = float(pc.var.top_atmos)
    target = dict(role='initial', grid=grid, profile=climate_profile, top=top,
                  placement=dict(evaluation=0, placement=0, independent=False))
    saved = guesses.latest('initial', grid=grid, profile=climate_profile, top=top,
                           placement=target['placement'], validate=lambda data: check_start(data, pc, chemistry))
    if saved is not None:
        data, _, _ = saved
        seed.update(control_usol=data['control_usol'], ion_pair=pair_from_guess(data, chemistry),
                    disk_start=True)
    initial_binding = guesses.bind(dict(configuration=configuration, mode='strict',
                                       independent=False, evaluation=0, placement=0), **target)
    grid_id = digest(encoded(initial_binding))
    initial_state = chemistry_at_temperature(snapshot, driver, grid, runtime.restore, seed,
        runtime=runtime, chemistry=chemistry, refresh_module=refresh, q_ir=h3p_ir_loss.q_ir,
        atomization=atomization, timeout_seconds=limits.placement_budget(started + limits.wall_seconds, time.monotonic()),
        report=report, checkpoint=(index, initial_binding),
        grid_id=grid_id, guess_callback=partial(guesses.callback, expected_grid_id=grid_id, solve_sequence=initial_binding['guess_sequence'], **target))
    reference, _, _, _ = adapter.reference_column_on_chemistry_grid(pc, args, column)
    deep_reference = lambda p: reference(np.asarray(p)*adapter.sch.BAR)
    forced = initial_state['forced_pc']
    native = forced.wrk.pressure_hydro/adapter.sch.BAR
    bottom = np.exp(np.log(native[0]) + (forced.var.bottom_atmos-forced.var.z[0])*
                     np.log(native[1]/native[0])/(forced.var.z[1]-forced.var.z[0]))
    match_T = float(np.interp(np.log(args.p_match), np.log(native[::-1]),
                              forced.var.temperature[::-1]))
    profile = ThermalProfile(np.r_[bottom,native,args.p_match],
                             np.r_[deep_reference(bottom),forced.var.temperature,match_T])
    # The first converged bootstrap prescribes the pressure-coordinate problem.
    # A fresh inner solution measures its state on that same outer domain.
    profile = guesses.prescribed_profile(profile, initial_binding['guess_conditions']['geometry'])
    face = adapter.FACE_RADIATION.get('face')
    if face is None:
        raise FatalEvaluationError('Coupled thermal state requires its consumed wind face')
    radius = face.get('face_radius_cm', face.get('radius_cm'))
    if radius is None:
        lines = Path(args.wind_face_optical_depth).read_text().splitlines()
        values = [float(x.split()[2]) for x in lines if x.startswith('# face_radius_cm ')]
        if len(values) != 1:
            raise FatalEvaluationError('Missing matching-face radius')
        radius = values[0]
    initial_state['wind_face_radius_cm'] = float(radius)
    with adapter_refusals():
        first = thermal_evaluation(profile, initial_state, initial_state['diagnostics'],
            pc=forced, heating=initial_state['heating'], args=args,column=column,
            p_floor_bar=floor,adapter=adapter,emission=emission)
    first.state['radiation_response'] = adapter.FACE_RADIATION.get('response')
    trials = root/'thermal_trials'
    trials.mkdir(parents=True, exist_ok=True)
    return solve_lower_column(first,snapshot=snapshot,driver=driver,runtime=runtime,
        chemistry=chemistry,refresh_module=refresh,q_ir=h3p_ir_loss.q_ir,atomization=atomization,
        restore_archive=runtime.restore,adapter=adapter,args=args,column=column,floor=floor,
        emission=emission,report=report,limits=limits,deep_reference=deep_reference,
        pair_index=index,guesses=guesses,invocation_started=started)
