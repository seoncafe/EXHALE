"""Exact chemistry and native heating for one prescribed temperature grid."""
import time
import numpy as np

from .thermal_coupling import validate_refresh, validity_diagnostics
from .thermal_fixed_point import NumericalRefusal, ThermalTimeout, FatalEvaluationError, chemistry_refusal
from .thermal_shell_power import assemble_native_heating
from .neutral_chemical_equilibrium import initialize_trial_pair, solve_control_accepted, measure_d2_pair


def chemistry_at_temperature(snapshot, driver, grid, restore, previous, *, runtime, chemistry,
                             refresh_module, q_ir, atomization, timeout_seconds, report, checkpoint=None, monitor=None, mode="strict", grid_id=None, guess_callback=None):
    """Warm source and densities are guesses. Both atmospheric instances are trial-local."""
    start = time.monotonic()
    sr = None
    def remaining():
        seconds = timeout_seconds - (time.monotonic() - start)
        if seconds <= 0:
            raise ThermalTimeout('Time budget exhausted inside the chemistry evaluation',
                                 {'solve_count': sr.driver_solve_count if sr is not None else 0})
        return seconds
    def provider(pc, **kwargs):
        # The electron confirmation can perform several strict solves. Each
        # one must reach this check before it starts its own 2400 s alarm.
        remaining()
        state = runtime.native_state(pc, trial=grid, **kwargs)
        remaining()
        return state
    warm = dict(previous['ion_pair'])
    if monitor is not None and not np.array_equal(previous['grid'].fields['z'], grid.fields['z']):
        from ._moving_grid import transfer_ion_guess
        warm, transfer = transfer_ion_guess(warm, previous['grid'], grid, chemistry)
        warm.update(restart=None, restart_note="cold ion start on transferred altitude grid")
        report(dict(event='remapped_held_source', uncovered_cm=float(sum(transfer['uncovered_width_cm'])),
                    largest_overlap_error=float(max(abs(transfer['overlap_error'])))))
    # The exact driver validates the layout and all temperature-dependent keys.
    # Its ion iterate supplies only an initial guess.
    from ._inner_checkpoint import save_inner_checkpoint
    # A timely confirmation is durable even if its postprocessing reaches the deadline.
    # Only rebuilding deposition is allowed here. Every driver call uses provider above.
    def checkpoint_state(pc, **kwargs):
        return runtime.native_state(pc, trial=grid, **kwargs)
    validation = dict(chemistry=chemistry, state_provider=checkpoint_state, state_digest=driver['ng'].state_digest)
    control = forced = None
    keep_forced = False
    if checkpoint is not None:
        index, identity = checkpoint
    try:
        control, forced = initialize_trial_pair(restore, grid, previous['control_usol'], warm['state'],
                                                chemistry=chemistry)
        if previous.get('disk_start') and (
                not np.array_equal(control.wrk.usol, previous['control_usol'])
                or not np.array_equal(forced.wrk.usol, warm['state'])):
            raise FatalEvaluationError('Saved control or forced density changed on restoration')
        if monitor is not None or previous.get('disk_start'):
            chemistry.check_source(forced, warm['held'], {}, 'transferred source', warm['held_gamma'])
        control_tau = provider(control)['transport_time']
        solve_control_accepted(control, control_tau, chemistry=chemistry, wall_budget=remaining())
        tau = provider(forced, electron_density=warm['ne'])['transport_time']
        sr = refresh_module.StrictRefresh(driver=driver, native_state=provider,
                                          names=snapshot['species'].tolist(), nz=forced.var.nz, nproc=12,
                                          trial_context={'label':'thermal feedback', 'T':forced.var.temperature},
                                          data_dir=snapshot['data_dir'])
        retained = monitor.bind(control, forced, sr, provider) if monitor is not None else None
        if guess_callback is not None:
            retained = guess_callback(control, forced, downstream=retained)
        try:
            outcome = refresh_module.solve_at_temperature(
                forced, sr, warm, transport_time=tau, atomization=atomization,
                install_state=False, wall_budget=remaining(), relaxation=0.25, adaptive=False,
                anderson_depth=2, on_retained=retained, mode=mode, grid_id=grid_id)
        except chemistry.RetainedStateChanged as exc:
            raise FatalEvaluationError(str(exc), dict(solve_count=sr.driver_solve_count)) from exc
        except refresh_module.InvalidPhysics as exc:
            report(dict(event='invalid_physics', detail=str(exc), evidence=exc.record))
            raise FatalEvaluationError(str(exc), dict(solve_count=sr.driver_solve_count,
                                                      physics=exc.record)) from exc
        if outcome['status'] in ('WORK_READY','WORK_CONFIRMED','REGRID'):
            if monitor is None or outcome['status'] != 'REGRID' and mode != 'work':
                raise FatalEvaluationError('Unexpected working chemistry result')
            key = 'regrid' if outcome['status'] == 'REGRID' else 'work'
            moved = monitor.owned_state(outcome[key], sr, grid, control, forced)
            remaining()
            keep_forced = True
            return moved
        if outcome['status'] != 'confirmed':
            raise chemistry_refusal(outcome['status'], {'solve_count': sr.driver_solve_count})
        pair = refresh_module.confirmed_pair_from_solve(outcome, sr)
        c = outcome['record']['confirmation'][-1]
        final = sr.entries[c['final_refresh_count']-1]
        from .thermal_records import make_strict_proof
        proof = make_strict_proof(pair, final, c, solve_outcome=outcome)
        solve_count = sr.driver_solve_count
        if checkpoint is not None:
            item = save_inner_checkpoint(index.directory, identity=identity, grid=grid,
                                         control=control, forced=forced, pair=pair, final=final,
                                         confirmation=c, solve_count=solve_count, solve_outcome=outcome, **validation)
            report(dict(event='strict_inner_saved', solve_count=solve_count,
                        **index.publish(identity,item)))
        state = validate_refresh(forced, pair['held'], final, c, chemistry=chemistry,
                                 state_provider=provider, state_digest=driver['ng'].state_digest)
        if not (np.array_equal(final['T'], state['T'])
                and np.array_equal(final['n_H2'],state['neutral_densities']['H2'])
                and np.array_equal(final['dz'], np.diff(state['z_edges']))):
            raise FatalEvaluationError('Cooling inputs and final native grid differ')
        d2 = measure_d2_pair(snapshot, control, forced, pair['held'], runtime=runtime, chemistry=chemistry)
        terms = d2['terms']
        heat = assemble_native_heating(final['heat'], terms['delta_R'], terms['delta_S_UV'],
                                       final['T'], final['ions']['H3+'], final['n_H2'], q_ir)
        diagnostics = validity_diagnostics(final['T'], final['domain'],
                                          [x['passed'] for x in final['b4']],
                                          final['rate_validity']['kida_above_range_rows'], solve_count)
        diagnostics.update(b4=final['b4'], rate_validity=final['rate_validity'],
                           d2_closure=d2['closure_residual'], d2_column=d2['column'],
                           held_hash=c['held_hash'], fresh_hash=c['fresh_hash'],
                           state_digest=final['state_digest'], electron_input=final['ne_in_hash'])
        remaining()
        keep_forced = True
        return dict(forced_pc=forced, strict_proof=proof, control_usol=control.wrk.usol.copy(), ion_pair=pair,
                    grid=grid, diagnostics=diagnostics, heating=heat,
                    pressure_bar=forced.wrk.pressure_hydro.copy()/1e6)
    except (NumericalRefusal, FatalEvaluationError) as exc:
        exc.diagnostics.setdefault('solve_count', sr.driver_solve_count if sr is not None else 0)
        raise
    finally:
        # The compiled callbacks keep the native atmosphere alive in a registry.
        # Control is no longer needed after its rates and warm densities are copied.
        if control is not None:
            chemistry.release_forcing(control)
        if forced is not None and not keep_forced:
            chemistry.release_forcing(forced)
