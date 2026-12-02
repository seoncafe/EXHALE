"""Measure placement and the thermal map of a held, steady Photochem column."""
from dataclasses import fields
import numpy as np

from .thermal_fixed_point import FatalEvaluationError, WorkThermalEvaluation, ThermalEvaluation
from .thermal_shell_power import assemble_native_heating
from .thermal_coupling import validity_diagnostics
from .neutral_chemical_equilibrium import measure_d2_pair
from ._work_thermal_map import ThermalMapWindow


class RetainedThermalMap:
    def __init__(self, request, placement, evaluate_heat, snapshot, chemistry, runtime,
                 driver, q_ir, report, residual_ceiling, persist=None):
        self.request = request
        self.placement = placement
        self.evaluate_heat = evaluate_heat
        self.snapshot = snapshot
        self.chemistry = chemistry
        self.runtime = runtime
        self.driver = driver
        self.q_ir = q_ir
        self.report = report
        self.ceiling = residual_ceiling
        self.persist = persist
        self.window = ThermalMapWindow()
        self.work = None

    def bind(self, control, forced, sr, provider):
        def retained(*, phase, mode, pc, held, held_gamma, ne, restart_identity, grid_id, iterate,
                     resets, fresh=None):
            if pc is not forced:
                raise FatalEvaluationError('Retained chemistry atmosphere differs')
            if resets['since_last_call']:
                self.window.samples.clear()
            if phase == 'placement':
                check = self.placement(pc, mode, sr.driver_solve_count)
                return ('REGRID' if check['normalized_placement_error'] > 1 else 'CONTINUE', check)
            if phase != 'thermal':
                raise FatalEvaluationError('Unknown retained chemistry phase')
            if mode == 'strict':
                return 'CONTINUE', None
            if mode != self.request.mode or fresh['held_residual']['status'] != 'pass':
                raise FatalEvaluationError('Working map requires a steady held state')
            count = fresh['refresh_count']
            if type(count) is not int or count != len(sr.entries) or count < 1:
                raise FatalEvaluationError('Retained refresh index differs')
            # The callback receives an owned copy. Bind it to this accepted
            # refresh, and read physical arrays from the indexed solver entry.
            entry = sr.entries[count-1]
            keys = ('source_hash', 'chemistry_state_hash', 'state_digest', 'ne_in_hash')
            if any(fresh['entry'][key] != entry[key] for key in keys):
                raise FatalEvaluationError('Retained refresh entry binding differs')
            if (entry['digests']['exact'] is not True or entry['digests']['strict'] is not True
                    or entry['source_hash'] != self.chemistry.applied_source_hash(fresh['G'])
                    or entry['chemistry_state_hash'] != self.chemistry.state_hash(pc.wrk.usol)
                    or fresh['held_hash'] != self.chemistry.applied_source_hash(held)):
                raise FatalEvaluationError('Retained work refresh identity differs')
            if self.persist is not None:
                self.persist(control, pc, held, held_gamma, ne, iterate, fresh['entry'])
            r = float(fresh['fresh_residual']['max_resolved_over_B'])
            if not np.isfinite(r) or r < 0:
                raise FatalEvaluationError('Invalid refreshed chemistry residual')
            if not hasattr(self, 'initial_r'):
                self.initial_r = r
                self.ceiling = min(self.ceiling, max(1., self.request.eta*r))
            state = provider(pc, electron_density=entry['ne_in'])
            if (self.driver['ng'].state_digest(state) != entry['state_digest']
                    or not np.array_equal(state['T'], entry['T'])
                    or not np.array_equal(state['neutral_densities']['H2'], entry['n_H2'])
                    or not np.array_equal(np.diff(state['z_edges']), entry['dz'])):
                raise FatalEvaluationError('Retained thermal and radiation grids differ')
            d2 = measure_d2_pair(self.snapshot, control, pc, held,
                                 runtime=self.runtime, chemistry=self.chemistry)
            terms = d2['terms']
            heat = assemble_native_heating(entry['heat'], terms['delta_R'], terms['delta_S_UV'],
                                          entry['T'], entry['ions']['H3+'], entry['n_H2'], self.q_ir)
            diag = validity_diagnostics(entry['T'],entry['domain'],[x['passed'] for x in entry['b4']],
                                        entry['rate_validity']['kida_above_range_rows'], sr.driver_solve_count)
            diag.update(held_hash=fresh['held_hash'], fresh_hash=entry['source_hash'],
                        state_digest=entry['state_digest'], d2_closure=d2['closure_residual'],
                        d2_column=d2['column'])
            ev = self.evaluate_heat(pc, heat, diag)
            result = self.window.observe(ev, fresh['held_hash'], r, self.ceiling, self.request.dT_work_K)
            self.report(dict(event='working_thermal_map', iterate=iterate, grid_id=grid_id, **result))
            if result['ready']:
                ev.diagnostics['empirical_work_stop'] = any(
                    metric['status'] == 'empirical_work'
                    for metric in (result['temperature'], *result['shell_power'].values()))
                self.work = (ev, result['temperature']['bias'])
                return 'WORK_READY', result
            if r <= 1 and fresh['defect_max'] <= 0.05:
                # Require placement at strict tolerances before the solver can confirm.
                strict = self.placement(pc, 'strict', sr.driver_solve_count)
                if strict['normalized_placement_error'] <= 1:
                    return 'REQUEST_STRICT', result
            return 'CONTINUE', result
        return retained

    def owned_state(self, out, sr, grid, control, forced):
        # Step 3 transfers ownership after closing its stepper.
        identity = out['restart_identity']
        restart_note = identity['kind']
        if identity.get('reason'):
            restart_note += ': ' + identity['reason']
        if out['restart'] is None:
            restart_note += ' (cold ion start)'
        pair = dict(state=out['state'], held=out['held'], held_gamma=out['held_gamma'],
                    ne=np.asarray(out['ne']).copy(), restart=out['restart'],
                    iterate=out['iterate'], label=out['status'], restart_note=restart_note, restart_identity=identity,
                    state_hash=self.chemistry.state_hash(out['state']),
                    held_hash=self.chemistry.applied_source_hash(out['held']))
        if not np.array_equal(pair['state'], forced.wrk.usol):
            raise FatalEvaluationError('Returned retained state differs from atmosphere')
        return dict(status=out['status'], mode=out['mode'], forced_pc=forced, control_usol=control.wrk.usol.copy(),
                    ion_pair=pair, grid=grid, diagnostics=dict(solve_count=sr.driver_solve_count),
                    pressure_bar=forced.wrk.pressure_hydro.copy()/1e6)

    def working_evaluation(self, state):
        if self.work is None:
            raise FatalEvaluationError('WORK_READY requires an evaluated thermal map')
        ev, bias = self.work
        attributes = {f.name:getattr(ev,f.name) for f in fields(ThermalEvaluation)}
        attributes['state'] = dict(ev.state, **state)
        return WorkThermalEvaluation(**attributes, temperature_bias_K=bias,
                                     eta=self.request.eta,dT_work_K=self.request.dT_work_K)
