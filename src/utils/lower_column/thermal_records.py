"""Native volumetric heating on the accepted control and forced grid."""
import re
import numpy as np
from .thermal_fixed_point import FatalEvaluationError


def write_native_rates(f, pressure_bar, heating):
    components = heating.components
    p = np.asarray(pressure_bar)
    if (p.shape != heating.net.shape or not np.all(np.isfinite(p) & (p > 0))
            or not np.all(np.diff(p) < 0)):
        raise ValueError('Invalid native pressure grid for the heating record')
    f.write('# Native thermal source [erg cm^-3 s^-1]. D2 = delta_R - delta_S_UV. '
            'The Miller cooling magnitude is subtracted. LTE is diagnostic.\n')
    f.write('# native_layer pressure_bar ion_driver_heat delta_R delta_S_UV d2_net '
            'h3p_ir_miller h3p_ir_lte miller_300K_edge\n')
    for i, row in enumerate(zip(p, components['ion_driver_heat'], components['delta_R'],
                                -components['delta_S_UV'], heating.d2_net,
                                -components['h3p_ir_miller'], heating.h3p_ir_lte)):
        # Comment rows preserve existing numeric-only readers of the thermal grid.
        f.write(f'# native_layer {i} ' + ' '.join(f'{x:.17e}' for x in row)
                + f' {int(heating.miller_300K_edge[i])}\n')



def write_column_summaries(stream, evaluation):
    """Report planar rates and conserved spherical rates at the matching face."""
    import math
    from .thermal_shell_power import shell_volume
    pc, heat = evaluation.state['forced_pc'], evaluation.state['heating']
    radius = evaluation.state['wind_face_radius_cm']
    faces = pc.dat.planet_radius + np.r_[pc.var.z-pc.var.dz/2, pc.var.z[-1]+pc.var.dz[-1]/2]
    rates = dict(heat.components, h3p_ir_lte=heat.h3p_ir_lte)
    rates['d2_net'] = heat.d2_net
    order = ('ion_driver_heat','delta_R','delta_S_UV','d2_net','h3p_ir_miller','h3p_ir_lte')
    def write_summary(label, convention, values):
        # Convert equation contributions to the storage change and emitted power.
        fields = []
        for key, value in values.items():
            if key in ('delta_S_UV', 'h3p_ir_miller'):
                value = -value
            fields.append(f'{key} {value:.17e}')
        stream.write(f'# {label} {convention} [erg cm^-2 s^-1] ' + ' '.join(fields) + '\n')

    for label, weights, convention in (
            ('planar_column',pc.var.dz,'integral_q_dz'),
            ('spherical_column',shell_volume(faces[:-1],faces[1:])/radius**2,
             'shell_power_divided_by_matching_face_area')):
        values = {key: math.fsum(rates[key]*weights) for key in order}
        values['signed_net'] = math.fsum(heat.net*weights)
        write_summary(label, convention, values)
    for label, diagnostic in (('below_domain','outside_deep'),('above_domain','above_face'),
                              ('bottom_shell','prescribed_bottom')):
        values = {key: value/radius**2 for key, value in evaluation.diagnostics[diagnostic].items()}
        write_summary(label, 'shell_power_divided_by_matching_face_area', values)


def save_thermal_checkpoint(directory, evaluation, count, confirmed):
    """Private diagnostics for an accepted outer iterate; no automatic resume."""
    import os
    from tempfile import NamedTemporaryFile
    proof = require_strict_evaluation(evaluation)
    state = evaluation.state
    pair = state['ion_pair']
    heat = state['heating']
    fields = dict(schema="strict-thermal-evaluation-v1", strict_confirmed=True,
                  strict_state_hash=proof["state_hash"], strict_held_hash=proof["held_hash"],
                  strict_fresh_hash=proof["fresh_hash"], outer_confirmed=confirmed, iteration=count,
                  pressure_bar=evaluation.profile.pressure_bar,
                  temperature=evaluation.profile.temperature_K,
                  equilibrium_pressure_bar=evaluation.thermal_star.pressure_bar,
                  equilibrium_temperature=evaluation.thermal_star.temperature_K,
                  native_pressure_bar=state['pressure_bar'],
                  pressure_faces_bar=evaluation.pressure_faces_bar, shell_power=evaluation.shell_power,
                  control_usol=state['control_usol'], forced_usol=pair['state'],
                  held_source=pair['held'], held_gamma=pair['held_gamma'],
                  electron_density=pair['ne'], h3p_ir_lte=heat.h3p_ir_lte,
                  miller_300K_edge=heat.miller_300K_edge, **heat.components)
    fields.update({'native_'+name: values for name, values in state['grid'].fields.items()})
    fields.update({'column_'+name: value for name, value in evaluation.diagnostics['d2_column'].items()})
    for name in ('domain_first','domain_last','b4_layers','extended_rate_ids','state_digest',
                 'held_hash','fresh_hash','electron_input','thermal_energy_residual',
                 'solve_count','d2_closure'):
        fields['record_'+name] = evaluation.diagnostics[name]
    for name, value in fields.items():
        if np.asarray(value).dtype.hasobject:
            raise ValueError('Checkpoint requires numeric or Unicode data: '+name)
    final = directory/f'trial_{count:03d}.npz'
    with NamedTemporaryFile(dir=directory,suffix='.npz') as temp:
        np.savez(temp, **fields)
        temp.flush()
        os.fsync(temp.fileno())
        os.link(temp.name, final)
    import hashlib
    proof_record = dict(path=str(final.resolve()), sha256=hashlib.sha256(final.read_bytes()).hexdigest())
    evaluation.diagnostics['evaluation_checkpoint'] = proof_record
    return proof_record


def require_publishable_heat(record):
    """Require explicit confirmed chemistry provenance on private heat records."""
    if not isinstance(record, dict) or record.get('schema') == 'work-guess-v1' or record.get('mode') == 'work':
        raise FatalEvaluationError('Working heat cannot be published')
    proof = record.get('strict_proof')
    if (not isinstance(proof, dict) or proof.get('schema') != 'strict-evaluation-v1'
            or proof.get('confirmed') is not True
            or any(not isinstance(proof.get(k), str) or re.fullmatch('[0-9a-f]{64}', proof[k]) is None
                   for k in ('state_hash', 'held_hash', 'fresh_hash'))):
        raise FatalEvaluationError('Positive strict confirmation proof is required')
    return proof


def make_strict_proof(pair, final, confirmation, *, solve_outcome):
    """Bind the selected confirmation to an actually confirmed solve outcome."""
    from ._inner_checkpoint import _same
    if any(not isinstance(x, dict) for x in (pair, final, confirmation)):
        raise FatalEvaluationError('Strict pair, refresh and confirmation records are required')
    if any(isinstance(x, dict) and (x.get('schema') == 'work-guess-v1' or x.get('mode') == 'work')
           for x in (pair, final, confirmation, solve_outcome)):
        raise FatalEvaluationError('Work record cannot certify strict chemistry')
    if (not isinstance(solve_outcome, dict) or solve_outcome.get('status') != 'confirmed'
            or solve_outcome.get('record', {}).get('outcome') != 'confirmed'
            or solve_outcome['record'].get('DIAGNOSTIC', False)):
        raise FatalEvaluationError('Confirmed solve outcome is required')
    selected = solve_outcome.get('record', {}).get('confirmation', [])
    if not selected or not _same(selected[-1], confirmation):
        raise FatalEvaluationError('Selected solve confirmation differs')
    for a, b in ((pair.get('state_hash'), confirmation.get('final_state')),
                 (pair.get('held_hash'), confirmation.get('held_hash')),
                 (final.get('source_hash'), confirmation.get('fresh_hash'))):
        if a != b:
            raise FatalEvaluationError('Strict confirmation identities differ')
    proof = dict(schema='strict-evaluation-v1', confirmed=True, state_hash=pair['state_hash'],
                 held_hash=pair['held_hash'], fresh_hash=final['source_hash'])
    require_publishable_heat({'strict_proof': proof})
    return proof


def require_strict_evaluation(evaluation):
    if (getattr(evaluation, 'is_work', False) or getattr(evaluation, 'kind', None) == 'work'
            or getattr(evaluation, 'mode', None) == 'work'
            or type(evaluation).__name__.startswith('Work')):
        raise FatalEvaluationError('Work evaluation has no strict checkpoint')
    state = evaluation.state
    proof = require_publishable_heat(state)
    pair = state['ion_pair']
    if (proof['state_hash'] != pair.get('state_hash') or proof['held_hash'] != pair.get('held_hash')
            or proof['fresh_hash'] != evaluation.diagnostics.get('fresh_hash')):
        raise FatalEvaluationError('Evaluation and strict proof identities differ')
    return proof
