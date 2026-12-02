"""Authenticate the thermal inputs, two strict evaluations and exported wind boundary."""
import ctypes
import hashlib
import importlib
from importlib import metadata
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile
import numpy as np

HERE = Path(__file__).resolve().parent
PRODUCTS = {'profile_sha256':None, 'base_sha256':'base.inp',
            'heat_record_sha256':'conducted_heat_column.txt',
            'radiation_record_sha256':'wind_face_radiation.txt',
            'response_sha256':'wind_face_response.npz'}
INPUT_FIELDS = ('iteration wind_attenuated_starlight energy_coupling thermal_model consumed_face_sha256 '
                'consumed_wind_sha256 stellar_spectrum_sha256 trial_flux_H trial_flux_He trial_flux_H2 '
                'F_cond geometry_sha256 boundary_sha256 physical_inputs_sha256 runtime_sha256 wind_executable_sha256').split()
PROOF_FIELDS = ('schema trial_fingerprint solution_id control_state_sha256 final_state_sha256 held_sha256 fresh_sha256 '
                'electron_input_sha256 native_state_sha256 candidate_evaluation_sha256 independent_evaluation_sha256 '
                'outer_E_K shell_power_relative_change thermal_energy_residual d2_closure domain_first domain_last '
                'b4_passed hottest_domain_T_K extended_rate_count').split()


def file_sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def canonical(value):
    if isinstance(value, (np.ndarray, np.generic)):
        return canonical(value.tolist())
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError('Nonfinite thermal input')
        return value.hex()
    if isinstance(value, dict):
        return {k:canonical(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):
        return [canonical(v) for v in value]
    return value


def identity(value):
    return digest(json.dumps(canonical(value),sort_keys=True,separators=(',',':'),allow_nan=False).encode())


def record_bytes(fields, keys):
    if set(fields) != set(keys):
        raise ValueError('Incomplete thermal record: '+repr(set(keys)^set(fields)))
    return ''.join(f'{key} {fields[key]}\n' for key in keys).encode('ascii')


def read_record(path,keys):
    fields = {}
    for line in Path(path).read_text(encoding='ascii').splitlines():
        key,value = line.split()
        if key in fields:
            raise ValueError('Repeated thermal record field '+key)
        fields[key] = value
    if set(fields) != set(keys):
        raise ValueError('Thermal record fields differ: '+str(path))
    return fields


def physics_files(directory):
    root = Path(directory)
    return {str(f.relative_to(root)):file_sha(f) for f in sorted(root.rglob('*'))
            if f.is_file() and '__pycache__' not in f.parts and f.suffix != '.pyc'}


def installed_runtime():
    from .native_abi import verify_abi
    verify_abi()
    clima = importlib.import_module('photochem._clima')
    try:
        getattr(ctypes.CDLL(clima.__file__),'__photoabsorption_band_means_MOD_photoabsorption_means')
    except AttributeError as exc:
        raise ValueError('Clima lacks the adopted photoabsorption band means: '+clima.__file__) from exc
    package = dict(lower_column=physics_files(HERE), python=file_sha(sys.executable))
    for name in ('wind_face_state','wind_face_response','photochem_to_lower_profile','conducted_heat_column_balance',
                 'lower_profile_schema','radiative_convective_column','electron_degradation_spencer_fano',
                 'atomic_photoionization_verner','radiation_response','transmitted_radiation',
                 'element_flux_closure','photochem_parallel','closure_column'):
        package[name] = file_sha(HERE.parent/(name+'.py'))
    for name in ('h2_shielding_lbl','electron_degradation_data'):
        package[name] = physics_files(HERE.parent/name)
    for name in ('photochem','photochem._photochem','photochem._clima','photochem._equilibrate',
                 'photochem.extensions.gasgiants','photochem.utils'):
        package[name] = file_sha(importlib.import_module(name).__file__)
    from .ion_reaction_data import load_driver
    package['verified_ion_chemistry'] = load_driver()['manifest_sha256']
    package['exhale_io'] = file_sha(HERE.parents[2]/'examples/exhale_io.py')
    package['seed_mapping'] = file_sha(HERE.parent/'map_state_to_grid.py')
    package['profile_match'] = file_sha(HERE.parent/'profile_match_level.py')
    for name in ('numpy','scipy','h5py','mpmath','sympy','numba','llvmlite','PyYAML','threadpoolctl'):
        package[name] = identity([metadata.version(name),metadata.distribution(name).read_text('RECORD')])
    from threadpoolctl import threadpool_info
    for module in ('photochem.utils','photochem.extensions'):
        root = Path(next(iter(importlib.import_module(module).__path__))).resolve()
        package[module+'_sources'] = {str(p.relative_to(root)):file_sha(p) for p in root.rglob('*.py')}
    package['numeric_libraries'] = sorted({file_sha(row['filepath']) for row in threadpool_info()})
    # Resolve directly linked system libraries, including BLAS, HDF5 and Fortran runtimes.
    paths = {line.split()[-1] for line in Path('/proc/self/maps').read_text().splitlines()
             if len(line.split()) >= 6 and line.split()[-1].startswith('/')}
    package['native_libraries'] = sorted({file_sha(path) for path in paths
        if '.so' in Path(path).name and Path(path).is_file()})
    return identity(package)


def trial_inputs(args, wind_sha, wind_bin):
    """Compute the trial identity in the adapter interpreter before any scientific solve."""
    import photochem_clima_data
    import photochem_to_lower_profile as ad
    if not re.fullmatch('[0-9a-f]{64}',wind_sha):
        raise ValueError('Full evaluated-wind digest required')
    if not args.climate or args.tp_file or args.no_base_inp or args.workdir:
        raise ValueError('Coupled wind requires its climate, base.inp and a private working directory')
    if Path(args.profile_name).name != args.profile_name or args.profile_name in ('','.','..'):
        raise ValueError('Invalid staged lower-profile name')
    face = ad.read_wind_face_optical_depth(args.wind_face_optical_depth)
    geometry = ad.face_geometry(args.face_geometry,face['dilution'],
        48. if args.zenith is None else args.zenith,ad.CLIMATE_ZENITH_ANGLES)
    files = {}
    with tempfile.TemporaryDirectory() as tmp:
        mech,thermo,data = ad.mechanism_files(args,tmp)
        files.update(mechanism=file_sha(mech),thermochemistry=file_sha(thermo))
    data = Path(data or photochem_clima_data.DATA_DIR)
    files['photochemical_data'] = identity(physics_files(data))
    if data.resolve() != Path(photochem_clima_data.DATA_DIR).resolve():
        files['climate_data'] = identity(physics_files(photochem_clima_data.DATA_DIR))
    excluded = {'run_dir','workdir','profile_name','wind_face_optical_depth','mechanism','thermo',
                'data_dir','stellar_flux','tp_file'}
    physical = {k:v for k,v in vars(args).items() if k not in excluded and not k.startswith('_')}
    def number(name):
        value = getattr(args,name)
        return 'absent' if value is None else canonical(float(value))
    boundary = {k:physical[k] for k in ('mp','r_ref','p_ref','p_match','climate_p_deep','abundances',
                           'conducted_heat_flux','trial_flux_H','trial_flux_He','trial_flux_H2')}
    fields = dict(iteration=args.iteration, wind_attenuated_starlight='true',energy_coupling='true',
        thermal_model='ion_driver+D2-Miller',consumed_face_sha256=face['sha'],consumed_wind_sha256=wind_sha,
        stellar_spectrum_sha256=file_sha(args.stellar_flux),trial_flux_H=number('trial_flux_H'),
        trial_flux_He=number('trial_flux_He'),trial_flux_H2=number('trial_flux_H2'),
        F_cond=number('conducted_heat_flux'),geometry_sha256=identity(geometry),boundary_sha256=identity(boundary),
        physical_inputs_sha256=identity([files,physical]),runtime_sha256=installed_runtime(),
        wind_executable_sha256=file_sha(wind_bin))
    return record_bytes(fields,INPUT_FIELDS)


def bind_trial(root, inputs):
    fingerprint = digest(inputs)
    path = Path(root)/fingerprint
    path.mkdir(parents=True,exist_ok=True)
    record = path/'trial_inputs.txt'
    with tempfile.NamedTemporaryFile(dir=path) as temp:
        temp.write(inputs)
        temp.flush()
        os.fsync(temp.fileno())
        try:
            os.link(temp.name,record)
        except FileExistsError:
            pass
    if record.read_bytes()!=inputs:
        raise ValueError('Durable thermal inputs differ under the same fingerprint')
    return path


def check_inner_pair(trial, evaluation, independent):
    """Bind the thermal archive to the confirmed chemistry in this physical trial."""
    from ._inner_checkpoint import load_inner_checkpoint
    from ._strict_pair_index import encoded
    from .neutral_chemical_heat import applied_source_hash
    root = Path(trial)/'inner_pairs'
    verified = set()
    state = applied_source_hash(evaluation['forced_usol'])
    held = applied_source_hash(evaluation['held_source'])
    fresh = str(evaluation['strict_fresh_hash'])
    if (state != str(evaluation['strict_state_hash']) or held != str(evaluation['strict_held_hash'])
            or held != str(evaluation['record_held_hash']) or fresh != str(evaluation['record_fresh_hash'])):
        raise ValueError('Archived strict state or source differs from its proof')
    expected = dict(schema='strict-evaluation-v1', confirmed=True, state_hash=state,
                    held_hash=held, fresh_hash=fresh)
    for index in sorted(root.glob('index_*.json'),reverse=True):
        raw = index.read_bytes()
        if index.is_symlink() or index.stem != 'index_'+digest(raw):
            raise ValueError('Unbound strict chemistry index')
        table = json.loads(raw)
        config = table['configuration']
        if (table['format'] != 1 or not isinstance(config, dict) or
                config.get('trial_fingerprint') != trial.name or
                not re.fullmatch('[0-9a-f]{64}', str(config.get('imposed_boundary_sha256','')))):
            raise ValueError('Strict chemistry index refers to another trial')
        for key, item in table['entries'].items():
            binding = item['source_identity']
            if (key in verified or binding['configuration'] != config or
                    binding.get('mode') != 'strict' or binding['independent'] is not independent or binding['evaluation'] != int(evaluation['iteration'])):
                continue
            verified.add(key)
            path = Path(item['path'])
            if (key != digest(encoded(binding)) or path.is_symlink() or path.resolve().parent != root.resolve()
                    or path.name != 'inner_'+item['sha256']+'.npz'):
                raise ValueError('Invalid strict chemistry archive binding')
            pair = load_inner_checkpoint(path, expected_sha256=item['sha256'], expected_identity=binding)
            if (pair['strict_proof']==expected and np.array_equal(pair['control_usol'],evaluation['control_usol'])
                    and np.array_equal(pair['forced_usol'], evaluation['forced_usol'])
                    and np.array_equal(pair['pair']['held'], evaluation['held_source'])
                    and np.array_equal(pair['pair']['ne'], evaluation['electron_density'])):
                final = pair['final']
                if (final['state_digest'] != str(evaluation['record_state_digest'])
                        or final['ne_in_hash'] != str(evaluation['record_electron_input'])):
                    raise ValueError('Thermal evaluation uses another native state or electron input')
                return config
    raise ValueError('No confirmed inner pair matches the thermal evaluation and trial')


def check_evaluations(trial,fields):
    from .neutral_chemical_heat import applied_source_hash
    powers = {}
    configurations = []
    required = {fields['candidate_evaluation_sha256']:False,fields['independent_evaluation_sha256']:True}
    if len(required)!=2:
        raise ValueError('Candidate and independent evaluations must be distinct')
    for path in (Path(trial)/'thermal_trials').glob('trial_*.npz'):
        key = file_sha(path)
        if key not in required:
            continue
        independent = required.pop(key)
        with np.load(path,allow_pickle=False) as a:
            if (str(a['schema']) != 'strict-thermal-evaluation-v1' or a['strict_confirmed'].item() is not True or
                    a['outer_confirmed'].item() is not independent or not np.all(a['record_b4_layers'])):
                raise ValueError('Unconfirmed thermal evaluation: '+str(path))
            configurations.append(check_inner_pair(Path(trial), a, independent))
            from types import SimpleNamespace
            from .thermal_fixed_point import ThermalProfile, temperature_residual
            measured = SimpleNamespace(profile=ThermalProfile(a['pressure_bar'], a['temperature']),
                thermal_star=ThermalProfile(a['equilibrium_pressure_bar'], a['equilibrium_temperature']),
                diagnostics={})
            error = temperature_residual(measured)[0]
            if error > 1 or (independent and error > float(fields['outer_E_K']) + 1e-10):
                raise ValueError('Thermal temperature residual does not reproduce')
            for name in ('forced_usol', 'control_usol', 'held_source', 'electron_density', 'shell_power'):
                if not np.all(np.isfinite(a[name])):
                    raise ValueError('Nonfinite archived thermal field '+name)
            first, last = int(a['record_domain_first']), int(a['record_domain_last'])
            layers = a['record_b4_layers']
            if first < 0 or last < first or layers.shape != (last-first+1,) or layers.dtype.kind != 'b':
                raise ValueError('Invalid B4 layer coverage')
            powers[independent] = SimpleNamespace(pressure_faces_bar=a['pressure_faces_bar'],
                shell_power=a['shell_power'],components={})
            if independent:
                for label, value in [('domain_first', first), ('domain_last', last),
                        ('extended_rate_count', len(a['record_extended_rate_ids'])),
                        ('thermal_energy_residual', a['record_thermal_energy_residual']),
                        ('d2_closure', a['record_d2_closure'])]:
                    if float(fields[label]) != float(value):
                        raise ValueError('Independent diagnostic differs: '+label)
                checks = dict(control_state_sha256=applied_source_hash(a['control_usol']),
                    final_state_sha256=applied_source_hash(a['forced_usol']),held_sha256=applied_source_hash(a['held_source']),
                    fresh_sha256=str(a['strict_fresh_hash']),electron_input_sha256=str(a['record_electron_input']),
                    native_state_sha256=str(a['record_state_digest']))
                for name,value in checks.items():
                    if value != fields[name]:
                        raise ValueError('Independent thermal evaluation differs: '+name)
        if not required:
            from .thermal_fixed_point import heating_difference
            if configurations[0] != configurations[1]:
                raise ValueError('Independent evaluations used different imposed boundary conditions')
            change, _ = heating_difference(powers[False], powers[True])
            if not math.isclose(change,float(fields['shell_power_relative_change']),rel_tol=1e-12,abs_tol=1e-15):
                raise ValueError('Thermal shell-power difference does not reproduce')
            return
    raise ValueError('Missing authenticated thermal evaluation in '+str(trial))


def verify_completion(directory,trial,profile,expected=None):
    directory,trial=Path(directory),Path(trial)
    path=directory/'thermal_completion.txt'
    checksum=file_sha(path)
    if expected is not None and checksum!=expected:
        raise ValueError('Thermal completion differs from closure history')
    fields=read_record(path,PROOF_FIELDS+list(PRODUCTS))
    if (fields['schema']!='thermal-completion-v1' or file_sha(trial/'trial_inputs.txt') != trial.name
            or fields['trial_fingerprint']!=trial.name or fields['b4_passed']!='true'):
        raise ValueError('Wrong thermal trial or B4 result')
    for key,value in fields.items():
        if (key.endswith('_sha256') or key in ('solution_id','trial_fingerprint')) and not re.fullmatch('[0-9a-f]{64}',value):
            raise ValueError('Invalid thermal digest: '+key)
    if not (0<=float(fields['outer_E_K'])<=1 and 0<=float(fields['shell_power_relative_change'])<=.05 and
            abs(float(fields['thermal_energy_residual']))<=1e-6 and math.isfinite(float(fields['d2_closure']))):
        raise ValueError('Unconfirmed temperature, shell power, or energy budget')
    for key,name in PRODUCTS.items():
        if file_sha(directory/(name or profile))!=fields[key]:
            raise ValueError('Thermal product differs: '+key)
    from radiation_response import load_response
    from wind_face_response import REQUIRED_RESPONSE_NAMES
    from wind_face_state import consumed_profile_identity
    inputs = read_record(trial/'trial_inputs.txt', INPUT_FIELDS)
    for name in (profile, 'base.inp'):
        if consumed_profile_identity(directory, name) != fields['solution_id']:
            raise ValueError('Exported solution identity differs in '+name)
    load_response(directory/PRODUCTS['response_sha256'], inputs['consumed_face_sha256'],
                  fields['solution_id'], inputs['stellar_spectrum_sha256'], REQUIRED_RESPONSE_NAMES)
    check_evaluations(trial,fields)
    return checksum


def publish_completion(directory,trial,profile,solution_id,record):
    from .thermal_records import require_publishable_heat
    from .neutral_chemical_heat import applied_source_hash
    proof=require_publishable_heat(record)
    ev=record['final_evaluation']
    diag=record['completion_diagnostics']
    check=record['outer_confirmation']
    if check['independent'] is not True or check['state_hash']!=proof['state_hash'] or record['trial_fingerprint']!=trial.name:
        raise ValueError('Invalid independent strict thermal proof')
    fields=dict(schema='thermal-completion-v1',trial_fingerprint=trial.name,solution_id=solution_id,
        control_state_sha256=applied_source_hash(ev.state['control_usol']),final_state_sha256=proof['state_hash'],
        held_sha256=proof['held_hash'],fresh_sha256=proof['fresh_hash'],electron_input_sha256=diag['electron_input'],
        native_state_sha256=diag['state_digest'],outer_E_K=check['residual_K'],
        shell_power_relative_change=check['shell_power_difference'],thermal_energy_residual=diag['thermal_energy_residual'],
        d2_closure=diag['d2_closure'],domain_first=diag['domain_first'],domain_last=diag['domain_last'],
        b4_passed='true' if diag['b4_valid'] else 'false',hottest_domain_T_K=diag['ion_domain_max_temperature_K'],
        extended_rate_count=diag['extended_rate_rows'])
    for key in ('candidate_evaluation_sha256','independent_evaluation_sha256'):
        fields[key]=record[key]
    directory=Path(directory)
    fields.update({key:file_sha(directory/(name or profile)) for key,name in PRODUCTS.items()})
    check_evaluations(trial,fields)
    with tempfile.NamedTemporaryFile(dir=directory,delete=False) as temp:
        temp.write(record_bytes(fields,PROOF_FIELDS+list(PRODUCTS)))
        temp.flush()
        os.fsync(temp.fileno())
    os.replace(temp.name,directory/'thermal_completion.txt')
    return verify_completion(directory,trial,profile)
