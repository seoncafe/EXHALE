"""Compare face radiation using the adapter's fixed column response.

Only the adapter computes attenuation and physical response weights. This
module validates the approved internal NPZ interface and computes the
noncanceling residual with those same weights for both spectra.
"""
import argparse
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import re
import sys

import numpy as np

from transmitted_radiation import transmitted_radiation_residual
from wind_face_state import (consumed_profile_identity, wind_face_state,
                             verify_wind_face_state)


RESPONSE_FIELDS = frozenset(('format_version', 'consumed_face_sha256',
    'lower_profile_solution_id', 'stellar_spectrum_sha256', 'wavelength_nm',
    'incident_energy_flux', 'beam_mu', 'beam_weights', 'consumed_energy_flux',
    'response_names', 'response_weights', 'beam_model', 'response_units',
    'response_consumed_value', 'required_channels'))
PHOTODISSOCIATION_RESPONSES = frozenset('photodissociation:'+s for s in
                                     ('H2O', 'CH4', 'NH3', 'H2', 'CO', 'CO2'))
REFUSAL_MARKER = 'RADIATION_STATUS 20 physics_or_identity '
RESULT_MARKER = 'EXHALE_RADIATION_RESPONSE '


def _text(array, name):
    if array.shape != () or array.dtype.kind != 'U':
        raise ValueError(name+' must be a Unicode scalar')
    value = str(array.item())
    if not value or value.strip() != value or any(c.isspace() for c in value):
        raise ValueError(name+' must be a nonempty token')
    return value


def _digest(value, name):
    if not re.fullmatch(r'[0-9a-f]{64}', value):
        raise ValueError(name+' must be a full SHA256')
    return value


def _numbers(array, name):
    if array.dtype.kind not in 'fiu':
        raise ValueError(name+' must contain real numbers, excluding booleans')
    value = np.array(array, dtype=float, copy=True)
    if not np.all(np.isfinite(value)) or np.any(value < 0):
        raise ValueError(name+' must be finite and nonnegative')
    value.setflags(write=False)
    return value


def load_response(path, consumed_face_sha256, solution_id, spectrum_sha256,
                  required_response_names):
    """Read once; returned file digest names exactly the parsed bytes."""
    raw = Path(path).read_bytes()
    with np.load(io.BytesIO(raw), allow_pickle=False) as record:
        if len(record.files) != len(set(record.files)) or set(record.files) != RESPONSE_FIELDS:
            raise ValueError('Radiation response fields do not match format version 1')
        fields = {name: record[name] for name in record.files}
    version = fields['format_version']
    if version.shape != () or version.dtype.kind not in 'iu' or version.item() != 1:
        raise ValueError('Unsupported radiation response version')
    for name, expected in (('consumed_face_sha256', consumed_face_sha256),
                           ('lower_profile_solution_id', solution_id),
                           ('stellar_spectrum_sha256', spectrum_sha256)):
        actual = _text(fields[name], name)
        if name != 'lower_profile_solution_id':
            _digest(actual, name)
        if actual != expected:
            raise ValueError('Radiation response does not bind '+name)
    numeric = {name: _numbers(fields[name], name) for name in (
        'wavelength_nm', 'incident_energy_flux', 'beam_mu', 'beam_weights',
        'consumed_energy_flux', 'response_weights', 'response_consumed_value')}
    wavelength = numeric['wavelength_nm']
    if wavelength.ndim != 1 or not wavelength.size or np.any(wavelength <= 0) \
            or np.any(np.diff(wavelength) <= 0):
        raise ValueError('A nonempty increasing positive wavelength grid is required')
    if numeric['incident_energy_flux'].shape != wavelength.shape:
        raise ValueError('Incident spectrum does not match the wavelength grid')
    mu = numeric['beam_mu']
    if mu.ndim != 1 or not mu.size or np.any(mu <= 0) or np.any(mu > 1):
        raise ValueError('Beam direction cosines must be in (0, 1]')
    beam = numeric['beam_weights']
    if beam.shape != mu.shape or not np.any(beam > 0):
        raise ValueError('Nonzero beam weights matching the directions are required')
    model = fields['beam_model']
    if model.shape != mu.shape or model.dtype.kind != 'U' \
            or set(model.tolist()) != {'climate', 'photochem'}:
        raise ValueError('Each beam must identify its climate or photochem model')
    for label in ('climate', 'photochem'):
        if not np.any(beam[model == label] > 0):
            raise ValueError('A model has no nonzero beam weight: '+label)
    consumed = numeric['consumed_energy_flux']
    if consumed.shape != (mu.size, wavelength.size):
        raise ValueError('Consumed spectrum must have shape (beams, wavelengths)')
    _attenuated_flux(consumed, numeric['incident_energy_flux'])
    names = fields['response_names']
    if names.ndim != 1 or names.dtype.kind != 'U' or not names.size:
        raise ValueError('Named Unicode response rows are required')
    names = [str(value) for value in names]
    if len(names) != len(set(names)) or any(not name or name.strip() != name for name in names):
        raise ValueError('Radiation response names must be unique and nonempty')
    required = tuple(required_response_names)
    declared = fields['required_channels']
    if declared.ndim != 1 or declared.dtype.kind != 'U' or tuple(declared.tolist()) != required:
        raise ValueError('Required channels differ from the adopted adapter')
    if len(required) != len(set(required)) or tuple(names) != required \
            or not {'heat', *PHOTODISSOCIATION_RESPONSES} <= set(required) \
            or not any(name.startswith('photoionization:') for name in required):
        raise ValueError('Radiation response channel set differs from the adopted adapter')
    weights = numeric['response_weights']
    if weights.shape != (len(names), mu.size, wavelength.size):
        raise ValueError('Response weights must have shape (responses, beams, wavelengths)')
    if not np.all(np.any(weights > 0, axis=(1, 2))):
        raise ValueError('An all-zero physical response row is not valid evidence')
    # beam_weights and wavelength widths are already folded into W by
    # the adapter; multiplying them here again would change the physics.
    if np.any(weights[:, beam == 0] != 0):
        raise ValueError('A zero-weight beam contributes to the response')
    for index, name in enumerate(names):
        other_model = 'photochem' if name == 'heat' else 'climate'
        if np.any(weights[index, model == other_model] != 0):
            raise ValueError('Response weights use the wrong model beams: '+name)
    units = fields['response_units']
    if units.shape != (len(names),) or units.dtype.kind != 'U':
        raise ValueError('One Unicode unit is required for every response row')
    for name, unit in zip(names, units.tolist()):
        prefix = 'erg cm^-2 s^-1' if name == 'heat' else 's^-1'
        if not unit.startswith(prefix) or len(unit) > len(prefix) and unit[len(prefix)] not in ': ':
            raise ValueError('Incorrect unit for deposited heat or top-face photochemical rate: '+name)
    own = numeric['response_consumed_value']
    if own.shape != (len(names),):
        raise ValueError('Consumed response values do not match their named rows')
    with np.errstate(over='ignore', invalid='ignore'):
        reconstructed = np.einsum('rbl,bl->r', weights, consumed)
    if not np.all(np.isfinite(reconstructed)) or not np.all(
            np.abs(reconstructed-own) <= 1e-10*np.abs(own)):
        raise ValueError('Fixed weights do not reproduce the consumed response to 1e-10')
    return dict(numeric, response_names=names, response_units=units.tolist(),
                beam_model=model.tolist(), response_sha256=hashlib.sha256(raw).hexdigest())


def _attenuated_flux(flux, incident):
    if not np.all(np.isfinite(flux)) or np.any(flux < 0) \
            or np.any(flux > incident[None, :]*(1.+1e-12)):
        raise ValueError('Direct transmitted flux is invalid or exceeds the incident spectrum')


def compare_response(response_path, consumed, produced, profile_path,
                     spectrum_path, transmitted_energy_flux, required_response_names):
    """Both faces are checked snapshots; all rows use the consumed column."""
    profile_path = Path(profile_path)
    identity = consumed_profile_identity(profile_path.parent, profile_path.name)
    if produced.solution_id != identity:
        raise ValueError('Produced face names another lower column')
    spectrum_path = Path(spectrum_path)
    spectrum_sha = hashlib.sha256(spectrum_path.read_bytes()).hexdigest()
    record = load_response(response_path, consumed.face_sha256, identity,
                           spectrum_sha, required_response_names)
    attenuation = [line.strip() for line in profile_path.read_text().splitlines()
                   if line.startswith('# stellar_flux_attenuation ')]
    prefix = '# stellar_flux_attenuation wind_face '+consumed.face_sha256+' '
    if len(attenuation) != 1 or not attenuation[0].startswith(prefix):
        raise ValueError('The consumed column does not record the input face SHA256')
    verify_wind_face_state(consumed)
    verify_wind_face_state(produced)
    flux = np.asarray(transmitted_energy_flux(
        produced.face_path, record['wavelength_nm'],
        record['incident_energy_flux'], record['beam_mu']))
    if flux.dtype.kind not in 'fiu' or flux.shape != record['consumed_energy_flux'].shape:
        raise ValueError('Adapter returned an invalid produced radiation array')
    flux = np.asarray(flux, dtype=float)
    _attenuated_flux(flux, record['incident_energy_flux'])
    weights = {name: record['response_weights'][index].reshape(-1)
               for index, name in enumerate(record['response_names'])}
    residual = transmitted_radiation_residual(flux.reshape(-1),
                record['consumed_energy_flux'].reshape(-1), weights)
    # These files must not move while the physical attenuation is evaluated.
    verify_wind_face_state(consumed)
    verify_wind_face_state(produced)
    if hashlib.sha256(spectrum_path.read_bytes()).hexdigest() != spectrum_sha \
            or hashlib.sha256(Path(response_path).read_bytes()).hexdigest() != record['response_sha256']:
        raise ValueError('Radiation inputs changed during the comparison')
    return dict(eps_rad=residual['maximum'],
                by_response={name: float(value[0]) for name, value in residual['by_response'].items()},
                active={name: bool(value[0]) for name, value in residual['active'].items()},
                response_sha256=record['response_sha256'],
                consumed_face_sha256=consumed.face_sha256,
                produced_face_sha256=produced.face_sha256,
                consumed_wind_sha256=consumed.pair_sha256,
                produced_wind_sha256=produced.pair_sha256,
                consumed_wind=consumed.source_directory,
                produced_wind=produced.source_directory)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--adapter-directory', required=True)
    parser.add_argument('--iteration-directory', required=True)
    parser.add_argument('--consumed-wind', required=True)
    parser.add_argument('--stellar-flux', required=True)
    parser.add_argument('--profile-name', default='lower_atmosphere_profile.dat')
    args = parser.parse_args()
    adapter = Path(args.adapter_directory).resolve(strict=True)
    physical_source = adapter/'wind_face_response.py'
    sys.path.insert(0, str(adapter))
    if physical_source.resolve(strict=True).parent != adapter:
        raise ValueError('Physical radiation module lies outside the selected adapter')
    spec = importlib.util.spec_from_file_location('wind_face_response', physical_source)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    # Loading the interpreter and adapter above is an execution prerequisite.
    # Missing bound products or a rejected physical comparison have status 20.
    try:
        current = Path(args.iteration_directory).resolve(strict=True)
        previous = Path(args.consumed_wind).resolve(strict=True)
        consumed = wind_face_state(previous, consumed_profile_identity(previous, args.profile_name), args.profile_name)
        produced = wind_face_state(current, consumed_profile_identity(current, args.profile_name), args.profile_name)
        answer = compare_response(current/'wind_face_response.npz', consumed, produced,
                                  current/args.profile_name, args.stellar_flux,
                                  module.transmitted_energy_flux, module.REQUIRED_RESPONSE_NAMES)
    except (FileNotFoundError, ValueError) as exc:
        print(REFUSAL_MARKER + ' '.join(str(exc).splitlines()), flush=True)
        return 20
    except SystemExit as exc:
        if not isinstance(exc.code, str) or not exc.code.startswith('REFUSED:'):
            raise
        print(REFUSAL_MARKER + ' '.join(exc.code.splitlines()), flush=True)
        return 20
    print(RESULT_MARKER+json.dumps(answer, allow_nan=False, sort_keys=True))
    return 0


if __name__ == '__main__':
    sys.exit(main())
