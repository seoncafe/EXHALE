"""Atomic, digest-bound numerical guesses; never strict acceptance records."""
import hashlib
import json
import os
from pathlib import Path
import tempfile
import numpy as np
from ._inner_checkpoint import _encode, _load_checkpoint, _same
from ._strict_pair_index import array_identity, digest, encoded
from .thermal_fixed_point import FatalEvaluationError

SCHEMA = 'work-guess-v1'


def _validate(payload):
    def fail():
        raise FatalEvaluationError('Invalid or incomplete work guess')
    if payload.get('schema') != SCHEMA or payload.get('publishable') is not False:
        fail()
    for key in ('identity', 'parent_strict_anchor', 'conditions'):
        if not isinstance(payload.get(key), dict) or not payload[key]:
            fail()
    def finite(value):
        if isinstance(value, dict):
            return all(finite(v) for v in value.values())
        if isinstance(value, (list, tuple)):
            return all(finite(v) for v in value)
        if isinstance(value, (np.ndarray, np.number, float, int)):
            return bool(np.all(np.isfinite(value)))
        return value is None or isinstance(value, (str, bool, np.bool_))
    if not finite(payload):
        fail()
    grid = payload['grid']
    nz = np.asarray(grid['z']).size
    names = payload['species']
    if not names or len(set(names)) != len(names):
        fail()
    shape = (len(names), nz)
    for key in ('control_usol', 'forced_usol', 'held'):
        arr = np.asarray(payload[key])
        if arr.shape != (shape[::-1] if key == 'held' else shape) or not np.all(np.isfinite(arr)):
            fail()
        
    gamma = np.asarray(payload['held_gamma'])
    if gamma.shape != (2,) + shape[::-1] or not np.all(np.isfinite(gamma)) or np.any(gamma < 0):
        fail()
    ne = np.asarray(payload['ne'])
    if ne.shape != (nz,) or not np.all(np.isfinite(ne)) or np.any(ne < 0):
        fail()
    for key in ('z', 'dz', 'temperature', 'edd'):
        # Grid field spelling is taken from TrialGrid, not serialized solver state.
        if key in grid and (np.asarray(grid[key]).shape != (nz,) or not np.all(np.isfinite(grid[key]))):
            fail()
    from .pressure_grid import TrialGrid
    TrialGrid(**grid)
    from .thermal_fixed_point import ThermalProfile
    ThermalProfile(*payload['target_profile'])
    if payload.get('restart') is not None:
        fail()
    identities = {k: array_identity(payload[k]) for k in
                  ('control_usol', 'forced_usol', 'held', 'held_gamma', 'ne')}
    if not _same(payload.get('identities'), identities):
        fail()


def save_work_guess(directory, *, identity, parent_strict_anchor, grid, target_profile,
                    species, conditions, control_usol, forced_usol, held, held_gamma, ne,
                    diagnostics=None):
    """Store numeric guesses only; omit unauthenticated solver restart objects."""
    payload = dict(schema=SCHEMA, publishable=False, identity=identity,
                   parent_strict_anchor=parent_strict_anchor, grid=dict(grid.fields),
                   target_profile=(target_profile.pressure_bar, target_profile.temperature_K),
                   species=list(species), conditions=conditions, control_usol=control_usol,
                   forced_usol=forced_usol, held=held, held_gamma=held_gamma, ne=ne,
                   diagnostics=diagnostics or {}, restart=None)
    payload['identities'] = {k: array_identity(payload[k]) for k in
                  ('control_usol', 'forced_usol', 'held', 'held_gamma', 'ne')}
    _validate(payload)
    arrays = {}
    arrays['metadata'] = np.frombuffer(json.dumps(_encode(payload, arrays), allow_nan=False,
                       separators=(',', ':')).encode('ascii'), dtype=np.uint8)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix='.work-', suffix='.npz', dir=directory)
    try:
        with os.fdopen(fd, 'wb') as stream:
            np.savez_compressed(stream, **arrays)
            stream.flush()
            os.fsync(stream.fileno())
        checksum = hashlib.sha256(Path(temporary).read_bytes()).hexdigest()
        destination = directory / ('work_' + checksum + '.npz')
        try:
            os.link(temporary, destination)
        except FileExistsError:
            if destination.is_symlink() or destination.read_bytes() != Path(temporary).read_bytes():
                raise FatalEvaluationError('Conflicting work guess digest')
        dfd = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
        try:
            os.fsync(dfd)
        finally:
            os.close(dfd)
    finally:
        os.unlink(temporary)
    return dict(path=str(destination.resolve()), sha256=checksum, schema=SCHEMA)


def load_work_guess(path, *, expected_sha256, expected_identity):
    payload = _load_checkpoint(path, expected_sha256=expected_sha256,
                               expected_identity=expected_identity, schema=SCHEMA)
    try:
        _validate(payload)
    except (KeyError, TypeError, ValueError) as exc:
        raise FatalEvaluationError('Invalid work guess payload') from exc
    # Diagnostics are historical only; consumers must rebuild the control and
    # exact map, recheck source closure/positivity/boundaries and clear all windows.
    payload['fresh_measurements_required'] = True
    return payload
