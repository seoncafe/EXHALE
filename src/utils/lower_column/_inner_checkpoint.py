"""Digest-bound strict chemistry pairs, saved before D2 and thermal evaluation.

Only numeric arrays and JSON containers are stored. Ion solver restart objects
are deliberately omitted; later chemistry iterations use a cold ion guess.
"""
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import tempfile
import zipfile

import numpy as np
from .thermal_coupling import validate_refresh
from .thermal_fixed_point import FatalEvaluationError
from .neutral_chemical_equilibrium import initialize_trial_pair, check_matched_pair
from .pressure_grid import TrialGrid

_SCHEMA = 'strict-inner-pair-v1'
_MAX_BYTES = 256 * 1024**2


def _fail(message):
    raise FatalEvaluationError('Inner checkpoint: ' + message)


def _encode(value, arrays):
    if isinstance(value, np.ndarray):
        if value.dtype.kind not in 'biuf' or not np.all(np.isfinite(value)):
            _fail('expected finite real numeric arrays')
        name = 'a' + str(len(arrays))
        arrays[name] = value.copy()
        return ['array', name]
    if isinstance(value, np.generic):
        value = value.item()
    if value is None or type(value) in (bool, int, str):
        return ['scalar', value]
    if type(value) is float:
        if math.isnan(value):
            _fail('NaN scalar')
        if math.isinf(value):
            # A vacuous ion-Jacobian B4 check reports infinite damping.
            return ['infinity', '+' if value > 0 else '-']
        return ['scalar', value]
    if isinstance(value, dict):
        if any(not isinstance(k, (str, np.str_)) for k in value):
            _fail('mapping keys must be strings')
        return ['dict', [[str(k), _encode(v, arrays)] for k, v in value.items()]]
    if isinstance(value, (tuple, list)):
        return ['tuple' if isinstance(value, tuple) else 'list', [_encode(v, arrays) for v in value]]
    _fail('unsupported value type ' + type(value).__name__)


def _decode(node, archive, used):
    if not isinstance(node, list) or len(node) != 2:
        _fail('invalid container encoding')
    kind, value = node
    if kind == 'scalar':
        if value is None or type(value) in (bool, int, str) or (type(value) is float and math.isfinite(value)):
            return value
    elif kind == 'infinity' and value in ('+', '-'):
        return math.inf if value == '+' else -math.inf
    elif kind == 'array' and isinstance(value, str) and re.fullmatch(r'a[0-9]+', value):
        if value in used or value not in archive:
            _fail('duplicate or absent numeric array')
        used.add(value)
        result = archive[value]
        if result.dtype.kind not in 'biuf' or not np.all(np.isfinite(result)):
            _fail('invalid numeric array')
        return result.copy()
    elif kind in ('list', 'tuple') and isinstance(value, list):
        result = [_decode(v, archive, used) for v in value]
        return tuple(result) if kind == 'tuple' else result
    elif kind == 'dict' and isinstance(value, list):
        result = {}
        for row in value:
            if not isinstance(row, list) or len(row) != 2 or type(row[0]) is not str or row[0] in result:
                _fail('invalid mapping encoding')
            result[row[0]] = _decode(row[1], archive, used)
        return result
    _fail('invalid container value')


def _same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_same(a[k], b[k]) for k in a)
    if isinstance(a, (tuple, list)) and isinstance(b, type(a)):
        return len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return (isinstance(a, np.ndarray) and isinstance(b, np.ndarray) and
                a.dtype == b.dtype and np.array_equal(a, b))
    a = a.item() if isinstance(a, np.generic) else a
    b = b.item() if isinstance(b, np.generic) else b
    return type(a) is type(b) and a == b


def _validate(control, forced, pair, final, confirmation, *, chemistry, state_provider, state_digest):
    check_matched_pair(control, forced, chemistry=chemistry)
    if not np.array_equal(pair['state'], forced.wrk.usol):
        _fail('forced density readback differs')
    if np.any(chemistry.native_custom_tendency(control, control.wrk.usol.copy())):
        _fail('control source is not zero')
    for key in ('ne_in', 'ne_out'):
        ne = np.asarray(final[key])
        if ne.shape != (forced.var.nz,) or not np.all(np.isfinite(ne)) or np.any(ne < 0):
            _fail('invalid final electron density')
    if not np.array_equal(pair['ne'], final['ne_out']):
        _fail('accepted electron density differs from final refresh')
    if (pair['held_hash'] != chemistry.applied_source_hash(pair['held']) or
            pair['state_hash'] != chemistry.state_hash(pair['state'])):
        _fail('pair hash differs')
    gamma = np.asarray(pair['held_gamma'])
    if gamma.shape != (2,) + pair['held'].shape or not np.all(np.isfinite(gamma)):
        _fail('invalid held event-gross/uncertainty pair')
    # The mixed pair contains event gross rates and cancellation uncertainties.
    chemistry.check_pair(gamma, forced.var.nz, forced.dat.nq, 'checkpoint held source')
    for key, value in (('held', pair['held']), ('held_gamma', gamma),
                       ('final_state_array', pair['state'])):
        if key in confirmation and not np.array_equal(confirmation[key], value):
            _fail('confirmation differs from pair: ' + key)
    state = validate_refresh(forced, pair['held'], final, confirmation, chemistry=chemistry,
                             state_provider=state_provider, state_digest=state_digest)
    if not (np.array_equal(final['T'], state['T']) and
            np.array_equal(final['n_H2'], state['neutral_densities']['H2']) and
            np.array_equal(final['dz'], np.diff(state['z_edges']))):
        _fail('cooling inputs differ from final native grid')


def save_inner_checkpoint(directory, *, identity, grid, control, forced, pair, final,
                          confirmation, solve_count, chemistry, state_provider, state_digest, solve_outcome=None):
    """Validate and exclusively publish one durable, atomic chemistry artifact."""
    from .thermal_records import make_strict_proof
    proof = make_strict_proof(pair, final, confirmation, solve_outcome=solve_outcome)
    if not isinstance(identity, dict) or not identity:
        _fail('nonempty strict identity metadata is required')
    if type(solve_count) is not int or solve_count < 0:
        _fail('invalid solve count')
    _validate(control, forced, pair, final, confirmation, chemistry=chemistry,
              state_provider=state_provider, state_digest=state_digest)
    grid.radiation_reference(forced, {})
    payload = dict(schema=_SCHEMA, identity=identity, strict_proof=proof,
                   solve_outcome=dict(status=solve_outcome['status'], record=dict(
                       outcome=solve_outcome['record']['outcome'], confirmation=[confirmation])),
                   grid=dict(grid.fields),
                   species=list(forced.dat.species_names),
                   conditions=chemistry.column_invariant(forced),
                   control_usol=control.wrk.usol.copy(), forced_usol=forced.wrk.usol.copy(),
                   pair={k: v for k, v in pair.items() if k not in ('restart', 'restart_note')},
                   final={k: v for k, v in final.items() if k != 'restart'},
                   confirmation=confirmation, solve_count=solve_count)
    arrays = {}
    metadata = json.dumps(_encode(payload, arrays), ensure_ascii=True, allow_nan=False,
                          separators=(',', ':')).encode('ascii')
    arrays['metadata'] = np.frombuffer(metadata, dtype=np.uint8)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix='.inner-', suffix='.npz', dir=directory)
    try:
        with os.fdopen(fd, 'wb') as stream:
            np.savez_compressed(stream, **arrays)
            stream.flush()
            os.fsync(stream.fileno())
        digest = hashlib.sha256(Path(temporary).read_bytes()).hexdigest()
        destination = directory / ('inner_' + digest + '.npz')
        # Hard linking publishes the complete file without overwriting any artifact.
        try:
            os.link(temporary, destination)
        except FileExistsError:
            if destination.is_symlink() or destination.read_bytes() != Path(temporary).read_bytes():
                _fail('existing artifact conflicts with its content digest')
        dirfd = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
        try:
            os.fsync(dirfd)
        finally:
            os.close(dirfd)
    finally:
        os.unlink(temporary)
    return dict(path=str(destination.resolve()), sha256=digest)


def _load_checkpoint(path, *, expected_sha256, expected_identity, schema):
    """Read only the explicitly selected artifact and verify bytes before decoding."""
    if not isinstance(expected_sha256, str) or not re.fullmatch('[0-9a-f]{64}', expected_sha256):
        _fail('explicit SHA256 is required')
    if not isinstance(expected_identity, dict) or not expected_identity:
        _fail('expected strict identity is required')
    try:
        with open(path, 'rb') as stream:
            data = stream.read(_MAX_BYTES + 1)
        if len(data) > _MAX_BYTES or hashlib.sha256(data).hexdigest() != expected_sha256:
            _fail('artifact digest or size differs')
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            members = z.infolist()
            if (len(members) > 10000 or len({x.filename for x in members}) != len(members)
                    or sum(x.file_size for x in members) > _MAX_BYTES):
                _fail('unsafe archive size or duplicate member')
            # Check claimed NPY shapes before NumPy can allocate from a forged header.
            for member in members:
                if re.fullmatch(r'(metadata|a[0-9]+)\.npy', member.filename) is None:
                    _fail('unexpected archive member')
                with z.open(member) as stream:
                    version = np.lib.format.read_magic(stream)
                    if version == (1, 0):
                        shape, _, dtype = np.lib.format.read_array_header_1_0(stream)
                    elif version == (2, 0):
                        shape, _, dtype = np.lib.format.read_array_header_2_0(stream)
                    else:
                        _fail('unsupported numeric array format')
                    size = math.prod(shape) * dtype.itemsize
                    if (dtype.kind not in 'biuf' or size > _MAX_BYTES or
                            size + stream.tell() != member.file_size):
                        _fail('unsafe numeric array header')
        with np.load(io.BytesIO(data), allow_pickle=False) as archive:
            metadata = archive['metadata']
            if metadata.dtype != np.uint8 or metadata.ndim != 1:
                _fail('invalid metadata array')
            used = set()
            payload = _decode(json.loads(metadata.tobytes().decode('ascii')), archive, used)
            if used | {'metadata'} != set(archive.files):
                _fail('unreferenced archive members')
        if payload['schema'] != schema or not _same(payload['identity'], expected_identity):
            _fail('schema or strict identity differs')
        return payload
    except FatalEvaluationError:
        raise
    except (OSError, ValueError, KeyError, TypeError, zipfile.BadZipFile, RecursionError) as exc:
        raise FatalEvaluationError('Inner checkpoint: unreadable artifact') from exc


def load_inner_checkpoint(path, *, expected_sha256, expected_identity):
    payload = _load_checkpoint(path, expected_sha256=expected_sha256,
                               expected_identity=expected_identity, schema=_SCHEMA)
    _strict_payload(payload)
    return payload


def _strict_payload(payload):
    from .thermal_records import make_strict_proof
    if payload.get('schema') != _SCHEMA:
        _fail('invalid strict schema')
    proof = make_strict_proof(payload['pair'], payload['final'], payload['confirmation'],
                              solve_outcome=payload.get('solve_outcome'))
    if not _same(proof, payload.get('strict_proof')):
        _fail('strict proof differs')


def restore_inner_checkpoint(payload, restore, *, chemistry, state_provider, state_digest):
    """Restore matching native atmospheres, with exact density and source readback.

    The supplied factory places the target geometry. Saved densities already
    belong to that grid, so a moving factory must not remap them a second time.
    """
    _strict_payload(payload)
    grid = TrialGrid(**payload['grid'])
    def target_restore():
        return restore(warm_state=None) if getattr(restore, 'restores_warm_state', False) else restore()
    control, forced = initialize_trial_pair(target_restore, grid, payload['control_usol'],
                                            payload['forced_usol'], chemistry=chemistry)
    try:
        for pc, key in ((control, 'control_usol'), (forced, 'forced_usol')):
            if not np.array_equal(pc.wrk.usol, payload[key]):
                _fail('restored density readback differs')
            if list(pc.dat.species_names) != payload['species']:
                _fail('species order differs')
            if not _same(chemistry.column_invariant(pc), payload['conditions']):
                _fail('physical conditions differ')
        pair = dict(payload['pair'], restart=None,
                    restart_note='cold ion guess after strict inner chemistry checkpoint restoration')
        final, confirmation = payload['final'], payload['confirmation']
        chemistry.shared_forcing(control).install(np.zeros_like(pair['held']))
        chemistry.shared_forcing(forced).install(pair['held'])
        _validate(control, forced, pair, final, confirmation, chemistry=chemistry,
                  state_provider=state_provider, state_digest=state_digest)
        return control, forced, pair, final, confirmation, payload['solve_count']
    except Exception:
        chemistry.release_forcing(control)
        chemistry.release_forcing(forced)
        raise
