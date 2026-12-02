"""Content identities for confirmed chemistry at a prescribed thermal profile."""
import hashlib
import json
import os
from pathlib import Path
import re

import numpy as np

from .thermal_fixed_point import FatalEvaluationError


def encoded(value):
    return json.dumps(value, sort_keys=True, allow_nan=False, separators=(',', ':')).encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def array_identity(value):
    array = np.asarray(value)
    if array.dtype.kind not in 'fiub' or not np.all(np.isfinite(array)):
        raise FatalEvaluationError('Invalid checkpoint identity array')
    return digest(encoded([array.dtype.str, list(array.shape)]) + array.tobytes(order='C'))


def placement_identity(configuration, profile, warm, grid, top, independent):
    arrays = [profile.pressure_bar, profile.temperature_K, warm['control_usol']]
    arrays.extend(warm['ion_pair'][k] for k in ('state', 'held', 'held_gamma', 'ne'))
    arrays.extend(warm['grid'].fields.values())
    arrays.extend(grid.fields.values())
    return dict(configuration=configuration, independent=bool(independent),
                parent_top=float(warm['forced_pc'].var.top_atmos), target_top=float(top),
                fields=[array_identity(a) for a in arrays])


class StrictPairIndex:
    def __init__(self, directory, configuration, resume=None):
        self.directory = Path(directory)
        self.directory.mkdir(parents=True, exist_ok=True)
        self.configuration = configuration
        self.entries = {}
        self.imported = {}
        if resume:
            path, expected = Path(resume[0]), resume[1]
            raw = path.read_bytes()
            if digest(raw) != expected:
                raise FatalEvaluationError('Strict pair index SHA256 differs')
            record = json.loads(raw)
            if record['format'] != 1 or record['configuration'] != configuration:
                raise FatalEvaluationError('Strict pair index configuration differs')
            for key, item in record['entries'].items():
                if not re.fullmatch('[0-9a-f]{64}',key) or not re.fullmatch('[0-9a-f]{64}',item['sha256']):
                    raise FatalEvaluationError('Malformed strict pair index')
                archive = Path(item['path'])
                if (not archive.is_absolute() or archive.name != 'inner_'+item['sha256']+'.npz'
                        or not archive.resolve().is_relative_to(self.directory.resolve())):
                    raise FatalEvaluationError('Unexpected strict pair archive name')
            self.entries.update(record['entries'])
            self.imported.update(record['entries'])

    def lookup(self, identity):
        # Persisted pairs are numerical starts only. Fresh strict confirmation
        # is required even when a previous archive used identical inputs.
        return None

    def _validate_item(self, identity, item):
        from ._inner_checkpoint import load_inner_checkpoint
        if item.get('schema') == 'work-guess-v1':
            raise FatalEvaluationError('Work guess cannot enter the strict index')
        load_inner_checkpoint(item['path'], expected_sha256=item['sha256'],
                              expected_identity=item.get('source_identity', identity))

    def publish(self, identity, item):
        self._validate_item(identity, item)
        self.entries[digest(encoded(identity))] = dict(item, source_identity=identity)
        raw = encoded(dict(format=1, configuration=self.configuration, entries=self.entries))
        checksum = digest(raw)
        path = self.directory / ('index_'+checksum+'.json')
        tmp = self.directory / '.index.tmp'
        with tmp.open('wb') as stream:
            stream.write(raw)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(tmp,path)
        fd = os.open(self.directory,os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)
        return dict(index=str(path.resolve()), index_sha256=checksum, **item)
