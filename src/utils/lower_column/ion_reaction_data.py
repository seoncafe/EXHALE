"""Authenticate the installed ion chemistry and import its native-grid driver."""
import hashlib
import os
from pathlib import Path
import sys

PACKAGE = Path(__file__).resolve().parent
MANIFEST = PACKAGE / 'data/ion_chemistry.sha256'
MANIFEST_SHA256 = 'd8a748e5635ee7b0a0376a73ab793df1cf989804328be0ce18eb2cd4eb9fe36c'
SINGLE_THREAD = ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require_single_thread_libraries():
    bad = {key: os.environ.get(key) for key in SINGLE_THREAD if os.environ.get(key) != '1'}
    if bad:
        raise RuntimeError(f'the ion driver requires one numerical-library thread in each process: {bad}')


def foreign_driver_modules(tree=None):
    """Detect chemistry modules imported from outside this installed package."""
    known = {line.split('  ', 1)[1].split('/')[-1][:-3]
             for line in MANIFEST.read_text().splitlines()
             if line.endswith('.py')}
    bad = []
    for name, module in tuple(sys.modules.items()):
        path = getattr(module, '__file__', None)
        if name.rsplit('.', 1)[-1] in known and path:
            resolved = Path(path).resolve()
            if resolved.parent != PACKAGE or not name.startswith(__package__ + '.'):
                bad.append((name, str(resolved)))
    return bad


def load_driver(expected_manifest_sha=None):
    """Read only the authenticated installed chemistry; no caller-selected tree."""
    require_single_thread_libraries()
    got = sha(MANIFEST)
    expected = MANIFEST_SHA256 if expected_manifest_sha is None else expected_manifest_sha
    if got != expected:
        raise ValueError(f'ion chemistry inventory digest {got} differs from {expected}')
    for line in MANIFEST.read_text().splitlines():
        digest, relative = line.split('  ', 1)
        path = (PACKAGE / relative).resolve()
        if not path.is_relative_to(PACKAGE.parents[1]) or sha(path) != digest:
            raise ValueError(f'installed ion chemistry differs from its inventory: {relative}')
    bad = foreign_driver_modules()
    if bad:
        raise RuntimeError(f'foreign ion chemistry modules are loaded: {bad}')
    from . import native_grid_ion_chain, data_tables, photodissociation_branches
    return dict(tree=str(PACKAGE), manifest_sha256=got, ng=native_grid_ion_chain,
                data_tables=data_tables, photodissociation_branches=photodissociation_branches)
