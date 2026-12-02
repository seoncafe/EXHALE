"""Check the linked Photochem extension before reading its private native types."""
from functools import lru_cache
import hashlib
from pathlib import Path


@lru_cache(maxsize=1)
def verify_abi():
    import photochem._photochem as compiled
    expected = Path(__file__).with_name('photochem_abi.sha256').read_text().strip()
    with Path(compiled.__file__).open('rb') as f:
        actual = hashlib.file_digest(f,'sha256').hexdigest()
    if expected != actual:
        raise ValueError('Lower-column accessors were compiled for a different Photochem ABI')


def address(pc):
    verify_abi()
    from .native_pointer import address as native_address
    return native_address(pc)
