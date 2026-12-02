"""Read the imposed conditions from the frozen O3final Photochem build."""
from pathlib import Path
import ctypes as C
import numpy as np


_lib = C.CDLL(str(Path(__file__).with_name('imposed_boundaries.so')))
_read = _lib.imposed_boundaries
_read.argtypes = [C.c_void_p, C.c_int, C.c_void_p, C.c_void_p, C.POINTER(C.c_int)]
_read.restype = None
_labels = ('lower_fix_den', 'lower_fix_press', 'lower_vdep', 'lower_flux',
           'lower_dist_height', 'upper_veff', 'upper_flux')


def imposed_boundaries(pc):
    from . import native_abi
    nq = pc.dat.nq
    kinds = np.empty((nq, 2), dtype=np.int32, order='F')
    values = np.empty((nq, len(_labels)), dtype=np.float64, order='F')
    status = C.c_int()
    _read(native_abi.address(pc), nq, kinds.ctypes.data, values.ctypes.data, C.byref(status))
    if status.value or not np.isfinite(values).all():
        raise ValueError('Invalid native boundary specification')
    return dict(lower_type=kinds[:, 0], upper_type=kinds[:, 1], **dict(zip(_labels, values.T)))
