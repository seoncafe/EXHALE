"""Native material transport and flux at each layer face."""
from pathlib import Path
import ctypes as C
import numpy as np
HERE=Path(__file__).resolve().parent


def coefficients(pc):
    from . import native_abi

    nq,nz=pc.wrk.usol.shape;npq=pc.wrk.wfall.shape[0]
    coef=np.zeros((nq,nz,6),order='F');u=np.zeros((nq,nz),order='F')
    fall=np.zeros((npq,nz),order='F');bounds=np.zeros((nq,5),order='F')
    bc=np.zeros((nq,2),dtype=np.int32,order='F');status=C.c_int()
    lib=C.CDLL(str(HERE/'copy_transport.so'));fn=lib.copy_transport
    fn.argtypes=[C.c_void_p,C.c_int,C.c_int,C.c_int]+[C.c_void_p]*6
    fn(native_abi.address(pc),nq,nz,npq,coef.ctypes.data,u.ctypes.data,
       fall.ctypes.data,bounds.ctypes.data,bc.ctypes.data,C.byref(status))
    if status.value:raise ValueError('Native coefficient shape check failed')
    np.testing.assert_array_equal(u,pc.wrk.usol);np.testing.assert_array_equal(fall,pc.wrk.wfall)
    return coef,u,fall,bounds,bc


def interior_faces(coefficients, usol, dz):
    """Return upward flux [molecules cm^-2 s^-1] at nz+1 faces.

    coefficients has shape (nq,nz,6), ordered DU,DD,DL,ADU,ADD,ADL.
    Aerosol usol and flux count molecular formula units, as in Photochem's
    evolving state; they do not count particles. Exterior faces are zero
    for internal transport. Boundary exchange must be added separately.
    """
    c=np.asarray(coefficients);u=np.asarray(usol);dz=np.asarray(dz)
    if u.ndim!=2 or c.shape!=u.shape+(6,) or dz.shape!=(u.shape[1],):
        raise ValueError('Transport coefficient, state and layer shapes differ')
    if not np.all(np.isfinite(dz)) or np.any(dz<=0) or not np.all(dz==dz[0]):
        raise ValueError('The native stencil requires the recorded uniform grid')
    DU,ADU,ADL=c[:,:,0],c[:,:,3],c[:,:,5]
    lower=(DU[:,:-1]+ADL[:,1:])*u[:,:-1]*dz[:-1]
    upper=-(DU[:,:-1]+ADU[:,:-1])*u[:,1:]*dz[:-1]
    flux=np.zeros((u.shape[1]+1,u.shape[0]))
    flux[1:-1]=(lower+upper).T
    if not np.isfinite(flux).all():raise ValueError('Nonfinite native face flux')
    return flux,lower.T,upper.T
