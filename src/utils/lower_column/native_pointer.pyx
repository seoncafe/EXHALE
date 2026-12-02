# Local diagnostic bridge to the reviewed Cython class layout. No model mutation.
from libc.stdint cimport uintptr_t
cdef extern class photochem._photochem.EvoAtmosphere [object EvoAtmosphereObject, check_size ignore]:
    cdef void *_native_vtable
    cdef void *_ptr
    cdef unsigned char _init_called

def address(EvoAtmosphere model):
    return <uintptr_t>model._ptr
