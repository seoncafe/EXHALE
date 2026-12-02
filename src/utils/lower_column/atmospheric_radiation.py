"""Read-only optical-input and true radiative-face measurement on accepted state.

Returns erg and watt energy products with an explicitly stated native-bin midpoint
photon-energy convention. The code does not integrate a new atmospheric state.
"""
import ctypes as C
import numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent

def measure(pc,s):
    from . import native_abi
    ptr = native_abi.address(pc)
    lib=C.CDLL(str(HERE/'native_radiation.so'))
    na=C.c_int();nw=C.c_int()
    fn=lib.radiation_sizes;fn.argtypes=[C.c_void_p,C.c_void_p,C.c_void_p]
    fn(ptr,C.byref(na),C.byref(nw));na=na.value;nw=nw.value;nz=len(s['dz'])
    gas=np.zeros((nz,nw,na),order='F');sigma=np.zeros((na,nw),order='F')
    indices=np.zeros(na,dtype=np.int32)
    tau=np.zeros((nz,nw),order='F');w0=tau.copy(order='F');gt=tau.copy(order='F')
    up=np.zeros((nz+1,nw),order='F');down=up.copy(order='F');act=up.copy(order='F')
    components=np.zeros((nz,nw,3),order='F')
    status=C.c_int()
    fn=lib.native_radiation;fn.argtypes=[C.c_void_p,C.c_int,C.c_int,C.c_int]+[C.c_void_p]*11
    fn(ptr,nz,nw,na,gas.ctypes.data,sigma.ctypes.data,indices.ctypes.data,
       tau.ctypes.data,w0.ctypes.data,gt.ctypes.data,up.ctypes.data,down.ctypes.data,
       act.ctypes.data,components.ctypes.data,C.byref(status))
    if status.value:raise ValueError('Native two-stream status '+str(status.value))
    amean=np.sqrt(abs(act[:-1])*abs(act[1:]))[::-1]
    # Photochem integrates optical transfer separately for every native bin.
    # Its photon_flux is already integrated over a bin; midpoint energy is
    # a stated energy diagnostic convention, not an extra factor of width.
    np.testing.assert_allclose(amean,s['amean'],rtol=4e-14,atol=1e-300)
    edges=s['wavl'];energy=1.9864458571489286e-9/((edges[:-1]+edges[1:])*0.5)
    incoming=s['photon_flux']*s['diurnal_fac']*s['photon_scale_factor']*energy
    up=up[::-1]*incoming;down=down[::-1]*incoming
    net=down-up
    absorbed=(net[1:]-net[:-1])/s['dz'][:,None]
    tau_b=tau[::-1];w0_b=w0[::-1];gt_b=gt[::-1]
    native_abs_tau=tau_b*(1-w0_b)
    gas_actinic=gas/s['dz'][:,None,None]*s['amean'][:,:,None]*incoming[None,:,None]
    # Allocate true two-stream face divergence in proportion to each
    # absorber's optical depth. This is distinct from the geometric-mean
    # cell actinic approximation used by native photorates.
    fraction=np.divide(gas,native_abs_tau[:,:,None],out=np.zeros_like(gas),where=native_abs_tau[:,:,None]>0)
    gas_face=absorbed[:,:,None]*fraction
    nongas=absorbed-gas_face.sum(axis=2)
    component_tau=components[::-1]
    component_share=np.divide(component_tau,native_abs_tau[:,:,None],out=np.zeros_like(component_tau),where=native_abs_tau[:,:,None]>0)
    component_absorption=absorbed[:,:,None]*component_share
    mask=edges[:-1]>=float(s['climate_edge_nm'])
    crossing=(edges[:-1]<float(s['climate_edge_nm']))&(edges[1:]>float(s['climate_edge_nm']))
    metrics={
        'actinic_restoration_max_abs':np.max(abs(amean-s['amean'])),
        'actinic_restoration_max_relative':np.max(abs(amean-s['amean'])/np.maximum(abs(s['amean']),1e-300)),
        'native_total_absorbed_erg_cm2_s':np.sum(absorbed*s['dz'][:,None]),
        'native_face_boundary_loss_erg_cm2_s':np.sum(net[-1]-net[0]),
        'gas_face_above_climate_edge_erg_cm2_s':np.sum(gas_face[:,mask]*s['dz'][:,None,None]),
        'gas_actinic_above_climate_edge_erg_cm2_s':np.sum(gas_actinic[:,mask]*s['dz'][:,None,None]),
        'gas_face_crossing_bin_erg_cm2_s':np.sum(gas_face[:,crossing]*s['dz'][:,None,None]),
        'gas_actinic_crossing_bin_erg_cm2_s':np.sum(gas_actinic[:,crossing]*s['dz'][:,None,None]),
        'native_particle_custom_absorbed_erg_cm2_s':np.sum(component_absorption[:,:,1]*s['dz'][:,None]),
        'native_scattering_cap_absorbed_erg_cm2_s':np.sum(component_absorption[:,:,2]*s['dz'][:,None]),
        'non_gas_absorbed_erg_cm2_s':np.sum(nongas*s['dz'][:,None]),
        'gas_allocation_fraction_max':np.max(fraction.sum(axis=2)),
        'absorption_negative_min_erg_cm3_s':np.min(absorbed),
    }
    return dict(metrics=metrics, net_down=net, absorbed=absorbed, gas_face=gas_face, component_absorption=component_absorption)
