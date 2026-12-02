"""Photochem frequencies on the native grid at a frozen state.

photochem_data:get_photolysis_xs_for_reaction averages the tabulated cross
section inside each native bin and interpolates the yield at its midpoint.
photochem_vars:set_temperature adds sqrt(tiny) to the absolute product.
The actinic field saved by the adapter already contains the wind attenuation.
"""
from pathlib import Path
import numpy as np
import h5py
import ctypes


def bin_average(edges, x, y):
    tiny = np.finfo(float).tiny
    spacing = np.sqrt(np.finfo(float).eps)
    x = np.r_[x[0]*(1-spacing) if x[0] else -tiny, x, x[-1]*(1+spacing)]
    y = np.r_[tiny, y, tiny]
    points = np.union1d(edges, x[(x > edges[0]) & (x < edges[-1])])
    vals = np.interp(points, x, y, left=tiny, right=tiny)
    areas = (vals[:-1] + vals[1:]) * (0.5*np.diff(points))
    return np.add.reduceat(areas, np.searchsorted(points, edges[:-1])) / np.diff(edges)


def photolysis_bands(state, xs_dir):
    edges = state['wavl']
    centers = (edges[1:] + edges[:-1]) / 2
    flux = state['amean'] * state['photon_flux'] * state['diurnal_fac'] * state['photon_scale_factor']
    # The climate edge crosses a native bin. Preserve that contribution
    # separately until the spectrum inside that bin has been allocated.
    edge = state['climate_edge_nm']
    masks = (edges[1:] <= edge, (edges[:-1] < edge) & (edges[1:] > edge), edges[:-1] >= edge)
    if not np.all(sum(m.astype(int) for m in masks) == 1):
        raise ValueError('Invalid wavelength partition')
    library = ctypes.CDLL(str(Path(__file__).resolve().with_name('action_spectrum.so')))
    fn = library.action_spectrum
    vector = np.ctypeslib.ndpointer(np.float64, ndim=1, flags='C_CONTIGUOUS')
    fn.argtypes = [ctypes.c_int]*3 + [vector]*6 + [ctypes.POINTER(ctypes.c_int)]
    fn.restype = None
    kernels = []
    for row in state['photonums'] - 1:
        equation = str(state['equations'][row])
        species = equation.split(' + ')[0]
        with h5py.File(Path(xs_dir) / (species+'.h5'), 'r') as f:
            for channel in ('photodissociation', 'photoionisation'):
                group = f.get(channel+'-qy')
                if group is not None and equation in group:
                    break
            else:
                raise ValueError(equation)
            x, sigma, y, qy = [np.ascontiguousarray(v, dtype=np.float64) for v in
                                (f['wavelengths'][:], f[channel][:],
                                 group['wavelengths'][:], group[equation][:])]
            action = np.empty_like(centers)
            status = ctypes.c_int()
            fn(len(centers), len(x), len(y), edges, x, sigma, y, qy, action, ctypes.byref(status))
            if status.value:
                raise ValueError('Native action spectrum interpolation failed for '+equation)
            kernels.append(action)
    kernel = np.array(kernels)
    bands = np.stack([flux[:,m] @ kernel[:,m].T for m in masks])
    actual = state['prates']
    if not np.allclose(bands.sum(axis=0), actual, rtol=1e-10, atol=1e-135):
        idx = np.unravel_index(np.argmax(abs(bands.sum(axis=0)-actual)), actual.shape)
        raise ValueError(f'Band sum disagrees at {idx}: {bands[:,idx[0],idx[1]]} vs {actual[idx]}')
    return bands, kernel


def divide_crossing_bin(state, bands, spectrum_path):
    """Use Photochem's bin photon energy and the incident energy integral.

    At fixed native opacity, actinic multiplier and quantum yield the
    relative contribution is the fractional incident bin energy. A finer
    within-bin transfer would require new cross sections and a new solve.
    """
    edge = float(state['climate_edge_nm'])
    grid = state['wavl']
    crossing = np.flatnonzero((grid[:-1] < edge) & (edge < grid[1:]))
    if not crossing.size:
        return np.stack([bands[0], bands[2]])
    i, = crossing
    a, b = grid[i:i+2]
    wave, energy = np.loadtxt(spectrum_path, skiprows=1, unpack=True)
    if not (wave[0] <= a < b <= wave[-1] and np.all(np.diff(wave) > 0)
            and np.isfinite(energy).all() and np.all(energy >= 0)):
        raise ValueError('Incident spectrum does not cover the crossing bin')
    split = np.array([a, edge, b])
    integrals = bin_average(split, wave, energy) * np.diff(split)
    if integrals.sum() == 0:
        if np.any(bands[1] != 0):
            raise ValueError('Positive native frequency in a dark crossing bin')
        fraction = 0.
    else:
        fraction = integrals[0]/integrals.sum()
    return np.stack([bands[0]+fraction*bands[1], bands[2]+(1-fraction)*bands[1]])


