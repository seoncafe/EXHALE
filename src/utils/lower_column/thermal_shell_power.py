"""Native spherical heating assigned to thermal control volumes by column mass.

At fixed composition and temperature the ion driver and D2 supply volume
rates. Each native layer supplies its actual integral q r^2 dr. In that
layer take power per unit column mass and gravity as constant, so a pressure
overlap receives a fraction |dp_overlap| / |dp_native| of the native power.
ColumnResponse divides this power by its own reference area and mass weight.
"""
from dataclasses import dataclass
from .thermal_fixed_point import FatalEvaluationError
import math
from types import MappingProxyType
import numpy as np


def _array(value):
    a = np.array(value, dtype=float, copy=True)
    if a.ndim != 1 or not np.all(np.isfinite(a)):
        raise FatalEvaluationError('expected a finite one-dimensional array')
    a.setflags(write=False)
    return a


def _faces(value):
    a = _array(value)
    if len(a) < 2 or a[0] < 0 or np.any(np.diff(a) <= 0):
        raise FatalEvaluationError('radial faces must be nonnegative and strictly increasing')
    return a


def shell_volume(lower, upper):
    """Physical shell volume divided by 4*pi [cm**3]."""
    return (upper-lower)*(upper*upper + upper*lower + lower*lower)/3.0


@dataclass(frozen=True)
class NativeHeating:
    components: object
    h3p_ir_lte: np.ndarray
    miller_300K_edge: np.ndarray
    h3p_active: np.ndarray

    @property
    def net(self):
        return _array(sum(self.components.values()))

    @property
    def d2_net(self):
        return _array(self.components['delta_R'] + self.components['delta_S_UV'])


def assemble_native_heating(ion_driver_heat, delta_R, delta_S_UV,
                            T, n_H3p, n_H2, q_ir):
    """Use the final exact refreshed state; q_ir is h3p_ir_loss.q_ir.

    Stored components carry their thermal-equation signs: delta_S_UV and
    H3+ IR are subtracted. LTE is diagnostic and never added to the source.
    No direct X-ray term or boundary recombination term is added here.
    """
    arrays = [_array(v) for v in (ion_driver_heat, delta_R, delta_S_UV,
                                  T, n_H3p, n_H2)]
    drv, release, uv, temp, ions, collider = arrays
    if len({a.shape for a in arrays}) != 1 or len(drv) == 0:
        raise FatalEvaluationError('native heating arrays must have the same nonempty shape')
    if np.any(temp <= 0) or np.any(ions < 0) or np.any(collider < 0):
        raise FatalEvaluationError('invalid temperature or H3+ collider state')
    results = [q_ir(t, h, h2) for t, h, h2 in zip(temp, ions, collider)]
    miller = _array([r[0] for r in results])
    lte = _array([r[1] for r in results])
    if np.any(miller < 0) or np.any(lte < 0):
        raise FatalEvaluationError('IR cooling must be a nonnegative magnitude')
    edge = np.array([r[3]['edge_row_300K'] for r in results], dtype=bool)
    if not np.array_equal(edge, temp <= 300.0):
        raise FatalEvaluationError('Miller edge flags disagree with T <= 300 K')
    active = ions > 0
    edge.setflags(write=False)
    active.setflags(write=False)
    components = MappingProxyType(dict(ion_driver_heat=drv, delta_R=release,
                                      delta_S_UV=_array(-uv), h3p_ir_miller=_array(-miller)))
    return NativeHeating(components, lte, edge, active)


@dataclass(frozen=True)
class ShellPowerRemap:
    powers: object
    below: object
    bottom: object
    above: object
    source_power: object
    residual: object

    @property
    def net(self):
        """All target cells, including the prescribed bottom cell."""
        return _array(sum(self.powers.values()))

    @property
    def solved_net(self):
        a = np.array(self.net, copy=True)
        a[0] = 0.0
        return a


def pressure_faces(pressure):
    p = _array(pressure)
    if p.size < 2 or np.any(p <= 0) or np.any(np.diff(p) >= 0):
        raise FatalEvaluationError('Pressure faces must be positive and decrease upward')
    return p


def native_pressure_faces(pc):
    """Native face pressure [bar] from the centers' hydrostatic log-p slopes.

    Continue the adjacent slope only over each boundary half-cell, including
    the same upper half-cell used for the adapter's matching-pressure check.
    """
    p = pressure_faces(pc.wrk.pressure_hydro/1e6)
    z, dz = np.asarray(pc.var.z), np.asarray(pc.var.dz)
    if z.shape != p.shape or dz.shape != p.shape or np.any(np.diff(z) <= 0) or np.any(dz <= 0):
        raise FatalEvaluationError('Invalid native pressure reconstruction grid')
    faces = np.r_[z-dz/2, z[-1]+dz[-1]/2]
    lp = np.log(p)
    i = np.clip(np.searchsorted(z, faces)-1, 0, len(z)-2)
    return pressure_faces(np.exp(lp[i]+(faces-z[i])*(lp[i+1]-lp[i])/(z[i+1]-z[i])))


def thermal_pressure_faces(d):
    p = pressure_faces(d['p_bar'])
    # Control faces are midway between nodes in s = -ln p. Both boundary
    # control volumes end at the boundary node (half-width).
    return pressure_faces(np.r_[p[0], np.exp((np.log(p[:-1])+np.log(p[1:]))/2), p[-1]])


def remap_shell_power(native_radius_cm, native_pressure_bar, component_rates, target_pressure_bar):
    src, dst = pressure_faces(native_pressure_bar), pressure_faces(target_pressure_bar)
    radius = _faces(native_radius_cm)
    if radius.shape != src.shape or not component_rates:
        raise FatalEvaluationError('Heating requires matching native radial and pressure faces and rates')
    deep, shallow = src[:-1], src[1:]
    dp = deep-shallow
    frac = np.maximum(0., np.minimum(deep[:,None], dst[:-1]) -
                          np.maximum(shallow[:,None], dst[1:]))/dp[:,None]
    below_frac = np.maximum(0., deep-np.maximum(shallow,dst[0]))/dp
    above_frac = np.maximum(0., np.minimum(deep,dst[-1])-shallow)/dp
    volume = shell_volume(radius[:-1], radius[1:])
    powers, below, bottom, above, source_power, residual = ({} for _ in range(6))
    for name, values in component_rates.items():
        q = _array(values)
        if q.shape != volume.shape:
            raise FatalEvaluationError('Native heating size differs from native shells: '+name)
        native = q*volume
        p = _array([math.fsum(native*weight) for weight in frac.T])
        b, a = math.fsum(native*below_frac), math.fsum(native*above_frac)
        original = math.fsum(native)
        error = math.fsum([original, -b, -a, *(-p)])
        if not abs(error) <= (1e-12 + 32*np.finfo(float).eps)*math.fsum(abs(native)):
            raise FatalEvaluationError('Shell power conservation failure: '+name)
        powers[name], below[name], bottom[name], above[name] = p, b, float(p[0]), a
        source_power[name], residual[name] = original, error
    return ShellPowerRemap(*(MappingProxyType(v) for v in
                             (powers, below, bottom, above, source_power, residual)))


class ChemicalHeating:
    """Pressure-resolved heating for either thermal solver at any solved depth."""
    def __init__(self, native_radius_cm, native_pressure_bar, heating):
        self.native_radius_cm = _faces(native_radius_cm)
        self.native_pressure_bar = pressure_faces(native_pressure_bar)
        self.heating = heating
        self.last_remap = None

    def __call__(self, d):
        self.last_remap = remap_shell_power(self.native_radius_cm, self.native_pressure_bar,
                                           self.heating.components, thermal_pressure_faces(d))
        return self.last_remap.solved_net
