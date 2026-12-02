"""Hydrostatic placement of a common native grid at a prescribed T(p)."""
import numpy as np
from .thermal_fixed_point import FatalEvaluationError
from .pressure_grid import TrialGrid


def temperature_at_pressure(profile, pressure_bar, *, reference_temperature=None,
                            prescribed_deep_bar=None):
    """Evaluate T(p), using the prescribed deep reference beyond trial support.

    Both pressures and the reference callable use bar. The caller must supply
    a physical boundary at or deeper than the bottom of the thermal domain.
    Only unsupported pressures deeper than that boundary use the reference;
    missing active or upper-atmosphere coverage remains a fatal error. This
    does not extend the thermal solution or clamp its endpoint temperature.
    """
    p = np.asarray(pressure_bar, dtype=float)
    if not np.all(np.isfinite(p)) or np.any(p <= 0):
        raise FatalEvaluationError('Invalid pressure in temperature evaluation')
    if (reference_temperature is None) != (prescribed_deep_bar is None):
        raise FatalEvaluationError('Deep reference requires its prescribed pressure boundary')
    if reference_temperature is None:
        return profile.at(p)
    if not np.isfinite(prescribed_deep_bar) or prescribed_deep_bar <= 0:
        raise FatalEvaluationError('Invalid prescribed deep pressure boundary')
    deep = (p > profile.pressure_bar[-1]) & (p > prescribed_deep_bar)
    result = np.empty_like(p)
    result[~deep] = profile.at(p[~deep])
    if np.any(deep):
        result[deep] = reference_temperature(p[deep])
    if not np.all(np.isfinite(result)) or np.any(result <= 0):
        raise FatalEvaluationError('Invalid prescribed temperature')
    return result


def predict_native_grid(pc, profile, target_face_bar, adapter, *,
                        reference_temperature=None, prescribed_deep_bar=None):
    """Keep the previous composition for a placement prediction only.

    At fixed mass and pressure, d(1/r)/dln(p) scales as T/m. Integrate
    this relation along the accepted grid with its measured pressure
    scale and composition. The trial re-solves both atmospheres and
    measures the realized pressure and temperature again.
    """
    z = np.asarray(pc.var.z)
    p = np.asarray(pc.wrk.pressure_hydro)/adapter.sch.BAR
    if np.any(np.diff(p) >= 0):
        raise FatalEvaluationError('Nonmonotone native pressure')
    top, H = adapter.top_face_pressure(pc)
    bottom = float(pc.var.bottom_atmos)
    log_p0 = np.log(p[0]) + (bottom-z[0])*np.log(p[1]/p[0])/(z[1]-z[0])
    # Include the requested pressure at the upper face of the new grid.
    bottom_p = np.exp(log_p0)
    if not np.isfinite(target_face_bar) or not 0 < target_face_bar < bottom_p:
        raise FatalEvaluationError('Requested match lies outside the hydrostatic atmosphere')
    old_z = np.r_[bottom,z]
    old_p = np.r_[bottom_p,p]
    old_t = np.r_[pc.var.temperature[0]+(bottom-z[0])*
                  (pc.var.temperature[1]-pc.var.temperature[0])/(z[1]-z[0]), pc.var.temperature]
    if target_face_bar < p[-1]:
        match_z = float(pc.var.top_atmos) + H*np.log(top/(target_face_bar*adapter.sch.BAR))
        match_t = old_t[-1]+(match_z-z[-1])*(old_t[-1]-old_t[-2])/(z[-1]-z[-2])
    else:
        match_z = np.interp(np.log(target_face_bar),np.log(old_p[::-1]),old_z[::-1])
        match_t = np.interp(match_z,old_z,old_t)
    below = old_p > target_face_bar
    za = np.r_[old_z[below],match_z]
    p_knots = np.r_[old_p[below],target_face_bar]
    old_T = np.r_[old_t[below],match_t]
    temp = temperature_at_pressure(profile, p_knots,
                                   reference_temperature=reference_temperature,
                                   prescribed_deep_bar=prescribed_deep_bar)
    if np.any(old_T <= 0):
        raise FatalEvaluationError('Nonpositive temperature in hydrostatic prediction')
    inv_r = 1/(pc.dat.planet_radius+za)
    factor = temp/old_T
    mapped = inv_r[0]+np.r_[0.,np.cumsum(np.diff(inv_r)*(factor[1:]+factor[:-1])/2)]
    if np.any(mapped <= 0) or np.any(np.diff(mapped) >= 0):
        raise FatalEvaluationError('Hydrostatic prediction has no finite monotone radius')
    new_z = 1/mapped-pc.dat.planet_radius
    new_z[0] = bottom
    return float(new_z[-1]), new_z, np.log(p_knots)


def sample_native_grid(template, predicted, profile, eddy_at_pressure, *,
                       reference_temperature=None, prescribed_deep_bar=None):
    """Use Photochem's actual grid generator for exact floating point faces."""
    top, z_knots, ln_p = predicted
    template.destroy_stepper()
    template.clear_press_temp_edd_profile()
    template.var.toa_pressure_maintenance.enabled = False
    template.update_vertical_grid(TOA_alt=top)
    centers = template.var.z
    if centers[0] < z_knots[0] or centers[-1] > z_knots[-1]:
        raise FatalEvaluationError('Native centers outside hydrostatic prediction')
    pressure = np.exp(np.interp(centers, z_knots, ln_p))
    temperature = temperature_at_pressure(profile, pressure,
                                          reference_temperature=reference_temperature,
                                          prescribed_deep_bar=prescribed_deep_bar)
    return TrialGrid(centers, template.var.dz, temperature, eddy_at_pressure(pressure))
