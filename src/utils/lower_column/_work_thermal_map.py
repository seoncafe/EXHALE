"""Extrapolated changes of the thermal map at retained chemistry iterates."""
from collections import deque
import math
import numpy as np

from .thermal_fixed_point import FatalEvaluationError, heating_difference, temperature_pressure_nodes
from ._temperature_grid import temperature_at_pressure


def geometric_tail(first, second):
    if not all(math.isfinite(x) and x >= 0 for x in (first, second)):
        raise FatalEvaluationError('Invalid working map change')
    rho = second / first if first else None
    if rho is not None and not math.isfinite(rho):
        rho = None
    if second == 0:
        status, bias = ('flat' if first == 0 else 'contracting'), 0.
    elif rho is not None and rho < 1:
        status = 'slow_contraction' if rho >= 0.9 else 'contracting'
        bias = second * rho / (1 - rho)
    else:
        # Empirical work-phase criterion checked by a strict shadow.
        # The factor three is a stopping estimate, not an error bound.
        status, bias = 'empirical_work', 3 * max(first, second)
    score = first + second + bias if status == 'empirical_work' else max(first, second, bias)
    return dict(first=first, second=second, rho=rho, status=status, bias=bias, score=score)


def work_window_ready(previous_r, current_r, residual_limit, temperature, temperature_limit,
                      powers, power_limit):
    def within(metric, limit):
        # Record the geometric tail even when contraction is too slow to stop.
        return metric['status'] != 'slow_contraction' and metric['score'] <= limit

    return (max(previous_r, current_r) <= residual_limit
            and within(temperature, temperature_limit)
            and all(within(value, power_limit) for value in powers.values()))


class ThermalMapWindow:
    """Three exact samples of the working map on a single placed grid."""
    def __init__(self):
        self.samples = deque(maxlen=3)

    def observe(self, evaluation, held_hash, residual, limit, temperature_limit,
                power_limit=0.05):
        if not all(math.isfinite(x) and x >= 0 for x in
                   (residual, limit, temperature_limit, power_limit)):
            raise FatalEvaluationError('Invalid work stopping scale')
        if any(held_hash == item[0] for item in self.samples):
            self.samples.clear()
        self.samples.append((held_hash, evaluation, residual))
        result = dict(ready=False, samples=len(self.samples), r_limit=limit, r=residual)
        if len(self.samples) < 3:
            return result
        a, b, c = (item[1] for item in self.samples)
        lo, hi = c.profile.pressure_bar[[0,-1]]
        nodes = temperature_pressure_nodes(c.profile.pressure_bar,
                                           *(v.thermal_star.pressure_bar for v in (a,b,c)))
        nodes = nodes[(nodes >= lo) & (nodes <= hi)]
        maps = [v.thermal_star.at(nodes) for v in (a,b,c)]
        temp = geometric_tail(*(float(np.max(abs(y-x))) for x,y in zip(maps,maps[1:])))
        total1, parts1 = heating_difference(a,b)
        total2, parts2 = heating_difference(b,c)
        powers = {k: geometric_tail(parts1[k],parts2[k]) for k in parts1}
        powers['signed_total'] = geometric_tail(total1,total2)
        ready = work_window_ready(self.samples[1][2], residual, limit, temp, temperature_limit,
                                  powers, power_limit)
        return dict(result, ready=bool(ready), temperature=temp, shell_power=powers,
                    criterion="work-phase estimate checked by strict shadow; not an error bound")


def placement_errors(pc, profile, match, prediction, adapter, deep, work_temperature=None):
    pressure = np.asarray(pc.wrk.pressure_hydro)/adapter.sch.BAR
    face = float(adapter.top_face_pressure(pc)[0]/adapter.sch.BAR)
    if not np.isfinite(face) or face <= 0 or np.any(np.diff(pressure) >= 0):
        raise FatalEvaluationError('Invalid native pressure for placement')
    error = pc.var.temperature - temperature_at_pressure(profile, pressure, **deep)
    worst = int(np.argmax(abs(error)))
    placed = float(np.interp(pc.var.z[worst],prediction[1],prediction[2]))
    # All one-sided segments from the match through the top two native centers.
    top_end = max(match, pressure[-2])
    p=profile.pressure_bar
    knots = temperature_pressure_nodes([match, top_end], p[(p > match) & (p < top_end)])
    temperature = profile.at(knots)
    # ThermalProfile interpolates in float64 ln(p). Distinct pressures can
    # coincide in that coordinate. Only segments with finite width have a slope.
    log_width = np.diff(np.log(knots))
    resolved = log_width > 0
    slope = float(np.max(np.abs(np.diff(temperature)[resolved] / log_width[resolved]),
                         initial=0.0))
    if not np.isfinite(slope):
        raise FatalEvaluationError('Nonfinite temperature slope near the matching face')
    if not np.all(np.isfinite(error)):
        raise FatalEvaluationError('Nonfinite native temperature error at placement')
    ptol=adapter.TOP_FACE_TOL
    ttol=1.0
    if work_temperature is not None:
        ttol=max(ttol,work_temperature)
        if slope>0:
            ptol=max(ptol,work_temperature/slope)
    off=float(np.log(face/match))
    terr=float(abs(error[worst]))
    return dict(max_native_temperature_error_K=terr, worst_layer=worst,
                signed_T_error_K=float(error[worst]), actual_pressure_bar=float(pressure[worst]),
                placed_pressure_bar=float(np.exp(placed)), layer_ln_p_offset=float(np.log(pressure[worst])-placed),
                match_pressure_bar=match, face_pressure_bar=face, face_excess_bar=face-match,
                face_ln_p_offset=off, matching_log_pressure_error=abs(off),
                top_slope_K=slope, temperature_limit_K=ttol, face_limit=ptol,
                normalized_placement_error=max(terr/ttol,abs(off)/ptol))
