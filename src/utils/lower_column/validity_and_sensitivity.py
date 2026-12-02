"""Validity checks (DESIGN rev8 B4) and the rate sensitivity cases the
column reports with every result.

Validity (a refusal names its reason):
 - electron fraction x_e < 1e-4 (neutral Spencer-Fano / DYL99 regime);
 - fast-electron attachment yield S <= ionization rate P (degradation
   model property, used by the anion existence classes);
 - steady ions: the slowest damping rate of the coupled ion system,
   min over modes of -Re(lambda) of B2's neutral-manifold eigenvalues,
   faster than transport (1/t_transport); a mode with Re(lambda) >= 0
   refuses;
 - reaction temperature ranges are checked by the B2 evaluator, with the
   user-approved exceptions (KIDA 840 and 4734 as 300 K constants; the
   generic mutual-neutralization estimates over 100-1500 K; the 211 KIDA
   fits of the closed extraction v2 evaluated by their formula above their
   published upper limit, adopted); rate_status_record
   gives the status of every row at a node's temperature.

Sensitivity cases (reported, not acceptance tests):
 (a) He de-excitation: all pairs at their ~300 K values vs the adopted
     temperature treatment;
 (b) He(2^1P) + H2O, NH3 estimate: 0 and 2x;
 (c) source differences of He(2^3S)+CH4, +NH3 and He(2^1S)+NH3;
 (d) Penning ionization fraction 0.5 vs 1;
 KIDA: 840/4734 at 0.5x and 2x; generic mutual neutralization 0 and 2x;
 the rows evaluated above their published range at each node's
 temperature (ion_reactions.extended_reaction_ids) at 0.5x and 2x
 (extended_rate_scales, the rate scales of each node for the column driver).
"""
import copy
import os
import sys

import numpy as np

from . import data_tables as dt

from . import ion_reactions as ir         # noqa: E402


class Refusal(Exception):
    pass


# ------------------------------------------------------------ input values
# The one rule for numeric input of the column (scalars and arrays):
# accepted types are Python int and float and the numpy integer and
# floating types of any width (float128/longdouble included); bool and
# numpy bool, Decimal, Fraction, complex, strings and None are refused.
# The value is converted ONCE to float64, the working type, and the
# converted value must be finite and nonnegative (a longdouble 1e400 or a
# Python int 10**400 overflows the conversion and is refused).
NUMBER_TYPES = (int, float, np.integer, np.floating)


def nonnegative_real(value, what):
    """float64 of a finite, nonnegative real number of NUMBER_TYPES, else
    ValueError naming `what`."""
    if isinstance(value, (bool, np.bool_)) or not isinstance(
            value, NUMBER_TYPES):
        raise ValueError('%s is %r: not finite and nonnegative, or not a'
                         ' real number' % (what, value))
    try:
        with np.errstate(over='raise', invalid='raise'):
            x = float(np.float64(value))
    except (OverflowError, FloatingPointError):
        x = float('inf')
    if not (np.isfinite(x) and x >= 0.0):
        raise ValueError('%s is %r: not finite and nonnegative, or not a'
                         ' real number' % (what, value))
    return x


def positive_real(value, what):
    """nonnegative_real, and > 0."""
    x = nonnegative_real(value, what)
    if not x > 0.0:
        raise ValueError('%s is %r: not positive' % (what, value))
    return x


def nonnegative_reals(values, what):
    """float64 array of finite, nonnegative values.  A numpy array of an
    integer or floating dtype (not bool) is converted once and checked as a
    whole; any other input (a list, a tuple, nested rows, an object array)
    is inspected element by element with nonnegative_real BEFORE any numpy
    promotion, so that e.g. [1.0, True] refuses (True would otherwise
    become 1.0)."""
    if not isinstance(values, np.ndarray) or values.dtype == object:
        a = np.empty(0, dtype=object)
        try:
            a = np.asarray(values, dtype=object)
        except ValueError:
            raise ValueError('%s: rows of different lengths' % what)
        if a.ndim == 0:
            raise ValueError('%s: not a sequence' % what)
        return np.array([nonnegative_real(v, what) for v in a.ravel()],
                        dtype=float).reshape(a.shape)
    a = values
    if a.dtype == np.bool_ or not (np.issubdtype(a.dtype, np.integer) or
                                   np.issubdtype(a.dtype, np.floating)):
        raise ValueError('%s: dtype %s is not a real number type'
                         % (what, a.dtype))
    with np.errstate(over='ignore', invalid='ignore'):
        x = a.astype(np.float64)
    if not np.all(np.isfinite(x) & (x >= 0.0)):
        raise ValueError('%s: a value is not finite and nonnegative' % what)
    return x


def positive_reals(values, what):
    x = nonnegative_reals(values, what)
    if not np.all(x > 0.0):
        raise ValueError('%s: a value is not positive' % what)
    return x


def wavelength_grid(values, what, min_points):
    """A tabulated wavelength grid [nm]: 1-D, finite, nonnegative, strictly
    increasing (so only the first point can be 0), at least min_points
    points, positive upper endpoint."""
    wl = nonnegative_reals(values, what)
    if wl.ndim != 1 or wl.size < min_points or not wl[-1] > 0.0 or \
            not np.all(np.diff(wl) > 0.0):
        raise ValueError('%s: not a strictly increasing 1-D grid of at'
                         ' least %d points with a positive upper endpoint'
                         % (what, min_points))
    return wl


def check_absorber_table(name, tab):
    """A ground-state absorber table (photodissociation_branches.
    f3_tables), checked BEFORE any interpolation or branch filtering:
    wavelength grid (wavelength_grid): 1-D, finite, nonnegative, strictly
    increasing, at least 2 points, positive upper endpoint (a leading 0 nm
    point is an interpolation anchor of the adopted data: the Photochem
    v0.9.3 CH table starts at 0 nm with 1e-23 cm^2; Photochem reads the
    wavelengths as interpolation points, interp_discrete_to_bins); the
    absorption, ionisation and dissociation cross sections finite and
    nonnegative on that grid; every quantum-yield branch with its products
    (a tuple of names), its own positive, strictly increasing grid and
    yields in [0, 1]; the yields of the absorber's branches, the
    photodissociation-qy groups of Photochem, are branching fractions of
    the dissociation: they share one grid and sum to 1 within 1e-6 at
    every grid point (the 68 Photochem v0.9.3 tables read here deviate by
    at most 4.5e-8).  Returns the checked table (float64 arrays)."""
    if not isinstance(tab, dict):
        raise ValueError('absorber table of %s is not a table' % name)
    wl = wavelength_grid(tab['wl'], 'wavelengths of %s' % name, 2)
    out = dict(tab, wl=wl)
    for k in ('absorption', 'ionisation', 'dissociation'):
        a = nonnegative_reals(tab[k], '%s cross section of %s' % (k, name))
        if a.shape != wl.shape:
            raise ValueError('%s cross section of %s not on its wavelength'
                             ' grid' % (k, name))
        out[k] = a
    br = {}
    grid = None
    total = None
    for b, (prods, qwl, qy) in tab['branches'].items():
        if not (isinstance(prods, tuple) and prods
                and all(isinstance(p, str) for p in prods)):
            raise ValueError('products of branch %s of %s' % (b, name))
        qwl = wavelength_grid(qwl, 'yield grid of %s %s' % (name, b), 1)
        qy = nonnegative_reals(qy, 'yields of %s %s' % (name, b))
        if qy.shape != qwl.shape:
            raise ValueError('yield grid of %s %s does not match its yields'
                             % (name, b))
        if np.any(qy > 1.0):
            raise ValueError('a yield of %s %s is above 1' % (name, b))
        if grid is None:
            grid, total = qwl, qy.copy()
        elif qwl.shape != grid.shape or not np.array_equal(qwl, grid):
            raise ValueError('the branches of %s do not share one yield grid'
                             % name)
        else:
            total = total + qy
        br[b] = (prods, qwl, qy)
    if total is not None and not np.all(np.abs(total - 1.0) <= 1e-6):
        raise ValueError('the branch yields of %s do not sum to 1 (largest'
                         ' deviation %.3e)' % (name, np.max(np.abs(
                             total - 1.0))))
    out['branches'] = br
    return out


def check_electron_fraction(n_e, n_total):
    if not (np.isfinite(n_e) and n_e >= 0.0 and np.isfinite(n_total)
            and n_total > 0.0):
        raise Refusal('electron and gas densities must be finite, n_e >= 0'
                      ' and n_total > 0')
    x = n_e/n_total
    if not x < 1e-4:
        raise Refusal('x_e = %.3e is not below 1e-4 (outside the neutral'
                      ' Spencer-Fano regime)' % x)
    return x


def check_attachment_bound(anion_source, cation_source):
    if not (np.isfinite(anion_source) and np.isfinite(cation_source)
            and anion_source >= 0.0 and cation_source >= 0.0):
        raise Refusal('sources must be finite and nonnegative')
    if anion_source > cation_source*(1.0 + 1e-12):
        raise Refusal('fast-electron attachment yield %.6e exceeds the'
                      ' ionization rate %.6e' % (anion_source, cation_source))


def check_steady_ions(eigenvalues, transport_time):
    if not (np.isfinite(transport_time) and transport_time > 0.0):
        raise Refusal('transport time must be finite and positive')
    ev = np.asarray(eigenvalues, dtype=complex)
    if not np.all(np.isfinite(ev)):
        raise Refusal('non-finite eigenvalue of the ion Jacobian')
    if ev.size == 0:
        return np.inf
    if np.any(ev.real >= 0.0):
        raise Refusal('steady state not locally stable (Re lambda >= 0)')
    slowest = float(np.min(-ev.real))
    if not slowest*transport_time > 1.0:
        raise Refusal('ion relaxation (slowest damping %.3e s^-1) not'
                      ' faster than transport (time %.3e s)'
                      % (slowest, transport_time))
    return slowest


def penning_variants():
    """{case name: adopted-table variant} for the sensitivity reports."""
    base = dt.penning_rate_table()
    out = {'adopted': base}
    v = copy.deepcopy(base)
    for r in v:
        if r['form'] == 'L74':
            r['form'] = 'CONST'
            r['params'] = [dt.penning_rate_coefficient(
                dict(r, form='L74'), 300.0)]
    out['a_all_300K'] = v
    for scale, name in ((0.0, 'b_2P_estimate_0x'), (2.0, 'b_2P_estimate_2x')):
        v = copy.deepcopy(base)
        for r in v:
            if (r['level'], r['partner']) in (('2^1P', 'H2O'),
                                              ('2^1P', 'NH3')):
                r['params'] = [r['params'][0]*scale]
        out[name] = v
    # (c) source differences at 300 K, applied as +- the difference
    diff = {('2^3S', 'CH4'): 5.3e-11, ('2^3S', 'NH3'): 3.4e-10,
            ('2^1S', 'NH3'): 5.3e-10}
    for sign, name in ((-1.0, 'c_source_difference_low'),
                       (1.0, 'c_source_difference_high')):
        v = copy.deepcopy(base)
        for r in v:
            key = (r['level'], r['partner'])
            if key in diff:
                k300 = dt.penning_rate_coefficient(r, 300.0)
                f = max(0.0, (k300 + sign*diff[key])/k300)
                if r['form'] == 'L74':
                    r['params'] = [r['params'][0], r['params'][1]*f]
                else:
                    r['params'] = [r['params'][0]*f]
        out[name] = v
    # CO2: scale the L74 temperature law to the S70/U80 weighted
    # mean at 300 K (adopted, replacements R10).
    v = copy.deepcopy(base)
    for r in v:
        if (r['level'], r['partner']) == ('2^3S', 'CO2'):
            r['params'][1] *= 0.917
    out['e_CO2_scale_0.917'] = v
    # C2H2: the L74-procedure estimate dE = 21.1 meV (1.312e-9
    # exp(-244.9/T); ADOPTED_REPLACEMENTS R10, our estimate) in place of
    # the measured ~300 K constant; products still dropped
    v = copy.deepcopy(base)
    for r in v:
        if (r['level'], r['partner']) == ('2^3S', 'C2H2'):
            r['form'] = 'L74'
            r['params'] = [0.0211, 1.0]
    out['f_C2H2_L74_estimate'] = v
    # 2^3S + NO, N2O, C2H6: temperature dependence estimated (predicted
    # activation energies): the room-temperature constant at every T
    v = copy.deepcopy(base)
    for r in v:
        if r['level'] == '2^3S' and r['partner'] in ('NO', 'N2O', 'C2H6'):
            r['params'] = [dt.penning_rate_coefficient(r, 300.0)]
            r['form'] = 'CONST'
    out['i_trace_room_temperature_constant'] = v
    # 2^3S + O2, NO: the L74 scale to the weighted mean of the two
    # total-loss measurements (U80, S70): 0.909 (O2), 0.916 (NO)
    v = copy.deepcopy(base)
    for r in v:
        if r['level'] == '2^3S' and r['partner'] in ('O2', 'NO'):
            r['params'][1] *= {'O2': 0.909, 'NO': 0.916}[r['partner']]
    out['j_O2_NO_total_loss_scales'] = v
    # He(2^3S, 2^1S) + O (Cook et al. 1974 beam cross sections at a mean
    # centre-of-mass energy of 0.1 eV): the cross section times the
    # characteristic speed sqrt(2 E / mu) at 0.1 eV instead of the 300 K
    # mean relative speed, a factor 1.743 (neither a thermal rate at 774 K
    # nor an upper bound)
    v = copy.deepcopy(base)
    for r in v:
        if r['partner'] == 'O' and r['level'] in ('2^3S', '2^1S'):
            r['params'] = [r['params'][0]*1.743]
    out['k_O_cross_section_times_speed_at_0.1eV'] = v
    # missing partners (penning_missing_partners/RATES.txt, penning_oh/
    # RATES.txt for OH): each ESTIMATE
    # row 0 and 2x; the measured rows at their uncertainty (2^1S + CO2
    # +-30%, S70; 2^1P + CO2 +-0.13e-9, UK88)
    cases = [(('2^3S', 'HCN'), 'g_3S_HCN', (0.0, 2.0)),
             (('2^1S', 'C2H2'), 'g_1S_C2H2', (0.0, 2.0)),
             (('2^1S', 'HCN'), 'g_1S_HCN', (0.0, 2.0)),
             (('2^1P', 'C2H2'), 'g_1P_C2H2', (0.0, 2.0)),
             (('2^1P', 'HCN'), 'g_1P_HCN', (0.0, 2.0)),
             (('2^3S', 'OH'), 'g_3S_OH', (0.0, 2.0)),
             (('2^1S', 'OH'), 'g_1S_OH', (0.0, 2.0)),
             (('2^1P', 'OH'), 'g_1P_OH', (0.0, 2.0)),
             (('2^1S', 'CO2'), 'h_1S_CO2', (0.7, 1.3)),
             (('2^1P', 'CO2'), 'h_1P_CO2', ((2.09e-9 - 0.13e-9)/2.09e-9,
                                            (2.09e-9 + 0.13e-9)/2.09e-9))]
    # trace partners (penning_trace_partners/RATES.txt as reviewed by
    # Codex, 2026-11-19): every ESTIMATE row 0 and 2x
    trace = ('CH3', 'NH2', 'H2CO', 'C2H4', 'CH3OH', 'C3H6', 'C3H4', 'N2O',
             'C2H6', 'O')
    for r in base:
        if r['partner'] in trace and r['flag'] == 'ESTIMATE':
            cases.append(((r['level'], r['partner']),
                          'g_%s_%s' % (r['level'][2:], r['partner']),
                          (0.0, 2.0)))
    for key, stem, scales in cases:
        for scale, end in zip(scales, ('low', 'high')):
            v = copy.deepcopy(base)
            for r in v:
                if (r['level'], r['partner']) == key:
                    r['params'] = [r['params'][0]*scale]
            out['%s_%s' % (stem, ('0x' if scale == 0.0 else '2x')
                           if stem.startswith('g_') else end)] = v
    return out


PENNING_IONIZATION_FRACTION_CASES = {'adopted': 1.0, 'd_f_ion_0.5': 0.5}


def scale_reactions(reactions, ids, factor):
    """Copy of the reaction records with the rate coefficient scaled by
    factor for the ids (or id prefixes ending in ':'), for the KIDA
    sensitivity cases.  Codex's Reaction records (the B2 interface): the
    multiplicative parameter (constant k, Kooij alpha, ionpol alpha) is
    scaled.  The two constant-temperature exceptions (KIDA 840, 4734)
    cannot be scaled this way: their evaluator accepts only the published
    parameters, so their 0.5x/2x cases need a rate-scale entry in the B2
    interface; they refuse here.  The earlier stand-in dicts (alpha)
    are scaled as before."""
    import dataclasses
    out = []
    for rx in reactions:
        rid = rx.identifier if hasattr(rx, 'identifier') else rx['id']
        hit = any(rid == i or (i.endswith(':') and rid.startswith(i))
                  for i in ids)
        if not hit:
            out.append(rx)
            continue
        if hasattr(rx, 'identifier'):
            if rx.temperature_policy != 'published_range':
                raise ValueError('%s: its evaluator pins the published'
                                 ' parameters; the scaled case needs a'
                                 ' rate-scale entry in the B2 interface'
                                 % rid)
            p = tuple(rx.parameters)
            out.append(dataclasses.replace(
                rx, parameters=(p[0]*factor,) + p[1:]))
        else:
            r = dict(rx)
            r['alpha'] = r['alpha']*factor
            out.append(r)
    return out


KIDA_SENSITIVITY_CASES = {
    '840_4734_0.5x': (('kida2024:L840', 'kida2024:L4734'), 0.5),
    '840_4734_2x': (('kida2024:L840', 'kida2024:L4734'), 2.0),
    'estimate_MN_0x': (('estimate_MN:',), 0.0),
    'estimate_MN_2x': (('estimate_MN:',), 2.0),
}


EXTENDED_SENSITIVITY_FACTORS = (0.5, 2.0)


def extended_rate_scales(reactions, temperatures, factor):
    """Rate scales of each node [{identifier: factor}] of the sensitivity case
    'rows above their published range x factor': at each node the
    identifiers ion_reactions.extended_reaction_ids returns at that node's
    temperature (the rows inside their range elsewhere are not scaled).
    For the column driver's rate_scales (a list, one mapping per node)."""
    factor = nonnegative_real(factor, 'sensitivity factor')
    return [{rid: factor
             for rid in ir.extended_reaction_ids(reactions, float(T))}
            for T in temperatures]


def rate_status_record(reactions, T, rate_status):
    """{identifier: status} at temperature T of every row whose status is
    not 'inside' (e.g. 'outside stated range' for the rows evaluated above
    their published upper limit, 'between published fits'); a status
    starting with 'refuse' raises Refusal."""
    out = {}
    for rx in reactions:
        st = rate_status(rx, float(T))
        if not isinstance(st, str):
            raise Refusal('%s at %g K: status %r is not a string'
                          % (rx.identifier, T, st))
        if st.startswith('refuse'):
            raise Refusal('%s at %g K: %s' % (rx.identifier, T, st))
        if st != 'inside':
            out[rx.identifier] = st
    return out
