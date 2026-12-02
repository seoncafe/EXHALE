"""Measured molecular-ion replacements, R1-R9 (adopted).

Rates use T_e = T_gas and continue the adopted formula outside its source
range, with an explicit status. A single measured temperature is represented
by a singleton range, never by a claimed interval of thermal validity.
Branch coefficients retain the exact adopted totals before display rounding.
Storage-ring ions are vibrationally relaxed. Their rotational distributions
are source dependent: Thomas 2012 estimates about 600 K for CH3+, uncertain.
The H2O+ exponent is our Maxwell average of Rosen's cross-section slopes,
not an author's thermal fit (fit interval 221-728.9 K).
"""
import math
from pathlib import Path

_REFERENCE_DIR = Path(__file__).resolve().parent / 'data/references'
SOURCE_PDFS = [str(_REFERENCE_DIR / name) for name in (
    'Neau_2000JCP_113_1762.pdf', 'Jensen_2000ApJ_543_764.pdf',
    'Rosen_2000FaradayDiscussion_115_295.pdf', 'Jensen_1999PRA_60_2970.pdf',
    'Alge_1983JPhysB_16_1433.pdf', 'Ojeklull_2004JCP_120_7391.pdf',
    'Thomas_2012ApJ_758_55.pdf', 'Smith_1984ApJL_284_L13.pdf',
    'Anicich_1993JPhysChemRefData_22_1469.pdf',
    'Tran_2018_ApJ_854_25.pdf', 'Rednyk_2019A&A_625_A74.pdf')]


def _temperature(T):
    if isinstance(T, bool) or not isinstance(T, (int, float)) or not math.isfinite(T) or T <= 0:
        raise ValueError('T = %r K is not a finite positive temperature' % T)


def _row(line, reactants, products, alpha, beta, limits, source, note, gamma=0.):
    return dict(id='lit:measured:L%d' % line, reactants=reactants,
                products=products, order=2, units='cm^3 s^-1',
                alpha=alpha, beta=beta, gamma=gamma, range=limits,
                policy='formula outside stated range', quote='',
                function='alpha (T/300)^beta exp(-gamma/T)', source=source,
                range_note=note, replaces=[line], ref=source)


ROWS = []
# Neau Eq.15 p.1769; geometric mean is the user's adopted normalization.
_H3O_TOTAL = math.sqrt(7.6e-7 * 4.3e-7)
for line, products, fraction in (
        (7704, ['H', 'H', 'OH'], .67), (7705, ['H', 'H2O'], .18),
        (7706, ['H2', 'OH'], .11), (7707, ['H', 'O', 'H2'], .04)):
    ROWS.append(_row(line, ['H3O+', 'e-'], products, _H3O_TOTAL*fraction,
                     -.83, (50., 1000.),
                     'Neau 2000 pp.1762,1768-1769 Eq.15; Jensen 2000 p.768 Eq.7',
                     'Derived geometric mean; Neau slope below 1000 K and zero-energy branching.'))
for line, products, fraction in (
        (7416, ['O', 'H2'], .09), (7417, ['H', 'OH'], .20),
        (7418, ['H', 'H', 'O'], .71)):
    ROWS.append(_row(line, ['H2O+', 'e-'], products, 4.3e-7*fraction,
                     -.7528, (300., 300.), 'Rosen 2000 pp.300-301 Eq.5',
                     '300 K magnitude; derived exponent fit 221-728.9 K; zero-energy branching.'))
for line, products, fraction in (
        (7816, ['H', 'H', 'NH2'], .13), (7817, ['H2', 'NH2'], .02),
        (7818, ['H', 'NH3'], .85)):
    ROWS.append(_row(line, ['NH4+', 'e-'], products, 1.35e-6*fraction,
                     -.6, (295., 600.),
                     'Alge 1983 p.1440 Eq.10; Ojekull 2004 p.7396 Table I',
                     'Thermal FALP magnitude and law; storage-ring branching at zero energy, 12 s.'))
for line, products, fraction in (
        (7678, ['C', 'H', 'H2'], .35), (7679, ['H', 'H', 'CH'], .20),
        (7680, ['CH', 'H2'], .10), (7681, ['H', 'CH2'], .35)):
    ROWS.append(_row(line, ['CH3+', 'e-'], products, 6.97e-7*fraction,
                     -.61, (10., 1000.), 'Thomas 2012 article 55 pp.1,6-7 Fig.5 Table 1',
                     'Vibrational ground state; rotational temperature uncertain, possibly 600 K. '
                     'Slope uncertainty differs: abstract +/-0.01, body +/-0.02.'))
# CH5+ fractions are unverified KIDA estimates, normalized to their sum.
for line, products, old_alpha in (
        (7259, ['H2', 'CH3'], 1.4e-8), (7260, ['H', 'CH4'], 1.4e-8),
        (7261, ['H', 'H', 'CH3'], 1.95e-7),
        (7262, ['H', 'H2', 'CH2'], 4.8e-8), (7263, ['CH', 'H2', 'H2'], 3.e-9)):
    ROWS.append(_row(line, ['CH5+', 'e-'], products, 1.1e-6*old_alpha/2.74e-7,
                     -.3, (95., 300.), 'Smith & Adams 1984 p.L14 Table 1 and text',
                     'Thermal FALP total only; branching retains unverified KIDA estimates.'))
for line, reactants, products, alpha, source, note in (
        (3237, ['CH4', 'H+'], ['H2', 'CH3+'], 4.15e-9*.82,
         'Anicich 1993 pp.1473,1567', '300 K total and branching; capture-limited estimate outside.'),
        (6262, ['CH4', 'H+'], ['H', 'CH4+'], 4.15e-9*.18,
         'Anicich 1993 pp.1473,1567', '300 K total and branching; capture-limited estimate outside.'),
        (2347, ['H2', 'H2O+'], ['H', 'H3O+'], 7.6e-10,
         'Anicich 1993 p.1511; Tran 2018 article 25 pp.1,4',
         'Evaluated near-300 K value; Tran 17-218 K supports approximate constancy within uncertainty.'),
        (3683, ['H2', 'NH2+'], ['H', 'NH3+'], 2.e-10,
         'Rednyk 2019 A74 abstract; Anicich 1993 p.1505',
         '300 K endpoint only; measured rate decreases over 15-300 K, not a constant.'),
        (2981, ['H2', 'N+'], ['H', 'NH+'], 5.e-10,
         'Anicich 1993 p.1502', 'Evaluated near-300 K normal-H2 value; constant extension assumed.')):
    ROWS.append(_row(line, reactants, products, alpha, 0., (300., 300.), source, note))
# Adopted. The fit interval describes the numerical
# partition-function model, not a measured temperature range.
L2019_ID = 'lit:estimate:L2019'
L2019_NOTE = ('model estimate with no established bracket; reverse rate '
              'anchored at room temperature')
row_2019 = _row(2019, ['H', 'CH5+'], ['CH4+', 'H2'], 1.249e-10, -.8507,
                (200., 800.), 'L2019_DETAILED_BALANCE.txt, central model',
                L2019_NOTE + '; CH4+ rotational symmetry number 2', gamma=1838.9)
ROWS.append(dict(row_2019, id=L2019_ID))
BY_ID = {r['id']: r for r in ROWS}
_BY_LINE = {int(r['id'].rsplit('L', 1)[1]): r for r in ROWS}


def range_status(row_id, T):
    _temperature(T)
    lo, hi = BY_ID[row_id]['range']
    status = 'inside' if lo <= T <= hi else 'outside stated range'
    if row_id == L2019_ID:
        return f'{status} (200-800 K model fit); {L2019_NOTE}'
    return status


def _kooij(alpha, beta, gamma, T):
    return alpha * (T/300.)**beta * math.exp(-gamma/T)


def rate_coefficient(row_id, T):
    """Return (k [cm^3 s^-1], status), continuing the formula outside range."""
    _temperature(T)
    r = BY_ID[row_id]
    k = _kooij(r['alpha'], r['beta'], r['gamma'], T)
    if not math.isfinite(k) or k < 0:
        raise ValueError('%s: rate %r not finite' % (row_id, k))
    return k, range_status(row_id, T)


def edge_value(row_id, T):
    """Comparison only: evaluate the formula at the nearer source edge."""
    _temperature(T)
    lo, hi = BY_ID[row_id]['range']
    return rate_coefficient(row_id, min(max(T, lo), hi))[0]


# Each entry is line -> (alpha, beta, gamma), evaluated by the same formula
# continuation rule as the central rates. Sensitivity names state assumptions.
_SENSITIVITIES = {}


def _case(name, lines, total, beta, fractions=None):
    if fractions is None:
        fractions = [_BY_LINE[line]['alpha']/sum(_BY_LINE[n]['alpha'] for n in lines)
                     for line in lines]
    _SENSITIVITIES[name] = {n: (total*f, beta, 0.) for n, f in zip(lines, fractions)}


_case('H3O_Neau2000', [7704,7705,7706,7707], 7.6e-7, -.83, [.67,.18,.11,.04])
# Jensen gives a 300 K value, not a thermal law; Neau slope is assumed here.
_case('H3O_Jensen2000_Neau_slope', [7704,7705,7706,7707], 4.3e-7, -.83,
      [f/1.003 for f in (.60,.25,.14,.013)])
for name, beta in [('H2O_KIDA_exponent', -.5), ('H2O_ASTRID_shape', -.8508),
                   ('H2O_flat_below_1meV', -.7183), ('H2O_break_0p08eV', -.7615),
                   ('H2O_break_0p12eV', -.7478), ('H2O_low_energy_only', -.7400)]:
    _case(name, [7416,7417,7418], 4.3e-7, beta, [.09,.20,.71])
# Eq.7 was fitted below 500 K, despite derived curves extending to 2000 K.
_case('NH4_Ojekull2004_fit_below_500K', [7816,7817,7818], 9.43e-7, -.605, [.13,.02,.85])
_case('CH5_Mul1981_secondary', [7259,7260,7261,7262,7263], 7.e-7, -.5)
_SENSITIVITIES['H2_H2O_Tran2018'] = {2347: (1.e-9, 0., 0.)}
_SENSITIVITIES['H2_N_scaled_Marquette_shape'] = {2981: (5.e-10*math.exp(41.9/300.), 0., 41.9)}
for name, entries in (
        ('H3O_KIDA', [(7704,2.6e-7,-.5),(7705,1.1e-7,-.5),(7706,6.e-8,-.5),(7707,5.6e-9,-.5)]),
        ('NH4_KIDA', [(7816,3.2e-7,-.5),(7817,1.5e-7,-.5),(7818,1.05e-6,-.5)]),
        ('CH3_KIDA', [(7678,3.e-7,-.3),(7679,1.6e-7,-.3),(7680,1.4e-7,-.3),(7681,4.e-7,-.3)]),
        ('CH5_KIDA', [(7259,1.4e-8,-.52),(7260,1.4e-8,-.52),(7261,1.95e-7,-.52),(7262,4.8e-8,-.52),(7263,3.e-9,-.52)]),
        ('CH4_H_KIDA', [(3237,2.3e-9,0.),(6262,1.5e-9,0.)]),
        ('H2_H2O_KIDA', [(2347,6.1e-10,0.)]),
        ('H2_NH2_KIDA', [(3683,1.2e-10,0.)])):
    _SENSITIVITIES[name] = {n: (a,b,0.) for n,a,b in entries}
_SENSITIVITIES['H2_N_KIDA'] = {2981: (4.16e-10, 0., 41.9)}
_L2019_CASES = {
    'L2019_KIDA': (1.5e-10, 0., 481.),
    'L2019_sigma12_illustrative': (1.249e-10 / 6., -.8507, 1838.9),
    'L2019_stiff_CH5_illustrative': (2.477e-11, 1.808, 1259.),
    'L2019_free_rotor_CH5_illustrative': (6.257e-11, -.447, 1703.),
}
for name, parameters in _L2019_CASES.items():
    _SENSITIVITIES[name] = {2019: parameters}
SENSITIVITY_CASES = tuple(_SENSITIVITIES)


def sensitivity_rate_scales(case, T):
    """Named alternative / adopted coefficient ratios, keyed by row id.

    Ojekull fit above 500 K is an extrapolation; Mul1981 is unverified
    secondary data; Jensen uses an explicitly assumed Neau slope.
    """
    _temperature(T)
    out = {}
    for line, (a,b,g) in _SENSITIVITIES[case].items():
        rid = _BY_LINE[line]['id']
        central = rate_coefficient(rid,T)[0]
        if central == 0.:
            if case == 'L2019_sigma12_illustrative':
                out[rid] = 1./6.
                continue
            raise ValueError(f'{rid}: central rate underflows at {T} K; '
                             'sensitivity cannot be represented by a scale')
        factor = _kooij(a,b,g,T)/central
        if not math.isfinite(factor) or factor < 0:
            raise ValueError('%s: sensitivity factor not finite' % case)
        out[rid] = factor
    return out


# Source ranges describe these actual alternatives, not the central fit.
_SENSITIVITY_RANGES = {
    'H3O_Neau2000': (50., 1000.),
    'H3O_Jensen2000_Neau_slope': (300., 300.),
    'NH4_Ojekull2004_fit_below_500K': (10., 500.),
    'CH5_Mul1981_secondary': (300., 300.),
    'H2_H2O_Tran2018': (17., 218.),
    'H2_N_scaled_Marquette_shape': (300., 300.),
}
for _name in SENSITIVITY_CASES:
    if _name.startswith('H2O_'):
        _SENSITIVITY_RANGES[_name] = (300., 300.)


def sensitivity_range_status(case, row_id, T):
    """Source-range status for the changed row, or central status if unchanged.

    Jensen's assumed Neau slope, every H2O+ derived slope, the scaled
    Marquette law, and the secondary Mul law have only a 300 K thermal
    normalization. Original database cases retain their original intervals.
    """
    _temperature(T)
    entries = _SENSITIVITIES[case]
    row = BY_ID[row_id]
    line = row['replaces'][0]
    if line not in entries:
        return range_status(row_id, T)
    if case in _L2019_CASES and case != 'L2019_KIDA':
        return f'illustrative {case}: {range_status(row_id,T)}'
    if case.endswith('_KIDA'):
        lo, hi = (8., 163.) if line == 2981 else (10., 300. if 7704 <= line <= 7707 else 280.)
    else:
        lo, hi = _SENSITIVITY_RANGES[case]
    return 'inside' if lo <= T <= hi else 'outside stated range'
