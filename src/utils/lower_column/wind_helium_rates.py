"""The wind's own He(2^3S) rate definitions, evaluated in Python for the
lower column (one definition for each rate).

Source: src/modules/radiation/Cool_coeff.f90 of this tree (module
cooling_coefficients) and src/modules/init/parameters.f90.  Nothing is
copied by hand: every constant (parameters, Bray et al. 2000 tables,
CHIANTI Burgess-Tully knots, the fit coefficients inside the function
bodies) is read from those files at import time, and the Python code
reproduces the Fortran formula of each function line by line.  The test
tests/test_wind_helium_rates.py compiles the same functions, extracted
verbatim from the source file, in a scratch directory and compares.

Functions (Fortran name, Cool_coeff.f90 line of the definition, as read):
  ioniz_HeI23S_H        He(2^3S) + H total ionization (Garcia Munoz 2025,
                        Movre & Meyer 1997 average); accuracy claimed
                        200-10 000 K
  ioniz_HeI23S_H2       He(2^3S) + H2 total loss, used as ionization
                        (Lindinger, Schmeltekopf & Fehsenfeld 1974 at and
                        below 700 K, held below 273 K; Cohen & Lane 1977
                        through the Garcia Munoz 2025 network file at and
                        above 900 K; between, L^(1-w) C^w, w linear in T); accepted
                        from the column's 100 K floor to 10 000 K
  f_penning_HeI23S      Penning share of the two totals (0.9; 0.1
                        associative, HeH+)
  deexcitation_rate_HeI_23S_11S, excitation_rate_HeI_23S_21S,
  excitation_rate_HeI_23S_21P   electron impact (Bray et al. 2000 table
                        5.62e3-5.62e5 K, CHIANTI he_1 shape outside, no
                        accuracy claim below 1e3 K)
  excitation_rate_HeI_23S_singlets_n3  electron impact to n = 3 singlets
                        (fit 1e3-1e5 K)
  ionization_rate_HeI_23S  electron impact ionization (Black 1981,
                        1e3-1e5 K)
Validity: each function refuses (ValueError) outside its stated range;
the ranges are the ones written at the Fortran definitions, except that
ioniz_HeI23S_H2 is accepted down to the column's 100 K temperature floor,
where the Fortran edge rule (the 273 K value held) applies.
"""
import math
import re

from pathlib import Path
SRC = str(Path(__file__).resolve().parents[2])
COOL = SRC + '/modules/radiation/Cool_coeff.f90'
PARAMS = SRC + '/modules/init/parameters.f90'

VALIDITY_K = {
    'ioniz_HeI23S_H': (200.0, 1.0e4),
    'ioniz_HeI23S_H2': (100.0, 1.0e4),
    'electron_23S': (1.0e3, 5.62e5),
    'excitation_rate_HeI_23S_singlets_n3': (1.0e3, 1.0e5),
    'ionization_rate_HeI_23S': (1.0e3, 1.0e5),
}

_NUM = r'[-+]?\d+\.?\d*(?:[dDeE][-+]?\d+)?'


def _f(x):
    return float(x.replace('d', 'e').replace('D', 'e'))


def _joined(path):
    """Source text with Fortran continuation lines joined."""
    txt = open(path).read()
    return re.sub(r'&\s*\n\s*&?', ' ', txt)


def _parameter(text, name):
    m = re.search(r'parameter\s*::[^\n]*?\b%s\s*(?:\(\s*\d+\s*\))?\s*=\s*(\[[^\]]*\]|%s)'
                  % (re.escape(name), _NUM), text, re.I)
    if not m:
        raise KeyError('parameter %s not found' % name)
    v = m.group(1)
    if v.startswith('['):
        return [_f(x) for x in re.findall(_NUM, v)]
    return _f(v)


def _function_body(text, name):
    m = re.search(r'function\s+%s\b(.*?)end\s+function\s+%s'
                  % (re.escape(name), re.escape(name)), text, re.S | re.I)
    if not m:
        raise KeyError('function %s not found' % name)
    return m.group(1)


def _numbers(body, after, until=None):
    """Signed floating literals (d exponent) of the executable text after
    `after` (up to `until`), in source order; a sign written with spaces
    before a literal ("- 2.8d-1") belongs to it."""
    i = body.index(after) + len(after)
    j = body.index(until, i) if until else len(body)
    out = []
    for sign, lit in re.findall(r'([-+]?)\s*(\d+\.\d*[dD][-+]?\d+)',
                                body[i:j]):
        out.append(-_f(lit) if sign == '-' else _f(lit))
    return out


_P = _joined(PARAMS)
_C = _joined(COOL)
pi = _parameter(_P, 'pi')
kb_eV = _parameter(_P, 'kb_eV')
kb_erg = _parameter(_P, 'kb_erg')
m_e = _parameter(_P, 'm_e')
hp_erg = _parameter(_P, 'hp_erg')
e_th_HeI = _parameter(_P, 'e_th_HeI')
e_th_HeTR = _parameter(_P, 'e_th_HeTR')
coll_rate_prefactor = hp_erg**2/((2.0*pi*m_e)**1.5*math.sqrt(kb_erg))
E_HeI_23S_eV = e_th_HeI - e_th_HeTR
E_HeI_21S_23S_eV = _parameter(_C, 'E_HeI_21S_23S_eV')
E_HeI_21P_23S_eV = _parameter(_C, 'E_HeI_21P_23S_eV')
f_penning_HeI23S = _parameter(_C, 'f_penning_HeI23S')
bray_logT_first = _parameter(_C, 'bray_logT_first')
bray_dlogT = _parameter(_C, 'bray_dlogT')
BRAY = {k: _parameter(_C, 'bray_ups_' + k)
        for k in ('11S_23S', '23S_21S', '23S_21P')}
BT = {k: dict(type=int(_parameter(_C, 'bt_type_' + k)),
              dE=_parameter(_C, 'bt_dE_' + k), C=_parameter(_C, 'bt_C_' + k),
              knots=_parameter(_C, 'bt_knots_' + k))
      for k in ('11S_23S', '23S_21S', '23S_21P')}
_H = _numbers(_function_body(_C, 'ioniz_HeI23S_H'), 'k = ')
_H2_BODY = _function_body(_C, 'ioniz_HeI23S_H2')
_H2P = {n: _parameter(_H2_BODY, n)
        for n in ('k0_L74', 'E0_L74', 'dE_H2_L74', 'T_floor_L74',
                  'T_join_lo', 'T_join_hi')}
_H2_CL77 = _numbers(_H2_BODY, 'k_CL77 =', '\n')
_BLACK = _numbers(_function_body(_C, 'ionization_rate_HeI_23S'),
                  'ionization_rate_HeI_23S =')
_N3_BODY = _function_body(_C, 'excitation_rate_HeI_23S_singlets_n3')
_N3 = _numbers(_N3_BODY, 'E_s_K =', '\n')[:1] + \
    _numbers(_N3_BODY, 'upsilon_quartic_logT(', ', T)')


def _check(name, T):
    lo, hi = VALIDITY_K[name]
    if not (lo <= T <= hi):
        raise ValueError('%s: T = %g K outside its stated range %g-%g K'
                         % (name, T, lo, hi))


def ioniz_HeI23S_H(T, check=True):
    if check:
        _check('ioniz_HeI23S_H', T)
    a, c, d1, d2, d3 = _H
    lnT = math.log(T)
    return a*math.exp(c/T + d1*lnT + d2*lnT**2 + d3*lnT**3)


def ioniz_HeI23S_H2(T, check=True):
    """Total He(2^3S) + H2 loss [cm^3 s^-1] (Cool_coeff.f90): the
    Lindinger et al. (1974) Eq. (2) form at and below 700 K (its 273 K value
    held below 273 K), the Cohen & Lane (1977) average C at and above 900 K,
    and between them L(T)^(1-w) C(T)^w, w = (T - 700 K)/(200 K), both forms
    at the local T (not ln k linear in T)."""
    if check:
        _check('ioniz_HeI23S_H2', T)
    p = _H2P
    T_L74 = min(max(T, p['T_floor_L74']), p['T_join_hi'])
    k_L74 = p['k0_L74']*math.exp(-p['dE_H2_L74']/p['E0_L74']
                                 - p['dE_H2_L74']/(kb_eV*T_L74))
    a, b, c = _H2_CL77
    k_CL77 = a*T**b*math.exp(c/T)
    if T <= p['T_join_lo']:
        return k_L74
    if T >= p['T_join_hi']:
        return k_CL77
    frac_join = (T - p['T_join_lo'])/(p['T_join_hi'] - p['T_join_lo'])
    return math.exp((1.0 - frac_join)*math.log(k_L74)
                    + frac_join*math.log(k_CL77))


def ionization_rate_HeI_23S(T, check=True):
    if check:
        _check('ionization_rate_HeI_23S', T)
    a, b = _BLACK          # source: a*sqrt(T)*exp(b/T), b written signed
    return a*math.sqrt(T)*math.exp(b/T)


def chianti_bt_upsilon_5knot(itype, dE_Ry, C_bt, y, T):
    Ry_eV = 13.605693122994
    h = 0.25
    x = max(kb_eV*T, 0.0)/(dE_Ry*Ry_eV)
    s = min(x/(x + C_bt), 1.0)
    r = [6.0*(y[i] - 2.0*y[i + 1] + y[i + 2])/h**2 for i in range(3)]
    w2 = 4.0 - 0.25
    d2 = r[1] - 0.25*r[0]
    w3 = 4.0 - 1.0/w2
    d3 = r[2] - d2/w2
    M = [0.0]*5
    M[3] = d3/w3
    M[2] = (d2 - M[3])/w2
    M[1] = (r[0] - M[2])/4.0
    k = min(int(s/h), 3) + 1
    t0 = (k - 1)*h
    t1 = t0 + h
    Mk, Mk1, yk, yk1 = M[k - 1], M[k], y[k - 1], y[k]
    S = (Mk*(t1 - s)**3/(6.0*h) + Mk1*(s - t0)**3/(6.0*h)
         + (yk/h - Mk*h/6.0)*(t1 - s) + (yk1/h - Mk1*h/6.0)*(s - t0))
    return S/(x + 1.0) if itype == 3 else S


def upsilon_HeI_bray_table(key, T):
    tab = BRAY[key]
    bt = BT[key]
    f_bt = lambda TT: chianti_bt_upsilon_5knot(bt['type'], bt['dE'], bt['C'],
                                               bt['knots'], TT)
    hl = 1.0e-3
    L = [math.log10(v) for v in tab]
    pos = (math.log10(max(T, 1e-300)) - bray_logT_first)/bray_dlogT
    if not pos >= 0.0:
        return tab[0]*f_bt(T)/f_bt(10.0**bray_logT_first)
    if pos > 8.0:
        lt_end = bray_logT_first + 8.0*bray_dlogT
        return tab[8]*f_bt(T)/f_bt(10.0**lt_end)
    k = min(int(pos), 7) + 1
    f = pos - (k - 1)
    m = []
    for node in (k, k + 1):
        if node in (1, 9):
            lt_end = bray_logT_first + (node - 1)*bray_dlogT
            m.append(bray_dlogT/(2.0*hl)*math.log10(
                f_bt(10.0**(lt_end + hl))/f_bt(10.0**(lt_end - hl))))
        else:
            sl = L[node - 1] - L[node - 2]
            sr = L[node] - L[node - 1]
            m.append(0.0 if sl*sr <= 0.0 else 2.0/(1.0/sl + 1.0/sr))
    h00 = (1.0 + 2.0*f)*(1.0 - f)**2
    h10 = f*(1.0 - f)**2
    h01 = f**2*(3.0 - 2.0*f)
    h11 = f**2*(f - 1.0)
    return 10.0**(h00*L[k - 1] + h10*m[0] + h01*L[k] + h11*m[1])


def deexcitation_rate_HeI_23S_11S(T, check=True):
    if check:
        _check('electron_23S', T)
    return coll_rate_prefactor/(3.0*math.sqrt(T)) * \
        upsilon_HeI_bray_table('11S_23S', T)


def excitation_rate_HeI_23S_21S(T, check=True):
    if check:
        _check('electron_23S', T)
    return coll_rate_prefactor/(3.0*math.sqrt(T)) * \
        upsilon_HeI_bray_table('23S_21S', T) * \
        math.exp(-E_HeI_21S_23S_eV/(kb_eV*T))


def excitation_rate_HeI_23S_21P(T, check=True):
    if check:
        _check('electron_23S', T)
    return coll_rate_prefactor/(3.0*math.sqrt(T)) * \
        upsilon_HeI_bray_table('23S_21P', T) * \
        math.exp(-E_HeI_21P_23S_eV/(kb_eV*T))


def excitation_rate_HeI_23S_singlets_n3(T, check=True):
    if check:
        _check('excitation_rate_HeI_23S_singlets_n3', T)
    E_s_K, c0, c1, c2, c3, c4 = _N3
    x = math.log10(min(max(T, 1.0e3), 1.0e5)/1.0e4)
    ups = 10.0**(c0 + x*(c1 + x*(c2 + x*(c3 + x*c4))))
    return coll_rate_prefactor/(3.0*math.sqrt(T))*ups*math.exp(-E_s_K/T)
