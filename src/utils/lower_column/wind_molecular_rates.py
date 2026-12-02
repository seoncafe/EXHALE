"""The wind's own definitions of the ion reactions of the lower-column ion
chemistry, evaluated in Python (adopted choices):
  * every reaction that the wind and the KIDA subset both carry uses the
    wind's definition (one definition for each rate); KIDA is used for the
    rest;
  * every ion reaction the wind carries is in the column set with the
    wind's definition, also where KIDA has no row;
  * the wind function is used EXACTLY as the wind evaluates it, at every
    temperature, inside or outside its stated range.  Each use outside the
    range is recorded (status 'outside stated range'); the value at the
    nearer range edge is a SENSITIVITY case (edge_value), never the adopted
    value.  The wind's own extrapolation is a separate physics item.

Sources (read at import time; nothing is copied by hand):
  src/modules/lower_atmosphere/mol_rates.f90   R5-R11, R13, R14, R16-R19,
                                               R23, rk_H2p_He_HeHp
  src/modules/radiation/Cool_coeff.f90         rr_badnell with the
                                               arguments of alphaB_HII_new
                                               and alphaB_HeII_new,
                                               dr_HeII_badnell, and the
                                               C II -> C I fit bad_CI of
                                               alpha_rr_metal/alpha_dr_metal
  src/modules/radiation/charge_exchange.f90    he_h_cx_rates rows B1, B2
                                               (published_rate_coefficient
                                               cases 24, 25,
                                               nonradiative_electron_capture
                                               _Hep_from_H,
                                               detailed_balance_ratio)
  src/modules/lower_atmosphere/oxygen_rates.f90 rk_D1_Hep_CO
  src/modules/lower_atmosphere/h2_vibrational_relaxation.f90
                                               e_vib_v1_eV, the H2 v = 1
                                               term energy R17 reads
  src/modules/init/parameters.f90, init/species_table.f90  constants
Every coefficient is read from the executable text of the Fortran
definition (comments removed), and the Python code reproduces each
formula line by line.  tests/test_wind_molecular_rates.py compiles the
same definitions, extracted from the source, in a scratch directory and
compares.

Not carried here, and why:
  R12/R15 (H2 + M <-> H + H + M) are neutral reactions: the column leaves
  them to Photochem.  B3 of he_h_cx_rates (He2+ + H) needs He2+, which is
  not a species of the column (not in thermochemistry_0K.txt nor in the
  ion species of codex_ion_kinetics/subset_species.py): refused.  The
  Koskinen et al. (2022) R1/R2 power laws are the wind's coefficients only
  under the opt-in key "Atomic rate set: Koskinen2022", not its default.

Temperatures.  The wind carries one temperature: the electron temperature
of R5-R7, R14, R16 and of the radiative and dielectronic recombination is
the gas temperature, and so it is here.

Radiative recombination of H+ and He+.  The wind's ion balance uses the
case-B coefficient alpha_B = alpha_A - alpha_1 (alphaB_HII_new,
alphaB_HeII_new), alpha_A the Badnell total and alpha_1 the ground capture
of the Milne relation (ground_capture_milne).  The lower column transfers
its recombination photons explicitly (DESIGN B3a) and needs the TOTAL,
which is the wind's alpha_A: the rr_badnell term of those two functions
(and dr_HeII_badnell for He+).  The ground-capture share alpha_1 that B3a
needs for the photon spectrum is ground_capture_milne of the wind; it is
NOT evaluated in this module.  Radiative and dielectronic recombination
stay separate rows (B2 interface: no merging RR with DR).

He+ + H (B2).  he_h_cx_rates returns ONE coefficient, the radiative
channel (published_rate_coefficient case 25, products He + H+ + photon)
plus the non-radiative one (nonradiative_electron_capture_Hep_from_H,
products He + H+), clamped to [0, cx_kc_max].  The two channels have
different products, so they are two rows here, each clamped to the same
band; their sum is the wind's k_Hep_H0 whenever the clamp does not bind
(the test checks the sum against the wind's he_h_cx_rates at 61
temperatures, 100 K - 1e5 K).  The He of B1 is the ground singlet in the
wind; the column's He excited populations stay outside B2 (INTERFACE.txt),
so its neutral He is the ground state.

Reaction order and units.  Every row is two-body (cm^3 s^-1) except
R13, H+ + H2 + M -> H3+ + M, which is carried as a THREE-BODY row: its
coefficient is the cm^6 s^-1 factor of the wind's two-body equivalent
rk_R13_Hp_H2_M(n) = 3.2e-29 n, with no collider density inside it; the
kinetics multiplies it once by n(H+) n(H2) n_M, n_M the total
heavy-particle density of the node, which is what the wind passes
(ntot).  The three-body channel He+ + H2 + M, which the wind omits, is
carried in the column from its published source (not a wind rate):
published_ion_rates.py.  hep_h2_three_body_ratio, the wind's own domain
guard of R17, stays here as a DIAGNOSTIC only.
"""
import math
import re

from pathlib import Path
SRC = str(Path(__file__).resolve().parents[2])
MOL = SRC + '/modules/lower_atmosphere/mol_rates.f90'
COOL = SRC + '/modules/radiation/Cool_coeff.f90'
OXY = SRC + '/modules/lower_atmosphere/oxygen_rates.f90'
H2VIB = SRC + '/modules/lower_atmosphere/h2_vibrational_relaxation.f90'
CX = SRC + '/modules/radiation/charge_exchange.f90'
PARAMS = SRC + '/modules/init/parameters.f90'
SPECIES_TABLE = SRC + '/modules/init/species_table.f90'

SENSITIVITY_FACTORS = (0.5, 2.0)

_NUM = r'[-+]?\d+\.?\d*(?:[dDeE][-+]?\d+)?'


def _f(x):
    return float(x.replace('d', 'e').replace('D', 'e'))


def _code(path):
    """Executable text: comments removed, continuation lines joined."""
    lines = [line.split('!')[0].rstrip() for line in open(path)]
    return re.sub(r'&\s*\n\s*&?', ' ', '\n'.join(lines))


def function_span(path, name):
    """(first line, last line) of the Fortran function `name`, 1-based."""
    lines = open(path).read().splitlines()
    pat = re.compile(r'^\s*(?:(?:elemental|pure)\s+)*(?:double precision|'
                     r'real\*8)\s+function\s+%s\b' % re.escape(name), re.I)
    for i, L in enumerate(lines):
        if pat.search(L):
            for j in range(i, len(lines)):
                if re.match(r'^\s*end\s+function\b', lines[j], re.I):
                    return i + 1, j + 1
    raise KeyError('function %s not found in %s' % (name, path))


def _body(code, name):
    m = re.search(r'function\s+%s\b(.*?)end\s+function' % re.escape(name),
                  code, re.S | re.I)
    if not m:
        raise KeyError('function %s not found' % name)
    return m.group(1)


def _literals(text):
    out = []
    for sign, lit in re.findall(r'([-+]?)\s*(\d+\.\d*[dD][-+]?\d+)', text):
        out.append(-_f(lit) if sign == '-' else _f(lit))
    return out


def _stmt(body, lhs):
    """Floating literals (signed, in source order) of the one statement
    `lhs = ...` of a function body."""
    m = re.search(r'^\s*%s\s*=(.*)$' % re.escape(lhs), body, re.M)
    if not m:
        raise KeyError('statement %s = not found' % lhs)
    return _literals(m.group(1))


def _int_params(code):
    return {m.group(1): int(m.group(2)) for m in re.finditer(
        r'integer,\s*parameter\s*::\s*(\w+)\s*=\s*(\d+)', code)}


def _real_param(code, name):
    m = re.search(r'parameter\s*::[^\n]*?\b%s\s*=\s*(%s)' % (name, _NUM),
                  code, re.I)
    return _f(m.group(1))


def _array(code, name, symbols=None):
    """Values of the array constructor of parameter `name`, symbols
    resolved from `symbols`."""
    m = re.search(r'\b%s\s*\([^)]*\)\s*=\s*(?:reshape\(\s*)?\[(.*?)\]'
                  % re.escape(name), code, re.S)
    out = []
    for tok in m.group(1).split(','):
        tok = tok.strip()
        if re.fullmatch(_NUM, tok):
            out.append(_f(tok))
        else:
            out.append(symbols[tok])
    return out


_M = _code(MOL)
_C = _code(COOL)
_O = _code(OXY)
_X = _code(CX)
_V = _code(H2VIB)
_P = _code(PARAMS)
_S = _code(SPECIES_TABLE)

# ---- global constants -----------------------------------------------------
kb_eV = _real_param(_P, 'kb_eV')
kb_erg = _real_param(_P, 'kb_erg')
hp_erg = _real_param(_P, 'hp_erg')
c_light = _real_param(_P, 'c_light')
e_th_HI = _real_param(_P, 'e_th_HI')
e_th_HeI = _real_param(_P, 'e_th_HeI')
e_th_HeII = _real_param(_P, 'e_th_HeII')

# ---- mol_rates.f90 ------------------------------------------------------
_R5 = _stmt(_body(_M, 'rk_R5_H2p_dr'), 'k')               # a, T0, b
_R6 = _stmt(_body(_M, 'rk_R6_H3p_dr_H2'), 'k')
_R7 = _stmt(_body(_M, 'rk_R7_H3p_dr_3H'), 'k')
_R8 = _stmt(_body(_M, 'rk_R8_H2p_H2'), 'k')
_R9 = _stmt(_body(_M, 'rk_R9_H2p_H'), 'k')
_R10 = _stmt(_body(_M, 'rk_R10_Hp_H2v4'), 'k')            # a, -T_act
_R11 = _stmt(_body(_M, 'rk_R11_H3p_H'), 'k')
_R13 = _stmt(_body(_M, 'rk_R13_Hp_H2_M'), 'k')            # coefficient
_R14 = _stmt(_body(_M, 'rk_R14_H2_edis'), 'k')            # a, T0, b, -T_act
_R16 = _stmt(_body(_M, 'rk_R16_HeHp_dr'), 'k')
_R18 = _stmt(_body(_M, 'rk_R18_HeHp_H2'), 'k')
_R23 = _stmt(_body(_M, 'rk_R23_H2_Hep_cx'), 'k')
_H2P_HE = _stmt(_body(_M, 'rk_H2p_He_HeHp'), 'k')         # a, -T_act
_R17_BODY = _body(_M, 'rk_R17_Hep_H2_diss')
_R17_2B = _stmt(_R17_BODY, 'k_two_body_total')            # a, T0, b
_R17_FLOOR = _stmt(_R17_BODY, 'k_tunnelling')             # [0.0]
_R17_V0 = _stmt(_R17_BODY, 'k')                           # [1.0] of 1 - x
_R17_V1 = _stmt(_R17_BODY, 'f_v1')                        # [1.0] of x (1 - x)
_R17_GUARD = _stmt(_R17_BODY, 'ratio')                    # k3, T0, b, tiny


def _constructor(body, name):
    """Values of the (/ ... /) constructor of the parameter array `name`."""
    m = re.search(r'\b%s\s*\(\s*\w+\s*\)\s*=\s*\(/(.*?)/\)' % re.escape(name),
                  body, re.S)
    if not m:
        raise KeyError('parameter array %s not found' % name)
    return [_f(x) for x in re.findall(_NUM, m.group(1))]


# The De Fazio et al. (2019) Table 4 nodes of H2(v = 1, j = 0) and the v = 1
# term energy, read from the module that owns the H2 ladder (the use
# statement of the Fortran function names it).
_R17_NK = _int_params(_R17_BODY)['n_k1']
_R17_TK = _constructor(_R17_BODY, 't_k1')                 # [K]
_R17_K1 = _constructor(_R17_BODY, 'k1_h2v1')              # [cm^3 s^-1]
if not (len(_R17_TK) == len(_R17_K1) == _R17_NK >= 2):
    raise ValueError('rk_R17_Hep_H2_diss: table sizes %d, %d, n_k1 = %d'
                     % (len(_R17_TK), len(_R17_K1), _R17_NK))
if not re.search(r'^\s*use\s+h2_vibrational_relaxation\s*,\s*only\s*:\s*'
                 r'e_vib_v1_eV\s*$', _R17_BODY, re.M | re.I):
    raise ValueError('rk_R17_Hep_H2_diss no longer reads e_vib_v1_eV of '
                     'h2_vibrational_relaxation')
e_vib_v1_eV = _real_param(_V, 'e_vib_v1_eV')
# The statements reproduced below, whitespace removed: a change of any of
# them refuses here instead of passing as a different rate.
_R17_FORMS = {
    'k_tunnelling': 'max(k_two_body_total-rk_R23_H2_Hep_cx(),0.0d0)',
    'x_v1': 'exp(-e_vib_v1_eV/(kb_eV*T))',
    'f_v1': 'x_v1*(1.0d0-x_v1)',
    'ln_t_k1': 'log(min(max(T,t_k1(1)),t_k1(n_k1)))',
    'w_k1': '(ln_t_k1-log(t_k1(i_k1)))/(log(t_k1(i_k1+1))-log(t_k1(i_k1)))',
    'k_v1': 'k1_h2v1(i_k1)+w_k1*(k1_h2v1(i_k1+1)-k1_h2v1(i_k1))',
    'k': '(1.0d0-x_v1)*k_tunnelling+f_v1*k_v1',
}
for _lhs, _rhs in _R17_FORMS.items():
    _m = re.findall(r'^\s*%s\s*=(.*)$' % re.escape(_lhs), _R17_BODY, re.M)
    if [re.sub(r'\s+', '', x) for x in _m] != [_rhs]:
        raise ValueError('rk_R17_Hep_H2_diss: statement %s = changed: %s'
                         % (_lhs, _m))
if ('i_k1=1dowhile(i_k1.lt.n_k1-1.and.ln_t_k1.gt.log(t_k1(i_k1+1)))'
        'i_k1=i_k1+1enddo') not in re.sub(r'\s+', '', _R17_BODY):
    raise ValueError('rk_R17_Hep_H2_diss: the table search changed')
three_body_warn_ratio = _real_param(_M, 'three_body_warn_ratio')
_R19_BODY = _body(_M, 'rk_R19_HeHp_H')
_m = re.search(r'a\(0:6\)\s*=\s*\(/(.*?)/\)', _R19_BODY, re.S)
_R19_A = [_f(x) for x in re.findall(_NUM, _m.group(1))]
_R19_TLO = _f(re.search(r'\bT_lo\s*=\s*(%s)' % _NUM, _R19_BODY).group(1))
_R19_THI = _f(re.search(r'\bT_hi\s*=\s*(%s)' % _NUM, _R19_BODY).group(1))

# ---- Cool_coeff.f90 -----------------------------------------------------


def _rr_args(fname):
    m = re.search(r'rr_badnell\(\s*T\s*,(.*?)\)', _body(_C, fname), re.S)
    return [_f(x) for x in re.findall(_NUM, m.group(1))]


_RR_HII = _rr_args('alphaB_HII_new')                      # A B T0 T1 C T2
_RR_HEII = _rr_args('alphaB_HeII_new')
_DR_HEII = _stmt(_body(_C, 'dr_HeII_badnell'), 'dr_HeII_badnell')
_m = re.search(r'bad_CI\s*=\s*rec_fit\((.*?\])\s*,\s*(\[.*?\])\s*\)', _C,
               re.S)
_head = [_f(x) for x in re.findall(_NUM, _m.group(1).split('[')[0])]
BAD_CI = dict(rr_A=_head[0], rr_B=_head[1], rr_T0=_head[2], rr_T1=_head[3],
              rr_C=_head[4], rr_T2=_head[5], dr_n=int(_head[6]),
              dr_c=[_f(x) for x in re.findall(_NUM, '[' +
                                              _m.group(1).split('[', 1)[1])],
              dr_e=[_f(x) for x in re.findall(_NUM, _m.group(2))])

# ---- oxygen_rates.f90 ---------------------------------------------------
_D1 = _stmt(_body(_O, 'rk_D1_Hep_CO'), 'k')

# ---- charge_exchange.f90 (he_h_cx_rates, rows B1 and B2) -------------------
_XI = _int_params(_X)
_SI = _int_params(_S)
cx_B1_He0_Hp = _XI['cx_B1_He0_Hp']
cx_B2_Hep_H0 = _XI['cx_B2_Hep_H0']
cx_kc_max = _real_param(_X, 'cx_kc_max')
_SYM = dict(_SI, **_XI)
_SYM.update(e_th_HI=e_th_HI, e_th_HeI=e_th_HeI, e_th_HeII=e_th_HeII)
_DON_EL = [int(v) for v in _array(_X, 'cx_don_el', _SYM)]
_DON_STG = [int(v) for v in _array(_X, 'cx_don_stg', _SYM)]
_ACC_EL = [int(v) for v in _array(_X, 'cx_acc_el', _SYM)]
_ACC_STG = [int(v) for v in _array(_X, 'cx_acc_stg', _SYM)]
_IP = _array(_X, 'cx_ionization_energy', _SYM)            # (12, 0:1)
_Q_E = _array(_X, 'q_level_energy')
_Q_W = [int(v) for v in _array(_X, 'q_level_weight')]
_Q_FIRST = [int(v) for v in _array(_X, 'q_first')]        # (12, 0:2)
_Q_LAST = [int(v) for v in _array(_X, 'q_last')]
_NR_BODY = _body(_X, 'nonradiative_electron_capture_Hep_from_H')
_NR_T = _array(_NR_BODY, 'T_l')
_NR_K = _array(_NR_BODY, 'k_l')
_PRC_BODY = _body(_X, 'published_rate_coefficient')
_TR = _stmt(_PRC_BODY, 'tr')                                 # [300.0]


def _case(n):
    m = re.search(r'case\s*\(\s*%d\s*\)\s*;\s*rk\s*=(.*?)(?=\n\s*case\b)'
                  % n, _PRC_BODY, re.S)
    return re.sub(r'\s+', '', m.group(1))


_CASE_B1 = _case(cx_B1_He0_Hp)
_CASE_B2 = _case(cx_B2_Hep_H0)
if _CASE_B1 != ('nonradiative_electron_capture_Hep_from_H(T)'
                '*detailed_balance_ratio(cx_B2_Hep_H0,T)'):
    raise ValueError('published_rate_coefficient case 24 changed: %s'
                     % _CASE_B1)
_B2_RAD = _literals(_CASE_B2)                                # a, b
if not re.fullmatch(r'%s\*tr\*\*%s' % (r'[\d.dD+-]+', r'[\d.dD+-]+'),
                    _CASE_B2):
    raise ValueError('published_rate_coefficient case 25 changed: %s'
                     % _CASE_B2)


# ---- the formulas, line by line ------------------------------------------

def rk_R5_H2p_dr(Te):
    a, T0, b = _R5
    return a*(T0/Te)**b


def rk_R6_H3p_dr_H2(Te):
    a, T0, b = _R6
    return a*(T0/Te)**b


def rk_R7_H3p_dr_3H(Te):
    a, T0, b = _R7
    return a*(T0/Te)**b


def rk_R8_H2p_H2():
    return _R8[0]


def rk_R9_H2p_H():
    return _R9[0]


def rk_R10_Hp_H2v4(T):
    a, mT = _R10
    return a*math.exp(mT/T)


def rk_R11_H3p_H(T):
    a, mT = _R11
    return a*math.exp(mT/T)


def rk_R13_Hp_H2_M(n):
    """The wind's two-body equivalent [cm^3 s^-1]; n = total
    heavy-particle density [cm^-3], as the wind passes it."""
    return _R13[0]*n


def k3_R13_Hp_H2_M():
    """The three-body coefficient of R13 [cm^6 s^-1], the factor of n in
    the wind's rk_R13_Hp_H2_M: the column's row carries this, and the
    kinetics multiplies it by n(H+) n(H2) n_M once."""
    return _R13[0]


def rk_R14_H2_edis(Te):
    a, T0, b, mT = _R14
    return a*(T0/Te)**b*math.exp(mT/Te)


def rk_R16_HeHp_dr(Te):
    a, T0, b = _R16
    return a*(T0/Te)**b


def rk_R18_HeHp_H2():
    return _R18[0]


def rk_R23_H2_Hep_cx():
    return _R23[0]


def rk_H2p_He_HeHp(T):
    a, mT = _H2P_HE
    return a*math.exp(mT/T)


def rk_R17_Hep_H2_diss(T):
    """The rate of the wind's rk_R17_Hep_H2_diss (the optional n_M of the
    wind changes no rate; see hep_h2_three_body_ratio):
        k = (1 - x) max(k2 - k(R23), 0) + x (1 - x) k_v1,
        x = exp(-e_vib_v1_eV/(k_B T)),
    k2 = 1.1e-13 (300/T)^0.24 the measured two-body total of H2(v = 0)
    (Boehringer & Arnold 1986), k_v1 the computed H2(v = 1, j = 0) rate of
    De Fazio et al. (2019) Table 4, linear in ln T between its nodes and
    held at the end values outside 50-2000 K."""
    a, T0, b = _R17_2B
    k_two_body_total = a*(T0/T)**b
    k_tunnelling = max(k_two_body_total - rk_R23_H2_Hep_cx(), _R17_FLOOR[0])
    x_v1 = math.exp(-e_vib_v1_eV/(kb_eV*T))
    f_v1 = x_v1*(_R17_V1[0] - x_v1)
    ln_t_k1 = math.log(min(max(T, _R17_TK[0]), _R17_TK[_R17_NK - 1]))
    i = 0                                           # Fortran i_k1 = i + 1
    while i < _R17_NK - 2 and ln_t_k1 > math.log(_R17_TK[i + 1]):
        i = i + 1
    w_k1 = ((ln_t_k1 - math.log(_R17_TK[i]))
            / (math.log(_R17_TK[i + 1]) - math.log(_R17_TK[i])))
    k_v1 = _R17_K1[i] + w_k1*(_R17_K1[i + 1] - _R17_K1[i])
    return (_R17_V0[0] - x_v1)*k_tunnelling + f_v1*k_v1


def check_temperature_and_density(T, n_M=None):
    """Raise ValueError unless T is finite and > 0 and n_M (when given) is
    finite and >= 0 (comparisons written so that NaN fails them)."""
    if not (isinstance(T, (int, float)) and math.isfinite(T) and T > 0.0):
        raise ValueError('T = %r K is not a finite positive temperature' % T)
    if n_M is not None and not (isinstance(n_M, (int, float))
                                and math.isfinite(n_M) and n_M >= 0.0):
        raise ValueError('n_M = %r cm^-3 is not a finite non-negative '
                         'density' % n_M)


def hep_h2_three_body_ratio(T, n_M):
    """DIAGNOSTIC: k3 n_M / k(R17) of the wind's domain guard of R17 (the
    wind warns above three_body_warn_ratio).  n_M: total heavy-particle
    density [cm^-3] of the node.  Validates its inputs and its result."""
    check_temperature_and_density(T, n_M)
    k3, T0, b, tiny = _R17_GUARD
    r = k3*(T0/T)**b*n_M/max(rk_R17_Hep_H2_diss(T), tiny)
    if not (math.isfinite(r) and r >= 0.0):
        raise ValueError('three-body ratio %r is not finite' % r)
    return r


def rk_R19_HeHp_H(T):
    x = math.log10(min(max(T, _R19_TLO), _R19_THI))
    k = _R19_A[6]
    for i in range(5, -1, -1):
        k = k*x + _R19_A[i]
    return k


def rr_badnell(T, A, B, T0, T1, Cc, T2):
    bp = B + Cc*math.exp(-T2/T)
    tt = math.sqrt(T/T0)
    return A/(tt*(1.0 + tt)**(1.0 - bp)*(1.0 + math.sqrt(T/T1))**(1.0 + bp))


def rr_HII_badnell(T):
    """H+ + e -> H + photon, total radiative recombination (alpha_A) of
    the wind: the rr_badnell term of alphaB_HII_new."""
    return rr_badnell(T, *_RR_HII)


def rr_HeII_badnell(T):
    """He+ + e -> He + photon, radiative part of the wind's alpha_A: the
    rr_badnell term of alphaB_HeII_new."""
    return rr_badnell(T, *_RR_HEII)


def dr_HeII_badnell(T):
    p, c1, e1, c2, e2, c3, e3 = _DR_HEII
    return T**p*(c1*math.exp(e1/T) + c2*math.exp(e2/T) + c3*math.exp(e3/T))


def alpha_rr_metal_CI(T):
    """alpha_rr_metal('CI', T): C+ + e -> C + photon, radiative."""
    f = BAD_CI
    if T <= 0.0:
        return 0.0
    sT0 = math.sqrt(T/f['rr_T0'])
    sT1 = math.sqrt(T/f['rr_T1'])
    b = f['rr_B'] + f['rr_C']*math.exp(-f['rr_T2']/T)
    return f['rr_A']/(sT0*(1.0 + sT0)**(1.0 - b)*(1.0 + sT1)**(1.0 + b))


def alpha_dr_metal_CI(T):
    """alpha_dr_metal('CI', T): C+ + e -> C (dielectronic)."""
    f = BAD_CI
    if T <= 0.0 or f['dr_n'] <= 0:
        return 0.0
    acc = 0.0
    for i in range(f['dr_n']):
        acc = acc + f['dr_c'][i]*math.exp(-f['dr_e'][i]/T)
    return T**(-1.5)*acc


def rk_D1_Hep_CO():
    return _D1[0]


def nonradiative_electron_capture_Hep_from_H(T):
    """He+(1s) + H(1s) -> He(1^1S) + H+ [cm^3 s^-1] (charge_exchange)."""
    n_l = len(_NR_T)
    if T <= 0.0:
        return 0.0
    Tc = min(T, _NR_T[n_l - 1])
    x = 1.0/Tc
    i = 1
    while i < n_l - 1 and Tc > _NR_T[i]:        # Fortran T_l(i+1)
        i = i + 1
    T_i, T_ip = _NR_T[i - 1], _NR_T[i]
    w = (x - 1.0/T_i)/(1.0/T_ip - 1.0/T_i)
    lnk = math.log(_NR_K[i - 1]) + w*(math.log(_NR_K[i])
                                      - math.log(_NR_K[i - 1]))
    return math.exp(max(lnk, -700.0))


def internal_partition_function(el, stg, T):
    hc_over_k = hp_erg*c_light/kb_erg
    idx = (el - 1) + 12*stg
    first, last = _Q_FIRST[idx], _Q_LAST[idx]
    if first == 0:
        raise ValueError('no partition function for element %d stage %d'
                         % (el, stg))
    q = 0.0
    for i in range(first, last + 1):
        q = q + float(_Q_W[i - 1])*math.exp(-hc_over_k*_Q_E[i - 1]/T)
    return q


def detailed_balance_ratio(f, T):
    xe, xs = _DON_EL[f - 1], _DON_STG[f - 1]
    ye, yt = _ACC_EL[f - 1], _ACC_STG[f - 1] - 1
    dE = _IP[(ye - 1) + 12*yt] - _IP[(xe - 1) + 12*xs]
    return (internal_partition_function(xe, xs, T)
            * internal_partition_function(ye, yt + 1, T)
            / (internal_partition_function(xe, xs + 1, T)
               * internal_partition_function(ye, yt, T))
            * math.exp(-dE/(kb_eV*T)))


def _clamp(k):
    return min(max(k, 0.0), cx_kc_max)


def cx_B1_He0_Hp(T):
    """He + H+ -> He+ + H: k_He0_Hp of he_h_cx_rates."""
    return _clamp(nonradiative_electron_capture_Hep_from_H(T)
                  * detailed_balance_ratio(cx_B2_Hep_H0, T))


def cx_B2_Hep_H0_radiative(T):
    """He+ + H -> He + H+ + photon: case 25 of published_rate_coefficient
    (Stancil, Lepp & Dalgarno 1998), the radiative part of k_Hep_H0."""
    a, b = _B2_RAD
    tr = T/_TR[0]
    return _clamp(a*tr**b)


def cx_B2_Hep_H0_nonradiative(T):
    """He+ + H -> He + H+: the non-radiative part of k_Hep_H0."""
    return _clamp(nonradiative_electron_capture_Hep_from_H(T))


# ---- the rows ---------------------------------------------------------------
# reactants/products as the WIND defines them (wind 'e' -> 'e-', 'hv' ->
# 'Photon'; 'M' a third body, not a species); `quote` is text at the
# Fortran definition that states the reaction (checked present in the
# source by the generator).
# `range` (Tmin, Tmax) K, either bound None when not stated: the interval
# over which the source states the EXPRESSION valid (a fit's range, not the
# span of the data behind it); range_status and edge_value read this
# meaning. `range_note` says where the range comes from: the Fortran
# source, or the published source read for it (2026-11-18), or why none is
# recorded, and the span of the measurements where it differs.

def _row(fid, path, fname, fn, args, reac, prod, quote, rng, range_note,
         replaces, ref):
    order = len([x for x in reac if x != 'M']) + (1 if 'M' in reac else 0)
    return dict(id=fid, path=path, function=fname, fn=fn, args=args,
                reactants=reac, products=prod, quote=quote, range=rng,
                range_note=range_note, replaces=replaces, ref=ref,
                order=order,
                units={2: 'cm^3 s^-1', 3: 'cm^6 s^-1'}[order])


_RR_NOTE = ('Badnell 2006, ApJS 167, 334 (read), Sect. 2.3: fits accurate '
            'to 5% for singly ionized over (10-1e7) z^2 K, z = 1 here')
_DR_NOTE = ('Badnell DR database page (references/badnell_dr/index.html, '
            'read): tabulated temperatures (10-1e7) z^2 K, z = 1 here; the '
            'published DR paper behind the fit not read')

ROWS = [
    _row('wind:Cool_coeff:rr_badnell@alphaB_HII_new', COOL, 'alphaB_HII_new',
         rr_HII_badnell, 'T', ['H+', 'e-'], ['H', 'Photon'],
         'Badnell radiative recombination fit', (10.0, 1.0e7), _RR_NOTE,
         [7644], 'Badnell (2006; 2023 update), the alpha_A term of the '
         'wind\'s case-B alphaB_HII_new'),
    _row('wind:Cool_coeff:rr_badnell@alphaB_HeII_new', COOL,
         'alphaB_HeII_new', rr_HeII_badnell, 'T', ['He+', 'e-'],
         ['He', 'Photon'], 'Badnell radiative recombination fit',
         (10.0, 1.0e7), _RR_NOTE, [7645],
         'Badnell (2006; 2023 update), the RR term of alphaB_HeII_new'),
    _row('wind:Cool_coeff:dr_HeII_badnell', COOL, 'dr_HeII_badnell',
         dr_HeII_badnell, 'T', ['He+', 'e-'], ['He', 'Photon'],
         'Badnell dielectronic recombination He II -> He I', (10.0, 1.0e7),
         _DR_NOTE, [7645], 'Badnell adf09, the DR term of alphaB_HeII_new'),
    _row('wind:Cool_coeff:alpha_rr_metal(CI)', COOL, 'alpha_rr_metal',
         alpha_rr_metal_CI, 'T', ['C+', 'e-'], ['C', 'Photon'],
         'bad_CI is the rate for', (10.0, 1.0e7), _RR_NOTE, [7641],
         'Badnell (2006) RR fit bad_CI'),
    _row('wind:Cool_coeff:alpha_dr_metal(CI)', COOL, 'alpha_dr_metal',
         alpha_dr_metal_CI, 'T', ['C+', 'e-'], ['C', 'Photon'],
         'Dielectronic recombination only', (10.0, 1.0e7), _DR_NOTE,
         [7641], 'Badnell adf09 DR fit bad_CI'),
    _row('wind:mol_rates:rk_R5_H2p_dr', MOL, 'rk_R5_H2p_dr', rk_R5_H2p_dr,
         'T', ['H2+', 'e-'], ['H', 'H'], 'R5: H2+ + e -> H + H', None,
         'Auerbach et al. 1977, pp. 3797, 3816-3817, Figs. 9-10: '
         'merged-beam measurement 0.01-4 eV overall; above 0.01 eV the '
         'H2+ cross sections have an approximate E^-0.87 slope. No stated '
         'temperature range or exact thermal fit; see reader note.', [7371],
         'Auerbach et al. 1977 (Koskinen et al. 2022 Table 1 R5)'),
    _row('wind:mol_rates:rk_R6_H3p_dr_H2', MOL, 'rk_R6_H3p_dr_H2',
         rk_R6_H3p_dr_H2, 'T', ['H3+', 'e-'], ['H2', 'H'],
         'H3+ + e -> H2 + H', None,
         'Sundstrom et al. 1994 p. 786, Fig. 1 and Eq. (2): storage-ring '
         'fit at roughly 1e-4-0.1 eV; their Maxwell average gives T^-0.65. '
         'Datz et al. 1995 pp. 896, 898-899, Fig. 3: branching measured '
         'at 0.001-20 eV. Yelle 2004 Table 1 carries that exponent. Wind '
         'normalization and branching use Larsson et al. 2008 p. 149. '
         'No measured thermal fit interval.', [],
         'Larsson, McCall & Orel 2008 total x branching 0.30'),
    _row('wind:mol_rates:rk_R7_H3p_dr_3H', MOL, 'rk_R7_H3p_dr_3H',
         rk_R7_H3p_dr_3H, 'T', ['H3+', 'e-'], ['H', 'H', 'H'],
         'H3+ + e -> H + H + H', None, 'as R6', [],
         'Larsson, McCall & Orel 2008 total x branching 0.70'),
    _row('wind:mol_rates:rk_R8_H2p_H2', MOL, 'rk_R8_H2p_H2', rk_R8_H2p_H2,
         None, ['H2+', 'H2'], ['H3+', 'H'], 'R8: H2+ + H2 -> H3+ + H', None,
         'Theard & Huntress 1974 pp. 2843-2844, Sec. IV.A, Table II: '
         'thermal ICR measurement (2.08 +/- 0.03)e-9; wind 2.0e-9. '
         'No stated temperature interval.', [1068], 'Theard & Huntress 1974'),
    _row('wind:mol_rates:rk_R9_H2p_H', MOL, 'rk_R9_H2p_H', rk_R9_H2p_H,
         None, ['H2+', 'H'], ['H+', 'H2'], 'R9: H2+ + H -> H+ + H2', None,
         'Karpas, Anicich & Huntress 1979 pp. 2877, 2879, reaction (3): '
         'near-thermal ICR measurement (6.4 +/- 1.2)e-10; wind uses the '
         'central value. No stated temperature interval.', [], 'Karpas et al. 1979'),
    _row('wind:mol_rates:rk_R10_Hp_H2v4', MOL, 'rk_R10_Hp_H2v4',
         rk_R10_Hp_H2v4, 'T', ['H+', 'H2'], ['H2+', 'H'],
         'R10: H+ + H2(v>=4) -> H2+ + H', None,
         'Yelle 2004 Table 1 R9 (read): "Estimated", no range; the wind '
         'applies it to the total H2 density, the v >= 4 population being '
         'in the exp(-21900/T)', [], 'Yelle 2004 (estimate)'),
    _row('wind:mol_rates:rk_R11_H3p_H', MOL, 'rk_R11_H3p_H', rk_R11_H3p_H,
         'T', ['H3+', 'H'], ['H2+', 'H2'], 'R11: H3+ + H -> H2+ + H2', None,
         'Harada et al. 2010 pp. 1570-1573, Secs. 2, 2.5-2.7; KIDA '
         'erratum-era osu_2012_ht_fmt row 4505 matches the wind exactly. '
         'Network scope up to 800 K, no R11-specific temperature interval '
         'or experimental validation stated.', [], 'Harada et al. 2010'),
    _row('wind:mol_rates:rk_R13_Hp_H2_M', MOL, 'rk_R13_Hp_H2_M',
         k3_R13_Hp_H2_M, None, ['H+', 'H2', 'M'], ['H3+', 'M'],
         'R13: H+ + H2 + M -> H3+ + M', None,
         'Miller et al. 1968 pp. 115, 120-122: room-temperature H2 drift '
         'tube, 0.1-0.6 Torr, thermal E/N < 28e-17 V cm^2. Measured '
         '(3.2 +/- 0.3)e-29 for an H2 collider. Predictions at 77 and '
         '500 K are different values, with no validity interval for the '
         'wind constant or other colliders.', [],
         'Miller et al. 1968; three-body, M = total heavy-particle '
         'density (the wind\'s ntot)'),
    _row('wind:mol_rates:rk_R14_H2_edis', MOL, 'rk_R14_H2_edis',
         rk_R14_H2_edis, 'T', ['H2', 'e-'], ['H', 'H', 'e-'],
         'R14: H2 + e -> H + H + e', (None, 1.5e4),
         'Stibbe & Tennyson 1999, ApJ 513, L147 (read): the LTE rate '
         '2.416e-4 T^-0.912 exp(-55800/T) of their Table 1 (the wind\'s '
         'form, 1.33e-6 (300/T)^0.91), "temperatures under consideration '
         'here (up to 15,000 K)"; the LTE parameterization is stated '
         'accurate below T(min) = 3400 K; no lower bound', [],
         'Stibbe & Tennyson 1999'),
    _row('wind:mol_rates:rk_R16_HeHp_dr', MOL, 'rk_R16_HeHp_dr',
         rk_R16_HeHp_dr, 'T', ['HeH+', 'e-'], ['He', 'H'],
         'R16: HeH+ + e -> He + H', None,
         'Yousif & Mitchell 1989 pp. 4319-4320, Fig. 2: merged-beam '
         'recombination points about 0.01-0.34 eV (read from plot); '
         'estimated 1e-8 at 300 K matches the wind normalization. '
         'No T^-0.6 fit or thermal validity interval in the paper. '
         'The stated 220-440 K refers to the resonance, not the fit.', [7374],
         'Yousif & Mitchell 1989'),
    _row('wind:mol_rates:rk_R17_Hep_H2_diss', MOL, 'rk_R17_Hep_H2_diss',
         rk_R17_Hep_H2_diss, 'T', ['He+', 'H2'], ['H+', 'H', 'He'],
         'R17: He+ + H2 -> H+ + H + He', (80.0, 408.0),
         'Fortran source: the H2(v = 0) term is the power law of the '
         'two-body total, fitted over ~80-408 K within the 18-408 K '
         'experiment (Boehringer & Arnold 1986, read; 78-330 K Johnsen et '
         'al. 1980); below ~80 K the measured rate stops rising and the '
         'law sits at the measured upper limit (2.1e-13 at 18 K); above '
         '408 K it is carried with its own exponent and lies below the '
         'Johnsen Fig. 3 points by factors 1.4-3.6 over 400-700 K. The '
         'stated range is the fit range; the wind value is used at every '
         'T; the '
         'H2(v = 1) term is computed (De Fazio et al. 2019 Table 4, '
         '50-2000 K) and held outside its table; LTE vibrational '
         'populations assumed',
         [1342],
         'Boehringer & Arnold 1986 two-body total less R23 on H2(v = 0), '
         'plus De Fazio et al. 2019 H2(v = 1, j = 0)'),
    _row('wind:mol_rates:rk_R18_HeHp_H2', MOL, 'rk_R18_HeHp_H2',
         rk_R18_HeHp_H2, None, ['HeH+', 'H2'], ['H3+', 'He'],
         'R18: HeH+ + H2 -> H3+ + He', None,
         'Bohme et al. 1980 p. 4978 Sec. III.A, Table II: room-temperature '
         'SIFT measurement (1.5 +/- 0.3)e-9 with thermalized HeH+; wind '
         'uses the central value. No stated temperature interval.', [1096],
         'Bohme et al. 1980'),
    _row('wind:mol_rates:rk_R19_HeHp_H', MOL, 'rk_R19_HeHp_H',
         rk_R19_HeHp_H, 'T', ['HeH+', 'H'], ['H2+', 'He'],
         'R19: HeH+ + H -> H2+ + He', (_R19_TLO, _R19_THI),
         'Fortran source: "T is held to the authors\' 10-15000 K" (the '
         'wind function itself holds T there)', [1095],
         'Esposito, Coppola & De Fazio 2015'),
    _row('wind:mol_rates:rk_R23_H2_Hep_cx', MOL, 'rk_R23_H2_Hep_cx',
         rk_R23_H2_Hep_cx, None, ['H2', 'He+'], ['H2+', 'He', 'Photon'],
         'R23: H2 + He+ -> H2+ + He + hv', (15.0, 320.0),
         'Fortran source: Schauer et al. 1989 (read) 7.5e-15 to 1.1e-14 '
         'over 15-40 K, upper limit 1.0e-14 over 70-320 K (Johnsen et al. '
         '1980); constant', [6219], 'Barlow 1984'),
    _row('wind:mol_rates:rk_H2p_He_HeHp', MOL, 'rk_H2p_He_HeHp',
         rk_H2p_He_HeHp, 'T', ['H2+', 'He'], ['HeH+', 'H'],
         'H2+ + He -> HeH+ + H', None,
         'Black 1978, ApJ 222, 125 (read): k12 = 3e-10 exp(-6717/T) from '
         'the Chupka et al. cross sections for a thermal H2+ vibrational '
         'distribution, no numeric range', [], 'Black 1978'),
    _row('wind:charge_exchange:he_h_cx_rates(B1)', CX,
         'published_rate_coefficient', cx_B1_He0_Hp, 'T',
         ['He', 'H+'], ['He+', 'H'], 'B1: He0 + H+ -> He+ + H0',
         (300.0, 1.0e5),
         'Fortran source: Maxwellian table 300-1e5 K from Loreau, '
         'Ryabchenko & Vaeck 2014, first chord continued below 300 K, the '
         '1e5 K value held above; B1 its detailed-balance reverse', [],
         'Loreau et al. 2014 by detailed balance'),
    _row('wind:charge_exchange:he_h_cx_rates(B2,radiative)', CX,
         'published_rate_coefficient', cx_B2_Hep_H0_radiative, 'T',
         ['He+', 'H'], ['He', 'H+', 'Photon'],
         'B2  He+ + H -> He + H+ + photon      RADIATIVE charge transfer',
         (1.0, 1000.0),
         'Fortran source: "PUBLISHED RANGE 1 - 1000 K" (Stancil et al. 1998'
         ' fit to Zygelman et al. 1989)', [],
         'Stancil, Lepp & Dalgarno 1998'),
    _row('wind:charge_exchange:he_h_cx_rates(B2,nonradiative)', CX,
         'nonradiative_electron_capture_Hep_from_H',
         cx_B2_Hep_H0_nonradiative, 'T', ['He+', 'H'], ['He', 'H+'],
         'He+(1s) + H(1s) -> He(1s^2 1S) + H+ + 10.989 eV', (300.0, 1.0e5),
         'Fortran source: Maxwellian table 300-1e5 K (Loreau et al. 2014), '
         'first chord continued below 300 K, held above 1e5 K', [],
         'Loreau, Ryabchenko & Vaeck 2014'),
    _row('wind:oxygen_rates:rk_D1_Hep_CO', OXY, 'rk_D1_Hep_CO', rk_D1_Hep_CO,
         None, ['He+', 'CO'], ['C+', 'O', 'He'], 'He+ + CO  ->  C+ + O + He',
         (10.0, 41000.0),
         'Fortran source: UMIST RATE22 entry 4068, stated range '
         '10-41000 K (upper bound a file default); constant', [1335],
         'UMIST RATE22 4068 (Millar et al. 2024)'),
]

# B3 of he_h_cx_rates: refused (He2+ is not a species of the column).
REFUSED = [
    ('wind:charge_exchange:he_h_cx_rates(B3)', 'He2+ + H -> He+ + H+ + '
     'Photon', 'He2+ is not in thermochemistry_0K.txt nor in the column\'s '
     'ion species'),
    ('wind:mol_rates:rk_R12_H2_thdis, rk_R15_3body_H2', 'H2 + M <-> H + H '
     '+ M', 'neutral reactions: left to Photochem'),
]

BY_ID = {r['id']: r for r in ROWS}


def _call(r, T):
    return r['fn'](T) if r['args'] == 'T' else r['fn']()


def range_status(row_id, T):
    r = BY_ID[row_id]
    if r['range'] is None:
        return 'range not stated'
    lo, hi = r['range']
    if (lo is not None and T < lo) or (hi is not None and T > hi):
        return 'outside stated range'
    return 'inside'


def rate_coefficient(row_id, T):
    """(k, status) of a row at gas temperature T: the wind's value at T,
    at every T, with no clamp added to the wind function (adopted).
    k in the row's units (cm^3 s^-1, or cm^6 s^-1 for the
    order-3 row R13).  status 'inside', 'outside stated range' (to be
    recorded by the caller) or 'range not stated'."""
    check_temperature_and_density(T)
    k = _call(BY_ID[row_id], T)
    if not (math.isfinite(k) and k >= 0.0):
        raise ValueError('%s: rate %r at T = %g K is not finite and '
                         'non-negative' % (row_id, k, T))
    return k, range_status(row_id, T)


def edge_value(row_id, T):
    """SENSITIVITY CASE, not the adopted value: the value at the nearer
    edge of the stated range (equal to the adopted value inside it or when
    no range is stated)."""
    r = BY_ID[row_id]
    Tu = T
    if r['range'] is not None:
        lo, hi = r['range']
        if lo is not None:
            Tu = max(Tu, lo)
        if hi is not None:
            Tu = min(Tu, hi)
    check_temperature_and_density(T)
    return _call(r, Tu)
