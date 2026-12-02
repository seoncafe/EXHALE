"""Rate fits of the Garcia Munoz (2025, A&A 698, A199) helium network,
read from the published network file
references/garcia_munoz_2025_network/SI_networkfile.txt (Zenodo 15453858),
adopted as follows:

 He(2^1S) + H (file lines 200, 201, label 'movre94', Movre et al. 1994):
   -> He + H+ + e   (Penning)        a = 2.95018e-9
   -> HeH+ + e      (associative)    a = 3.27798e-10
   both b = -1.00318e-2, c = -97.1542; the paper's Table A.5 gives their
   sum, 2.54e-9, 2.89e-9, 2.95e-9, 2.96e-9 at 500, 2000, 5000, 1e4 K.
 He+ + e -> He(i) effective case-B recombination (lines 41-45, label
   'norad'; NORAD direct captures plus the cascades of the states above
   n = 2, line opacity preventing decay to the ground; Table A.2 gives
   1^1S 6.76e-13, 2^3S 3.87e-13, 2^1S 1.35e-13, 2^3P 1.46e-12, 2^1P
   4.49e-13 at 500 K).

Rate form (the header of the file, with the correction recorded in the
references README: its exp(c) is exp(c/T), the only reading that
reproduces the paper's tables):
   k = a T^b exp(c/T) exp(d0 + d1 lnT + d2 (lnT)^2 + d3 (lnT)^3).
The fits were made over 100-30000 K (paper, Sect. 2); outside it the value
at the nearer edge is used (the user's edge rule), flagged by the caller.
Each row is located by its file line AND checked against its species and
label, so a changed file refuses.
"""

from pathlib import Path
import math

NETWORK = str(Path(__file__).resolve().parent / 'data/references/garcia_munoz_2025_network/SI_networkfile.txt')
FIT_RANGE_K = (100.0, 30000.0)

ROWS = {
    'He21S_H_penning': (200, ('he_2_1s', 'h_01'),
                        ('he_1_1s', 'hp', 'em'), 'movre94'),
    'He21S_H_associative': (201, ('he_2_1s', 'h_01'), ('hehp', 'em'),
                            'movre94'),
    'rec_1_1S': (41, ('hep_1_2s', 'em'), ('he_1_1s',), 'norad'),
    'rec_2_3S': (42, ('hep_1_2s', 'em'), ('he_2_3s',), 'norad'),
    'rec_2_1S': (43, ('hep_1_2s', 'em'), ('he_2_1s',), 'norad'),
    'rec_2_3P': (44, ('hep_1_2s', 'em'), ('he_2_3p',), 'norad'),
    'rec_2_1P': (45, ('hep_1_2s', 'em'), ('he_2_1p',), 'norad'),
}

_COEF = None


def _parse():
    global _COEF
    if _COEF is not None:
        return _COEF
    lines = open(NETWORK).read().splitlines()
    out = {}
    for name, (ln, lhs, rhs, label) in ROWS.items():
        f = lines[ln - 1].replace("'", ' ').split()
        species = [x for x in f if not x.replace('.', '').replace(
            'E', '').replace('e', '').replace('+', '').replace(
            '-', '').isdigit() and not x.startswith('-')]
        if f[0] != 'Y' or label not in f or not all(s in species
                                                     for s in lhs + rhs):
            raise ValueError('network file line %d is not %s' % (ln, name))
        out[name] = tuple(float(x) for x in f[-8:-1])
    _COEF = out
    return out


def rate(name, T):
    """(k [cm^3 s^-1], used_edge) of a row at T; the edge value outside
    the 100-30000 K fit range."""
    if isinstance(T, bool) or not (math.isfinite(T) and T > 0.0):
        raise ValueError('temperature %r not finite and positive' % (T,))
    a, b, c, d0, d1, d2, d3 = _parse()[name]
    lo, hi = FIT_RANGE_K
    Tu = min(max(float(T), lo), hi)
    l = math.log(Tu)
    k = a*Tu**b*math.exp(c/Tu)*math.exp(d0 + d1*l + d2*l*l + d3*l**3)
    return k, Tu != T


def singlet_split(T):
    """{'2^1S': f, '2^1P': 1 - f}: the share of the excited-singlet
    recombinations ending in each level, from the effective case-B
    coefficients (lines 43, 45)."""
    s, _ = rate('rec_2_1S', T)
    p, _ = rate('rec_2_1P', T)
    return {'2^1S': s/(s + p), '2^1P': p/(s + p)}
