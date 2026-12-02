"""Photoionization cross sections of He(2^1S) and He(2^1P): NORAD-Atomic-
Data He I (Nahar 2010, New Astronomy 15, 417; published version in
references/Nahar_2010NewAstro_15_417.pdf), file he1.px.ls.txt of
references/NORAD_HeI_Nahar2010/ (adopted).
Method (Nahar 2010, Sect. 2-3): unified R-matrix close-coupling with 10
core states of He II (Table 1, n = 2, 3, 4), resonances delineated up to
the n = 4 core threshold, cross sections at higher photoelectron energies
extrapolated (Sect. 3).  Sect. 4.1 and Table 2: the calculated LS
energies agree with NIST "mostly in less than 1%, except for the ground
1s2 (1S) state ... 1.85% and for 1s2s(1S) state has 1% differences"
(1s2s 1S: 0.28900 Ry calculated, 0.29191 Ry NIST; 1s2p 1P: 0.24697 and
0.24764 Ry).  Sect. 4.2 and Fig. 2: the cross sections of 1s2s(1S) and
1s2p(1P) are shown; they "agree very well with those by Fernley et al.
(1987) available at ... TOPbase", the main difference being the n = 4
resonance complex Fernley et al. did not include.

The file gives, for each LS state, the photon energy [Ry] and the total
cross section [Mb] from the state's CALCULATED threshold (its binding
energy BE).  The energy axis is shifted so that the threshold equals the
NIST binding energy (user decision): E = E_NORAD + (BE_NIST - BE_NORAD),
the cross sections unchanged; BE_NIST = I(He I) - E(level), I = 24.587389
eV and the level energies of the NIST ASD (helium_level_rates.E_LEVEL).
The shifts: 2^1S +0.0396 eV (3.9321 -> 3.9716), 2^1P +0.0092 eV
(3.3601 -> 3.3694) (printed by tests).
Between the points: linear interpolation in energy (the method Hummer &
Storey 1998 used for their own R-matrix data); below the threshold 0;
above the last tabulated energy the evaluation refuses (no silent zero).

States in the file (2S+1, L, parity, position): 2^1S (1 0 0 2), 2^1P
(1 1 1 1), and for comparisons 2^3S (3 0 0 1), 1^1S (1 0 0 1).
"""

from pathlib import Path
import math
import os

import numpy as np

from . import helium_level_rates as hl

FILE = str(Path(__file__).resolve().parent / 'data/references/NORAD_HeI_Nahar2010/he1.px.ls.txt')
RY_EV = 13.605693122994      # Rydberg energy [eV] (CODATA 2018)
I_HE_NIST = 24.587389        # He I ionization energy [eV] (NIST ASD)
STATE = {'2^1S': ('1', '0', '0', '2'), '2^1P': ('1', '1', '1', '1'),
         '2^3S': ('3', '0', '0', '1'), '1^1S': ('1', '0', '0', '1')}
_CACHE = {}


def table(level):
    """dict(E [eV, shifted], sigma [cm^2], BE_norad, BE_nist, shift)."""
    if level in _CACHE:
        return _CACHE[level]
    L = open(FILE).read().splitlines()
    key = list(STATE[level])
    for i, l in enumerate(L):
        if l.split() == key:
            n = int(L[i + 1].split()[1])
            be = float(L[i + 2].split()[0])
            d = np.array([[float(x) for x in s.split()]
                          for s in L[i + 3:i + 3 + n]])
            break
    else:
        raise KeyError('state %s not in %s' % (level, FILE))
    be_n = be*RY_EV
    be_t = I_HE_NIST - (0.0 if level == '1^1S' else hl.E_LEVEL[level])
    E = d[:, 0]*RY_EV + (be_t - be_n)
    out = dict(E=E, sigma=d[:, 1]*1e-18, BE_norad=be_n, BE_nist=be_t,
               shift=be_t - be_n)
    _CACHE[level] = out
    return out


def sigma(level, E):
    """Cross section [cm^2] of the level at photon energy E [eV]."""
    if isinstance(E, bool) or not (math.isfinite(E) and E > 0.0):
        raise ValueError('photon energy %r not finite and positive' % (E,))
    t = table(level)
    if E < t['BE_nist']:
        return 0.0
    if E > t['E'][-1]:
        raise ValueError('photon energy %.1f eV above the NORAD table of'
                         ' He(%s) (%.1f eV)' % (E, level, t['E'][-1]))
    return float(np.interp(E, t['E'], t['sigma']))


def cross_section_function(level):
    return lambda E: sigma(level, E)
