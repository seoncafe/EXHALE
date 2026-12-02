"""Ion reactions of the lower column taken from a published source and not
from the wind (the wind does not carry them).

He+ + H2 + M, the three-body channel of the He+ + H2 reaction
----------------------------------------------------------------
Source: Boehringer, H. & Arnold, F. 1986, J. Chem. Phys. 84, 1459, read
from the published pages (references/Bohringer_1986JCP_84_1459.pdf).
  * p. 1459, the reaction and its channels as THAT paper defines them:
        He+ + H2 -> H2+ + He        Delta H = -9.2 eV   (1a)
                 -> H+ + H + He     Delta H = -6.5 eV   (1b)
                 -> HeH+ + H        Delta H = -8.3 eV   (1c)
    (the scanned text reads "He+ + H2~Ht + He ... (la)", "~H++H+He ...
    (lb)", "~HeH+ +H ... (lc)"); abstract: "studied in the temperature
    range from 18 to 408 K".
  * p. 1461: "k3 = 1.6 X 10^-30 (100/T)^1.27 (+/-0.4) cm6 s-1", the
    third-order coefficient of "He+ + 2H2 -> products" (Fig. 3 caption),
    measured in pure H2 (the third body of the measurement is H2).
  * p. 1460, the branching: "If we exclude the production of HeH+ at
    thermal energy for theoretical reasons we can only make the
    qualitative statement that the reaction channels (1a) and (1b) both
    exist for thermal He+ primary ions."  The branching is UNDETERMINED.
  * Johnsen, Chen & Biondi (1980, J. Chem. Phys. 72, 3085, Table I, read)
    give K = 4.4e-31 at 330 K and 1.8e-30 at 78 K; this fit gives 3.5e-31
    and 2.2e-30.

Adopted:
  * rate law by mass action only, as for R13: rate = k3 n(He+) n(H2) n_M,
    the coefficient carrying no density; n_M is the total heavy-particle
    density of the node, as for R13 and as the wind's own R17 guard
    counts it.  The measured third body is H2; counting every heavy
    particle at the H2 efficiency is an ASSUMPTION for He and H colliders
    (sensitivity case: n_M = n(H2)).
  * products split equally between (1a) and (1b): two order-3 rows, each
    0.5 k3.  Sensitivity cases: 100% (1a) and 100% (1b)
    (BRANCHING_CASES, as rate scale factors on the two row ids).
  * temperature: outside 18-408 K the value at the nearer edge (the
    user's rule for non-wind rates), stated by the status, with 0.5x and
    2x sensitivity cases (SENSITIVITY_FACTORS); the exponent carries
    +/-0.4 (EXPONENT_UNCERTAINTY; k3_He_H2_M(T, exponent=...)).
"""

from pathlib import Path
import math

SOURCE_PDF = str(Path(__file__).resolve().parent / 'data/references/Bohringer_1986JCP_84_1459.pdf')
K3_REF = 1.6e-30            # cm^6 s^-1 at T_REF (p. 1461)
T_REF = 100.0               # K
EXPONENT = 1.27
EXPONENT_UNCERTAINTY = 0.4
RANGE_K = (18.0, 408.0)     # abstract, p. 1459
BRANCH_1A = 0.5             # user decision; undetermined by the source
BRANCH_1B = 0.5
SENSITIVITY_FACTORS = (0.5, 2.0)

ID_1A = 'lit:Boehringer1986:He+_H2_M(1a)'
ID_1B = 'lit:Boehringer1986:He+_H2_M(1b)'
BRANCHING_CASES = {'100% (1a)': {ID_1A: 1.0/BRANCH_1A, ID_1B: 0.0},
                   '100% (1b)': {ID_1A: 0.0, ID_1B: 1.0/BRANCH_1B}}


def _check_T(T):
    if not (isinstance(T, (int, float)) and math.isfinite(T) and T > 0.0):
        raise ValueError('T = %r K is not a finite positive temperature' % T)


def k3_He_H2_M(T, exponent=EXPONENT):
    """k3 [cm^6 s^-1] of He+ + 2 H2 -> products at T, as the paper's fit
    (no range rule; see rate_coefficient)."""
    _check_T(T)
    return K3_REF*(T_REF/T)**exponent


def _row(rid, prod, share, quote):
    return dict(id=rid, reactants=['He+', 'H2', 'M'], products=prod,
                order=3, units='cm^6 s^-1', share=share, range=RANGE_K,
                policy='edge value', quote=quote,
                function='k3_He_H2_M x %.2f' % share,
                source='Boehringer & Arnold 1986, J. Chem. Phys. 84, 1459, '
                       'p. 1461 (k3), p. 1459 (channels, range), p. 1460 '
                       '(branching undetermined)',
                range_note='Boehringer & Arnold 1986 (read): measured '
                           '18-408 K; outside it the value at the nearer '
                           'edge (non-wind rule), 0.5x and 2x; exponent '
                           '1.27 +/- 0.4',
                replaces=[],
                ref='Boehringer & Arnold 1986; equal split (1a)/(1b), user '
                    'decision 2026-11-18, branching undetermined')


ROWS = [
    _row(ID_1A, ['H2+', 'He', 'M'], BRANCH_1A, 'He+ + H2 -> H2+ + He (1a)'),
    _row(ID_1B, ['H+', 'H', 'He', 'M'], BRANCH_1B,
         'He+ + H2 -> H+ + H + He (1b)'),
]
BY_ID = {r['id']: r for r in ROWS}


def range_status(row_id, T):
    lo, hi = BY_ID[row_id]['range']
    return 'inside' if lo <= T <= hi else 'edge value (outside %g-%g K)' % (
        lo, hi)


def rate_coefficient(row_id, T):
    """(k [cm^6 s^-1], status): share x k3 at T inside 18-408 K, at the
    nearer edge outside it (status says so)."""
    _check_T(T)
    r = BY_ID[row_id]
    lo, hi = r['range']
    k = r['share']*k3_He_H2_M(min(max(T, lo), hi))
    if not (math.isfinite(k) and k >= 0.0):
        raise ValueError('%s: rate %r not finite' % (row_id, k))
    return k, range_status(row_id, T)


def edge_value(row_id, T):
    """For the generator's comparison table: the adopted value (these rows
    already use the edge value outside their range)."""
    return rate_coefficient(row_id, T)[0]
