"""Optically thin H3+ infrared loss, a Python transcription of the wind's
definition in EXHALE_v1.30/src/modules/lower_atmosphere/h3p_cooling.f90
(h3p_cooling_rate, h3p_lte_emission_mizatep, h3p_nonlte_factor, s_table).
Every number is read from the Fortran source (read only), one definition:
the MiZATeP table of h3p_mizatep_cooling_table.f90 and, from
h3p_cooling.f90, the Miller et al. (2013) Table 6 grid (nTs, nNs, sT, sLogN,
n_tab_lo, n_tab_hi), its factors sTab (reshape in Fortran column order) and
fourpi.

  q_IR = n(H3+) 4 pi W(T) s(T, n_H2)   [erg cm^-3 s^-1]

W: MiZATeP emission of one molecule into one steradian, ln W linear in 1/T
between 1 K nodes (20-5000 K); below 20 K the first interval's Boltzmann form
is continued; above 5000 K the 5000 K value is held; T <= 0 gives 0.
s: Miller et al. (2013) Table 6 departure factor; T clamped to 300-5000 K
(the 300 K edge row is used for T < 300 K), linear in T between rows,
log-linear in n_H2 between the decades 1e6..1e14 cm^-3; below 1e6 the
collisional limit s(T, 1e6) n_H2/1e6; above 1e14 the edge held.
LTE variant: s = 1.
Live input is validated (q_ir): T finite and positive, n(H3+) and n_H2
finite and nonnegative; anything else raises ValueError (the Fortran clamps
a nonfinite argument instead; here it is refused).
"""
import re
from pathlib import Path
import numpy as np

SRC = Path(__file__).resolve().parents[2]/'modules/lower_atmosphere'


def _fortran_text(path):
    """Fortran free-form source without comments and continuation marks,
    one statement for each line."""
    out = []
    for line in Path(path).read_text().splitlines():
        line = line.split('!', 1)[0].rstrip()
        out.append(line)
    text = '\n'.join(out)
    return re.sub(r'&\s*\n\s*', ' ', text)


def _number(x):
    return float(x.lower().replace('d', 'e'))


def _parameter(text, name):
    m = re.search(r'::\s*' + name + r'\s*=\s*([-+0-9.dDeE]+)', text)
    if m is None:
        raise ValueError(f'parameter {name} not found in the Fortran source')
    return _number(m.group(1))


def _int_parameter(text, name):
    m = re.search(r'\b' + name + r'\s*=\s*(\d+)', text)
    if m is None:
        raise ValueError(f'parameter {name} not found in the Fortran source')
    return int(m.group(1))


def _array(text, declaration):
    m = re.search(re.escape(declaration) + r'\s*=\s*(?:reshape\(\s*)?\[([^\]]*)\]', text)
    if m is None:
        raise ValueError(f'array {declaration} not found in the Fortran source')
    return np.array([_number(v) for v in m.group(1).split(',') if v.strip()])


def miller_table(path=None):
    """(fourpi, sT, sLogN, n_tab_lo, n_tab_hi, sTab[it, in]) from
    h3p_cooling.f90; sTab(nTs,nNs) = reshape([...], [nTs,nNs]) fills column
    by column (one collider decade after the other), so the flat list is
    reshaped (nNs, nTs) and transposed."""
    text = _fortran_text(path or SRC/'h3p_cooling.f90')
    nTs, nNs = _int_parameter(text, 'nTs'), _int_parameter(text, 'nNs')
    sT = _array(text, 'sT(nTs)')
    sLogN = _array(text, 'sLogN(nNs)')
    flat = _array(text, 'sTab(nTs,nNs)')
    if sT.size != nTs or sLogN.size != nNs or flat.size != nTs*nNs:
        raise ValueError('Miller table sizes differ from nTs, nNs')
    if not (np.all(np.diff(sT) > 0) and np.allclose(np.diff(sLogN), 2.0, rtol=0, atol=0)
            and np.all(flat > 0)):
        raise ValueError('Miller grid not ascending, collider step not 2 decades, or a factor <= 0')
    if not re.search(r'\[\s*nTs\s*,\s*nNs\s*\]\s*\)', text):
        raise ValueError('sTab reshape shape is not [nTs,nNs]')
    lo, hi = _parameter(text, 'n_tab_lo'), _parameter(text, 'n_tab_hi')
    if lo != 10.**sLogN[0] or hi != 10.**sLogN[-1]:
        raise ValueError('n_tab_lo/n_tab_hi differ from the collider decades')
    return (_parameter(text, 'fourpi'), sT, sLogN, lo, hi, flat.reshape(nNs, nTs).T.copy())


FOURPI, sT, sLogN, N_TAB_LO, N_TAB_HI, sTab = miller_table()


def mizatep_table():
    text = (SRC/'h3p_mizatep_cooling_table.f90').read_text()
    first = int(re.search(r'h3p_cf_t_first\s*=\s*(\d+)', text).group(1))
    last = int(re.search(r'h3p_cf_t_last\s*=\s*(\d+)', text).group(1))
    nodes = int(re.search(r'h3p_cf_nodes\s*=\s*(\d+)', text).group(1))
    body = text[text.index('h3p_cf_w_erg(h3p_cf_nodes) = ['):]
    vals = [float(x.replace('d', 'e').replace('D', 'e'))
            for x in re.findall(r'[0-9]\.[0-9]+[dD][+-]?[0-9]+', body)]
    if len(vals) < nodes:
        raise ValueError('MiZATeP table incomplete')
    w = np.array(vals[:nodes])
    if nodes != last - first + 1 or not np.all(np.diff(w) > 0):
        raise ValueError('MiZATeP table not the expected strictly rising 1 K table')
    return first, last, w


T_FIRST, T_LAST, W_ERG = mizatep_table()


def W(T):
    """LTE emission of one molecule into one steradian [erg s^-1 sr^-1]."""
    T = float(T)
    if not T > 0.:
        return 0.
    if T >= T_LAST:
        return W_ERG[-1]
    i = 0 if T < T_FIRST else int(T) - T_FIRST
    tk = float(T_FIRST + i)
    tk1 = tk + 1.
    f = (1./T - 1./tk)/(1./tk1 - 1./tk)
    return W_ERG[i]*(W_ERG[i + 1]/W_ERG[i])**f


def s_table(tt, ln):
    it = 0
    while it < len(sT) - 2 and sT[it + 1] < tt:
        it += 1
    ft = (tt - sT[it])/(sT[it + 1] - sT[it])
    i_n = int((ln - sLogN[0])/2.)
    i_n = min(i_n, len(sLogN) - 2)
    fn = (ln - sLogN[i_n])/2.
    cool = sTab[it, i_n]*(sTab[it, i_n + 1]/sTab[it, i_n])**fn
    warm = sTab[it + 1, i_n]*(sTab[it + 1, i_n + 1]/sTab[it + 1, i_n])**fn
    return (1. - ft)*cool + ft*warm


def s_miller(T, nH2):
    """Departure factor and its domain flags (edge row, collider below/above)."""
    tt = float(T)
    edge = not tt > sT[0]
    if not tt > sT[0]:
        tt = sT[0]
    if tt > sT[-1]:
        tt = sT[-1]
    nn = float(nH2) if float(nH2) > 0 else 0.
    flags = dict(edge_row_300K=edge, collider_below=nn < N_TAB_LO, collider_above=nn > N_TAB_HI)
    if nn < N_TAB_LO:
        return s_table(tt, sLogN[0])*(nn/N_TAB_LO), flags
    ln = min(np.log10(nn), sLogN[-1])
    return s_table(tt, ln), flags


def q_ir(T, nH3p, nH2):
    """(q_Miller, q_LTE, s, flags) for one layer [erg cm^-3 s^-1]; refuses a
    nonfinite or nonpositive T and a nonfinite or negative density."""
    T, nH3p, nH2 = float(T), float(nH3p), float(nH2)
    if not (np.isfinite(T) and T > 0.):
        raise ValueError(f'H3+ IR loss: T = {T!r} is not finite and positive')
    for name, v in (('n(H3+)', nH3p), ('n_H2', nH2)):
        if not (np.isfinite(v) and v >= 0.):
            raise ValueError(f'H3+ IR loss: {name} = {v!r} is not finite and nonnegative')
    s, flags = s_miller(T, nH2)
    w = W(T)
    return nH3p*FOURPI*w*s, nH3p*FOURPI*w, s, flags
