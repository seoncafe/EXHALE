"""Level-resolved radiative recombination of He+ and H+ (DESIGN rev8 B3a,
"Recombination to excited levels"), with the wind's own definitions (one
definition for each rate).

Source of every constant: src/modules/radiation/Cool_coeff.f90 of this tree
(the Hummer & Storey 1998 Table 5 sums s1/s3 of case_b_triplet_share_HeI,
the Gauss-Legendre nodes and weights of ground_capture_milne_moments),
read at import; the Badnell RR and DR terms (rr_badnell of alphaB_HII_new
and alphaB_HeII_new, dr_HeII_badnell) are the ones of
wind_molecular_rates (one definition); src/modules/functions/cross_sec.f90 (the
hydrogenic sigma and the Verner et al. 1996 sigma_HeI parameters) and
src/modules/init/parameters.f90 (constants), read at import time.

Partition of the recombination of an ion (the wind's definitions,
Cool_coeff.f90 alphaB_*_new and alpha_rec_HeII_23S), radiative (RR) and
dielectronic (DR) recombination separately:
  alpha_RR = rr_badnell, alpha_DR = dr_HeII_badnell (He+ only),
  alpha_1 = Milne ground capture (ground_capture_milne), a part of RR,
  RR to excited levels = alpha_RR - alpha_1,
  He+: triplets (all ending in 2^3S) = share alpha_B, excited singlets =
       (1 - share) alpha_B, share = s3/(s1 + s3) of Hummer & Storey 1998
       Table 5, linear in log T, held at the table ends;
  H+:  excited levels = alpha_B (their photons are Ly-alpha and the
       Balmer and higher series: the Ly-alpha decision of the design).
DR: level_fractions(process='DR') (stated statistical partition).
Only the FRACTIONS are used: they split the event rate of whatever
recombination reaction the B2 reaction set carries: a radiative row or a
dielectronic row of the wind set by its process, a TOTAL row (KIDA
7645/7644) by dielectronic_share into the two.

Stated approximations:
 - one mean captured-electron energy (that of the total coefficient) for
   every branch; the photon energies of the branches add to I + E_kin
   per event exactly;
 - the excited-singlet captures end in 2^1S and 2^1P in the ratio of the
   effective case-B coefficients of Garcia Munoz 2025 (network lines 43,
   45; garcia_munoz_network.singlet_split; adopted),
   or a given split (the limits are sensitivity cases).
"""
import math
import re


from . import garcia_munoz_network as gmn
from . import wind_helium_rates as w
from . import wind_molecular_rates as wm

SRC = w.SRC
CROSS = SRC + '/modules/functions/cross_sec.f90'

_P = w._P
_C = w._C
_X = w._joined(CROSS)
pi = w.pi
m_e = w._parameter(_P, 'm_e')
erg2eV = w._parameter(_P, 'erg2eV')
c_light = w._parameter(_P, 'c_light')
kb_eV = w.kb_eV
e_th_HI = w._parameter(_P, 'e_th_HI')
e_th_HeI = w._parameter(_P, 'e_th_HeI')


_HS = {k: w._parameter(w._function_body(_C, 'case_b_triplet_share_HeI'), k)
       for k in ('s1', 's3')}
_VF = w._numbers(w._function_body(_X, 'sigma_HeI'), 'sigma_VFKY96(E, e_th_HeI,')
# the 24-point Gauss-Legendre rule of ground_capture_milne_moments: its 12
# positive nodes and weights, read from the source (the rule is symmetric)
_GL_BODY = w._function_body(_C.replace('end subroutine', 'end function')
                            .replace('pure subroutine', 'function'),
                            'ground_capture_milne_moments')
_XGL = w._parameter(_GL_BODY, 'x_gl')
_WGL = w._parameter(_GL_BODY, 'w_gl')
if len(_XGL) != 12 or len(_WGL) != 12:
    raise ValueError('Gauss-Legendre nodes of ground_capture_milne_moments'
                     ' not read')
# Badnell RR and DR terms: one definition, wind_molecular_rates
dr_HeII_badnell = wm.dr_HeII_badnell


def sigma_hydrogenic(E, Z=1.0, E_th=None):
    """cross_sec.f90 sigma [cm^2] (the wind's H I cross section)."""
    E0 = e_th_HI*Z*Z if E_th is None else E_th
    if E < E0:
        return 0.0
    if E == E0:
        return 6.3e-18/(Z*Z)
    eps = math.sqrt(E/E0 - 1.0)
    return 6.3e-18/(Z*Z)*(E0/E)**4*math.exp(4.0 - 4.0*math.atan(eps)/eps) \
        / (1.0 - math.exp(-2.0*pi/eps))


def sigma_VFKY96(E, E_th, E_0, s_0, y_a, P, y_w, y_0, y_1):
    if E < E_th:
        return 0.0
    x = E/E_0 - y_0
    z = math.sqrt(x*x + y_1*y_1)
    Q = 5.5 - 0.5*P
    return s_0*((x - 1.0)**2 + y_w**2)*z**(-Q)*(1.0 + math.sqrt(z/y_a))**(-P)


def sigma_HeI(E):
    """cross_sec.f90 sigma_HeI default branch [cm^2]."""
    return 1e-18*sigma_VFKY96(E, e_th_HeI, *_VF)


def ground_capture_milne(T, ion):
    """alpha_1 [cm^3 s^-1] and dln alpha_1/dln T; ion 'H' or 'He' (the
    quadrature of ground_capture_milne_moments)."""
    if ion == 'H':
        I_eV, g, sig = e_th_HI, 2.0, lambda E: sigma_hydrogenic(E, 1.0,
                                                                 e_th_HI)
    elif ion == 'He':
        I_eV, g, sig = e_th_HeI, 0.5, sigma_HeI
    else:
        raise ValueError(ion)
    kT = kb_eV*max(T, 1.0)
    tmax = math.log(1.0 + 50.0*kT/I_eV)
    acc0 = acc1 = 0.0
    for x, wgt in zip(_XGL, _WGL):
        for sgn in (-1.0, 1.0):
            t = 0.5*tmax*(1.0 + sgn*x)
            E = I_eV*math.exp(t)
            term = wgt*E**3*sig(E)*1e18*math.exp(-(E - I_eV)/kT)
            acc0 += term
            acc1 += term*(E - I_eV)/kT
    alpha = g*math.sqrt(2.0/pi)/(c_light**2*(m_e*kT/erg2eV)**1.5) \
        * 0.5*tmax*acc0*1e-18/erg2eV**3
    return alpha, -1.5 + acc1/acc0


def case_b_triplet_share_HeI(T):
    s1, s3 = _HS['s1'], _HS['s3']
    pos = (math.log10(max(T, 1.0)) - 1.0)/0.2 + 1.0
    if not pos > 1.0:
        k, f = 1, 0.0
    elif pos >= 18.0:
        k, f = 17, 1.0
    else:
        k = int(pos)
        f = pos - k
    lo = s3[k - 1]/(s1[k - 1] + s3[k - 1])
    hi = s3[k]/(s1[k] + s3[k])
    return lo + f*(hi - lo)


def alpha_RR(T, ion):
    """Radiative recombination [cm^3 s^-1]: the rr_badnell term."""
    return wm.rr_HII_badnell(T) if ion == 'H' else wm.rr_HeII_badnell(T)


def alpha_DR(T, ion):
    """Dielectronic recombination [cm^3 s^-1] (He+ only; H+ has none)."""
    return 0.0 if ion == 'H' else dr_HeII_badnell(T)


def alpha_A(T, ion):
    return alpha_RR(T, ion) + alpha_DR(T, ion)


def dielectronic_share(T, ion):
    """alpha_DR/alpha_A: the share of a TOTAL recombination row (KIDA
    7645) that is dielectronic, from the wind's Badnell terms."""
    return alpha_DR(T, ion)/alpha_A(T, ion)


def level_fractions(T, ion, singlet_split=None, process='RR'):
    """{branch: fraction of the recombination events of one process} at T.

    process 'RR' (radiative recombination): ground = alpha_1/alpha_RR
    (Milne); the rest alpha_B = alpha_RR - alpha_1, for He+ split by the
    Hummer & Storey 1998 Table 5 triplet share (their coefficients are
    radiative recombination), for H+ all to the excited levels.
    process 'DR' (dielectronic recombination, He+ only): the doubly
    excited 2l nl' states stabilize by the core transition into singly
    excited 1s nl' levels, never directly into 1^1S; the levels are
    populated in proportion to their spin weights (the statement at the
    wind's case_b_triplet_share_HeI), 3/4 triplets, 1/4 singlets, each
    cascading to its end level.  Stated treatment: no published level
    partition of He I DR has been adopted; at the column temperatures
    dielectronic_share is below 1e-100 (exp(-4.6e5/T)).
    He+: 'ground', '2^3S' (triplets), '2^1S', '2^1P' (the excited
    singlets split by singlet_split {'2^1S': f, '2^1P': 1 - f}, default
    garcia_munoz_network.singlet_split(T)); H+: 'ground', 'excited'."""
    if ion != 'H':
        sp = gmn.singlet_split(T) if singlet_split is None else singlet_split
        if set(sp) != {'2^1S', '2^1P'} or abs(sum(sp.values()) - 1.0) > 1e-12 \
                or min(sp.values()) < 0.0:
            raise ValueError('singlet split %r' % (sp,))
    if process == 'DR':
        if ion == 'H':
            raise ValueError('H+ has no dielectronic recombination')
        return {'ground': 0.0, '2^3S': 0.75, '2^1S': 0.25*sp['2^1S'],
                '2^1P': 0.25*sp['2^1P']}
    if process != 'RR':
        raise ValueError(process)
    aR = alpha_RR(T, ion)
    a1, _ = ground_capture_milne(T, ion)
    if not 0.0 < a1 < aR:
        raise ValueError('ground capture %.3e not below alpha_RR %.3e at %g K'
                         % (a1, aR, T))
    fg = a1/aR
    if ion == 'H':
        return {'ground': fg, 'excited': 1.0 - fg}
    s = case_b_triplet_share_HeI(T)
    return {'ground': fg, '2^3S': (1.0 - fg)*s,
            '2^1S': (1.0 - fg)*(1.0 - s)*sp['2^1S'],
            '2^1P': (1.0 - fg)*(1.0 - s)*sp['2^1P']}
