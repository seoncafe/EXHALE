"""H(2s) in the lower column: how the H atoms reaching n = 2 in 2s leave,
and the spectrum of its two-photon decay (adopted choices stated below).

 - Arrival in 2s: of the recombinations to excited levels, the case-B
   share alpha_eff(2 2S)/alpha_B, alpha_eff(2 2S) from Osterbrock &
   Ferland (Astrophysics of Gaseous Nebulae and AGN, 2006, Table 4.11:
   1.38e-13, 0.838e-13, 0.625e-13, 0.506e-13 cm^3 s^-1 at 5000, 10000,
   15000, 20000 K; references/), alpha_B the wind's (rr_badnell minus
   the Milne ground capture); linear in log T inside the table, the ratio
   at 5000 K held below it (stated: no published value at the column
   temperatures).  The same share is used for the cascades of the
   photoelectron's excitations of n >= 3 (stated); the record's direct
   2s and 2p excitations are used as they are.
 - Two-photon decay 2s -> 1s: A = 8.22938 s^-1 (Drake 1986, Phys. Rev. A
   34, 2871, Sect. II, infinite nuclear mass); spectrum: the analytic fit
   of Nussbaumer & Schmutz 1984 (A&A 138, 495, Eq. 2; C = 202.0 s^-1,
   alpha = 0.88, beta = 1.53, gamma = 0.8; references/), y = nu/nu(Ly-
   alpha); its integral over 0 < y < 1 is 2 x 8.22606 s^-1 (their A =
   8.2249 s^-1: 0.014% apart; printed by the tests); only its SHAPE is
   used, normalized here to two photons per decay, the rate being Drake's.
 - 2s -> 2p mixing by protons and electrons: Seaton 1955 (Proc. Phys. Soc.
   A 68, 457, Table 1, approximation V; the same values in Osterbrock &
   Ferland Table 4.10): protons (2.51 + 2.23)e-4, electrons (0.22 +
   0.35)e-4 cm^3 s^-1 at 1e4 K; 2.08 + 2.19, 0.17 + 0.27 (e-4) at 2e4 K.
   Adopted below 1e4 K: the 1e4 K values, an
   EXPLICITLY LABELED ESTIMATE at the column temperatures (no published
   value there; not a bound); linear in log T between 1e4 and 2e4 K.
   Sensitivity extremes reported with every result: no mixing (every 2s
   atom decays by two photons) and the degenerate-level formula of
   Pengelly & Seaton 1964 (MNRAS 127, 165, Eqs. 43-46), 5.7 times
   Seaton's proton value at 1e4 K (it ignores the 2s-2p splitting).
 - Quenching by He and by H2 (full texts read 2026-11-18):
   Ryan, Czuchlewski & McCusker 1977, Phys. Rev. A 16, 1892 (references/
   Ryan_1977PRA_16_1892.pdf): beam attenuation with time of flight at
   H(2S) velocities 0.4-4e6 cm/s (0.08-8 eV, abstract); Table I (p.
   1898), Eq. (8) sigma = sigma0 v^-n, sigma in 1e-16 cm^2, v in 1e6
   cm/s: He sigma0 = 85, n = 0.37; H2 sigma0 = 93, n = 0.34.  The channel
   (abstract): "transfer of the metastable to the 2P state of hydrogen,
   followed by radiative decay to the ground state, is the dominant
   destruction mechanism."  For He, Kass & Williams 1973 (Phys. Rev. A 7,
   10, references/Kass_1973PRA_7_10.pdf) measured 81 +- 12 A^2 at 1e6
   cm/s (abstract) and the velocity dependence over 0.78-1.2e6 cm/s
   (Fig. 4, p. 13: about 9.5 to 7.5e-15 cm^2), "the quenching in this
   region should arise only from these 2S-2P transitions" (p. 10):
   He quenching -> H(2p) -> Ly-alpha.
   H2: Glass-Maujean 1989 (Phys. Rev. Lett. 62, 144, references/
   Glass-Maujean_1989PRL_62_144.pdf), relative velocities 2.9-6.4 km/s:
   the destruction cross section agrees with Ryan et al. (Fig. 2a); "In
   every case, sigma_Lya represents only 60% of sigma_d, and there is no
   evidence for a velocity dependence of the sigma_Lya/sigma_d ratio"
   (p. 145); the non-radiative part, "about 50 A^2 for thermal
   velocities" (abstract), is identified, tentatively ("More theoretical
   and experimental work is necessary to settle that assumption
   unambiguously", p. 146), as H(2S) + H2 -> H3+ + e- (reaction I).
   Adopted: k = sigma0 (1e6)^n <v^(1-n)> over the Maxwellian relative
   speeds (the published power law used at all speeds: an extrapolation
   below 0.4e6 cm/s for He and 0.29e6 cm/s for H2, whose share of the
   rate is reported); He: all to 2p (Ly-alpha); H2: 0.6 to 2p
   (Ly-alpha), 0.4 to H3+ + e- (exothermic by E(2s) + h(H) + h(H2) -
   h(H3+), heat; the H3+ is a cation source of the ion chemistry).
   ADOPTED CHOICES, with their assumptions:
   (1) the power law is extended below the measured speeds; the
       extrapolated share of <sigma v> is part of the adopted value
       (He 0.848, H2 0.449 at 250 K; recorded at each node);
   (2) H3+ + e- is the product of the whole non-radiative H2 fraction:
       (a) Glass-Maujean supports the 60/40 radiative/non-radiative split
           only within its measured speeds (2.9-6.4 km/s), and H3+ is
           INFERRED there (from Chupka et al.'s photoionization data),
           not directly identified;
       (b) the 0.930 eV exothermicity is heat: all available energy is
           assumed to thermalize locally (no vibrational or electronic
           excitation of H3+ radiated away).
   Sensitivity entries (branching values at the same state, not
   reconverged columns): without He quenching; H2 non-radiative share 0
   (c: the entire H2 loss assigned to Ly-alpha); cross section held at
   the lowest measured speed (the alternative to (1)); the non-radiative
   branch as H(1s) + H2 + heat (the alternative to (2)).
"""
import math

A_2S = 8.22938                 # s^-1
M_E_G = 9.1093837015e-28
M_P_G = 1.67262192369e-24
M_H_G = 1.00794*1.66053906660e-24
D_2S = 72.0
# H 2s1/2 level, NIST ASD: 82258.9544 cm^-1
E_H2S = 82258.9544*1.239841984e-4
A0_CM = 5.29177210903e-9
SEATON_1955 = {1e4: dict(proton=(2.51 + 2.23)*1e-4,
                         electron=(0.22 + 0.35)*1e-4),
               2e4: dict(proton=(2.08 + 2.19)*1e-4,
                         electron=(0.17 + 0.27)*1e-4)}
OSTERBROCK_T411 = ((5000.0, 1.38e-13), (10000.0, 0.838e-13),
                   (15000.0, 0.625e-13), (20000.0, 0.506e-13))
# Ryan et al. 1977 Table I, Eq. (8): (sigma0 [cm^2] at 1e6 cm/s, n)
RYAN_1977 = {'He': (85e-16, 0.37), 'H2': (93e-16, 0.34)}
MEASURED_SPEED_MIN = {'He': 0.4e6, 'H2': 0.29e6}   # Ryan 1977; GM 1989
H2_NONRADIATIVE_SHARE = 0.4    # Glass-Maujean 1989, p. 145
PARTNER_MASS_G = {'He': 4.002602*1.66053906660e-24,
                  'H2': 2.01588*1.66053906660e-24}
NS84 = dict(C=202.0, alpha=0.88, beta=1.53, gamma=0.8)


def q_mixing(T, n_e, mu_g):
    """Pengelly & Seaton (1964) 2s -> 2p rate coefficient [cm^3 s^-1] for
    a colliding particle of reduced mass mu_g with H."""
    check_state(T, n_e)
    if not n_e > 0.0:
        raise ValueError('mixing needs T > 0 and n_e > 0')
    r = mu_g/M_E_G
    tau = 1.0/A_2S
    two_log_rc = min(10.95 + math.log10(T*tau*tau/r),
                     1.68 + math.log10(T/n_e))
    brace = 11.54 + math.log10(T/(D_2S*r)) + two_log_rc
    if not brace > 0.0:
        raise ValueError('Pengelly-Seaton bracket %.3f not positive at'
                         ' T = %g K, n_e = %g' % (brace, T, n_e))
    return 9.93e-6*math.sqrt(r)*D_2S/math.sqrt(T)*brace


def mixing_share_pengelly_seaton(T, n_p, n_e):
    """(share, nu_mix) with the degenerate-level formula of Pengelly &
    Seaton 1964 (the sensitivity extreme of strong mixing)."""
    check_state(T, n_p, n_e)
    mu_p = M_P_G*M_H_G/(M_P_G + M_H_G)
    mu_e = M_E_G*M_H_G/(M_E_G + M_H_G)
    nu = 0.0
    if n_p > 0.0:
        nu += q_mixing(T, n_e, mu_p)*n_p
    if n_e > 0.0:
        nu += q_mixing(T, n_e, mu_e)*n_e
    return nu/(nu + A_2S), nu


def check_state(T, *densities):
    """Refuse a non-finite or nonpositive temperature and non-finite or
    negative densities, before any edge rule or clip."""
    if isinstance(T, (bool,)) or not (math.isfinite(T) and T > 0.0):
        raise ValueError('temperature %r not finite and positive' % (T,))
    for n in densities:
        if not (math.isfinite(n) and n >= 0.0):
            raise ValueError('density %r not finite and nonnegative' % (n,))


def _loginterp(T, table):
    """Linear in log T inside the table, the end values held outside."""
    Ts = [t for t, _ in table]
    vs = [v for _, v in table]
    if T <= Ts[0]:
        return vs[0]
    if T >= Ts[-1]:
        return vs[-1]
    for (t0, v0), (t1, v1) in zip(table[:-1], table[1:]):
        if t0 <= T <= t1:
            f = (math.log(T) - math.log(t0))/(math.log(t1) - math.log(t0))
            return v0 + f*(v1 - v0)


def case_b_2s_share(T):
    """alpha_eff(2 2S)/alpha_B of H (Osterbrock & Ferland Table 4.11 over
    the wind's alpha_B), the ratio at 5000 K held below 5000 K."""
    from . import recombination_levels as rl
    check_state(T)
    Tu = min(max(T, OSTERBROCK_T411[0][0]), OSTERBROCK_T411[-1][0])
    aB = rl.alpha_RR(Tu, 'H') - rl.ground_capture_milne(Tu, 'H')[0]
    return _loginterp(Tu, OSTERBROCK_T411)/aB


def seaton_mixing_coefficients(T):
    """(protons, electrons) 2s -> 2p [cm^3 s^-1]: Seaton 1955 approx. V,
    the 1e4 K values held below 1e4 K (labeled estimate), log-linear to
    2e4 K,
    held above."""
    check_state(T)
    tab_p = [(t, d['proton']) for t, d in sorted(SEATON_1955.items())]
    tab_e = [(t, d['electron']) for t, d in sorted(SEATON_1955.items())]
    return _loginterp(T, tab_p), _loginterp(T, tab_e)


def mean_relative_speed(T, m1_g, m2_g):
    check_state(T)
    mu = m1_g*m2_g/(m1_g + m2_g)
    return math.sqrt(8.0*1.380649e-16*T/(math.pi*mu))


def quenching_coefficient(T, partner, cross_section='power_law'):
    """k [cm^3 s^-1] = <sigma v> of H(2s) + partner for Ryan et al. 1977
    Eq. (8) over the Maxwellian relative speeds.
    cross_section 'power_law' (adopted): the
    published power law at every speed, sigma0 (1e6)^n <v^(1-n)>,
    <v^p> = a^p (2/sqrt(pi)) Gamma((p+3)/2), a = sqrt(2 k T/mu);
    'held_at_lowest_measured' (sensitivity case): below the lowest
    measured speed v_min the cross section is held at sigma(v_min)."""
    from scipy.special import gammainc
    check_state(T)
    s0, n = RYAN_1977[partner]
    mu = M_H_G*PARTNER_MASS_G[partner]/(M_H_G + PARTNER_MASS_G[partner])
    a = math.sqrt(2.0*1.380649e-16*T/mu)

    def moment(p):
        return a**p*2.0/math.sqrt(math.pi)*math.gamma((p + 3.0)/2.0)
    if cross_section == 'power_law':
        return s0*1e6**n*moment(1.0 - n)
    if cross_section != 'held_at_lowest_measured':
        raise ValueError(cross_section)
    vmin = MEASURED_SPEED_MIN[partner]
    x = (vmin/a)**2
    above = moment(1.0 - n)*(1.0 - float(gammainc((4.0 - n)/2.0, x)))
    below = vmin**(-n)*moment(1.0)*float(gammainc(2.0, x))
    return s0*1e6**n*(above + below)


def extrapolated_share(T, partner):
    """Share of <sigma v> from relative speeds below the lowest measured
    speed (the power law extrapolated there)."""
    from scipy.special import gammainc
    check_state(T)
    s0, n = RYAN_1977[partner]
    mu = M_H_G*PARTNER_MASS_G[partner]/(M_H_G + PARTNER_MASS_G[partner])
    a = math.sqrt(2.0*1.380649e-16*T/mu)
    return float(gammainc((4.0 - n)/2.0,
                          (MEASURED_SPEED_MIN[partner]/a)**2))


def he_quenching_coefficient(T):
    return quenching_coefficient(T, 'He')


HE_QUENCHING_STATUS = ('USER-ADOPTED 2026-11-18: Ryan et al. 1977 Table I'
                       ' power law, extended below the lowest measured'
                       ' speed 0.4e6 cm/s (the extrapolated share is part'
                       ' of the adopted value); alternative: cross section'
                       ' held at the lowest measured speed')
H2_QUENCHING_STATUS = ('USER-ADOPTED 2026-11-18: Ryan et al. 1977 Table I'
                       ' power law extended below 0.29e6 cm/s; 0.6 Ly-alpha'
                       ' / 0.4 non-radiative (Glass-Maujean 1989, supported'
                       ' only within 2.9-6.4 km/s); products H3+ + e-'
                       ' INFERRED, not directly identified, for the whole'
                       ' non-radiative fraction; its 0.930 eV assumed'
                       ' thermalized locally (no H3+ excitation radiated);'
                       ' alternative: H(1s) + H2 + heat')


def two_s_branching(T, n_p, n_e, n_He, mixing='seaton_1955',
                    he_quenching=True, n_H2=0.0,
                    h2_nonradiative_share=H2_NONRADIATIVE_SHARE,
                    cross_section='power_law',
                    h2_nonradiative_product='H3+ + e-'):
    """dict(lyman_alpha, two_photon, h3plus shares; nu_mix, nu_He, nu_H2
    [s^-1]) of an H(2s) atom: 2s -> 2p by protons, electrons (mixing), He
    and the radiative part of H2 quenching leave as Ly-alpha; the
    non-radiative part of H2 quenching makes H3+ + e-; the two-photon
    decay competes.  mixing: 'seaton_1955' (adopted estimate),
    'pengelly_seaton_1964', 'none' (sensitivity extremes: no collisional
    2s -> 2p by charged particles); he_quenching False,
    h2_nonradiative_share 0, cross_section 'held_at_lowest_measured' and
    h2_nonradiative_product 'H + H2 + heat' (the non-radiative branch
    converted entirely to heat, no H3+) are sensitivity cases.  Keys:
    lyman_alpha, h3plus, nonradiative_heat, two_photon (sum 1)."""
    if h2_nonradiative_product not in ('H3+ + e-', 'H + H2 + heat'):
        raise ValueError(h2_nonradiative_product)
    check_state(T, n_p, n_e, n_He, n_H2)
    if not 0.0 <= h2_nonradiative_share <= 1.0:
        raise ValueError('H2 non-radiative share %r' % h2_nonradiative_share)
    if mixing == 'seaton_1955':
        qp, qe = seaton_mixing_coefficients(T)
        nu_mix = qp*n_p + qe*n_e
    elif mixing == 'pengelly_seaton_1964':
        nu_mix = mixing_share_pengelly_seaton(T, n_p, n_e)[1]
    elif mixing == 'none':
        nu_mix = 0.0
    else:
        raise ValueError(mixing)
    nu_he = quenching_coefficient(T, 'He', cross_section)*n_He \
        if he_quenching else 0.0
    nu_h2 = quenching_coefficient(T, 'H2', cross_section)*n_H2
    tot = nu_mix + nu_he + nu_h2 + A_2S
    nr = h2_nonradiative_share*nu_h2/tot
    h3 = nr if h2_nonradiative_product == 'H3+ + e-' else 0.0
    return dict(lyman_alpha=(nu_mix + nu_he
                             + (1.0 - h2_nonradiative_share)*nu_h2)/tot,
                h3plus=h3, nonradiative_heat=nr - h3,
                two_photon=A_2S/tot, nu_mix=nu_mix, nu_He=nu_he,
                nu_H2=nu_h2)


def ns84_probability(y):
    """A(y) of Nussbaumer & Schmutz 1984 Eq. (2) [s^-1 per unit y]."""
    if not (math.isfinite(y) and 0.0 <= y <= 1.0):
        raise ValueError('y = %r outside [0, 1]' % (y,))
    C, a, b, g = NS84['C'], NS84['alpha'], NS84['beta'], NS84['gamma']
    w = y*(1.0 - y)
    return C*(w*(1.0 - (4.0*w)**g) + a*w**b*(4.0*w)**g)


def two_photon_spectrum(nbins=40):
    """(y at the bin centres, photons per decay in each bin) over 0 < y <
    1, the NS84 shape normalized to two photons per decay (symmetric, so
    the energy per decay is one Ly-alpha-frequency quantum times y
    weights summing to 1)."""
    import numpy as np
    edges = np.linspace(0.0, 1.0, nbins + 1)
    fine = np.linspace(0.0, 1.0, 20001)
    A = np.array([ns84_probability(y) for y in fine])
    cum = np.concatenate([[0.0], np.cumsum(0.5*(A[1:] + A[:-1])
                                           * np.diff(fine))])
    per_bin = np.diff(np.interp(edges, fine, cum))
    per_bin *= 2.0/per_bin.sum()
    return 0.5*(edges[1:] + edges[:-1]), per_bin
