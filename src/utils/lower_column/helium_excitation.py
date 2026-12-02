"""SUPERSEDED by helium_level_rates.py and column_ion_chain_heating.py
(non-local 58.4 nm transfer; level photoionization consumed; missing
level data refuse); used only by the superseded column_he_ion_chain.py.
Its local resonance-line flight ignores the continuum optical depth and
its missing photoionization entries count as zero (review R3, R4).

Fates of He excitation at one node (DESIGN rev8 B5).

Levels: He(2^3S) 19.82 eV (all triplets cascade to it), He(2^1S)
20.62 eV, He(2^1P) 21.22 eV; the singlet levels n >= 3 are routed as
resonance-line excitations of the same treatment as 2^1P with their own
energy (stated approximation: their cascade branching is not resolved).

Competing losses of each level, all at the node:
  radiative decay (NIST ASD A values; 2^1S two-photon, Drake 1986),
  Penning/total de-excitation by molecules (the user-adopted rates of
  data_collection/penning_adopted.txt, ionization fraction f_ion),
  electron quenching (coefficient supplied by the caller: no published
  value has been adopted yet; it must be given explicitly),
  photoionization of the excited level by the local field (frequency and
  photoelectron energy supplied by the caller from the local spectrum).
2^1P: resonance photons scatter in the He line (complete redistribution,
Doppler profile); per flight a photon escapes the node's He column
(upward or downward, boundary terms), or is absorbed by the continuum
(H, H2, molecules; absorbed at the node, the local approximation of the
continuum share), or by the line again (re-excitation; then the level's
competing losses act again).  The 2.06 um branch leaves the column
(no absorber at 2.06 um in the F3 tables is carried) and populates
2^1S.  2^1S two-photon and 2^3S M1 photons are handed to B3a for
transfer (their spectra are returned).
Non-ionizing de-excitation (fraction 1 - f_ion of the measured total
rate): its energy is booked as heat (stated).
"""
import numpy as np

from . import data_tables as dt

E_LEVEL = {'2^3S': 19.819614525, '2^1S': 20.615774823,
           '2^1P': 21.2180227112}       # eV, NIST ASD (Ek of the lines)
M_HE_G = 4.002602*1.66053906660e-24
C_CMS = 2.99792458e10
PI_E2_MC = 0.02654008      # cm^2 Hz (pi e^2 / m_e c)


def penning_frequency(level, neutral_density, T, table=None):
    """{partner: k n [s^-1]} of a level, from the adopted table; partners
    present at the node but absent from the table are returned in
    'unrated'."""
    table = table if table is not None else dt.penning_rate_table()
    rows = {r['partner']: r for r in table if r['level'] == level}
    freq = {}
    for sp, n in neutral_density.items():
        if sp in rows and n > 0.0:
            freq[sp] = dt.penning_rate_coefficient(rows[sp], T)*n
    unrated = sorted(sp for sp, n in neutral_density.items()
                     if n > 0.0 and sp not in rows and sp != 'He')
    return freq, unrated


def resonance_line_flight(T, N_above, N_below, kappa_cont, n_He,
                          f_osc=0.27625, wavelength_nm=58.4334366,
                          nx=401):
    """Fates in one flight of a 58.4 nm photon emitted at the node, complete
    redistribution over a Doppler profile: (escape_up, escape_down,
    continuum, line).  N_above/N_below: He columns [cm^-2] from the node
    to the top face / to the bottom; kappa_cont [cm^-1] the continuum
    absorption at the node; n_He [cm^-3] for the local line opacity."""
    lam = wavelength_nm*1e-7
    nu0 = C_CMS/lam
    vD = np.sqrt(2.0*1.380649e-16*T/M_HE_G)
    dnuD = nu0*vD/C_CMS
    sigma0 = PI_E2_MC*f_osc/(np.sqrt(np.pi)*dnuD)   # line centre, cm^2
    x = np.linspace(-6.0, 6.0, nx)
    phi = np.exp(-x*x)                             # profile / line centre
    w = phi/np.trapz(phi, x)                      # emission profile
    from scipy.special import expn
    up = 0.5*expn(2, sigma0*phi*N_above)
    dn = 0.5*expn(2, sigma0*phi*N_below)
    k_line = n_He*sigma0*phi
    absorbed = 1.0 - up - dn
    cont_share = np.where(k_line + kappa_cont > 0.0,
                          kappa_cont/np.maximum(k_line + kappa_cont, 1e-300),
                          0.0)
    e_up = np.trapz(w*up, x)
    e_dn = np.trapz(w*dn, x)
    cont = np.trapz(w*absorbed*cont_share, x)
    line = np.trapz(w*absorbed*(1.0 - cont_share), x)
    s = e_up + e_dn + cont + line
    return e_up/s, e_dn/s, cont/s, line/s


def level_fates(production, neutral_density, T, n_e,
                electron_quenching, photoionization, line_columns,
                kappa_cont_584, f_ion=1.0, table=None, strict=True):
    """Fates of the He excitation at one node.

    production: {level: rate [cm^-3 s^-1]} for '2^3S', '2^1S', '2^1P'
      (and 'singlet_n3' routed as a resonance excitation, energy given in
      production_energy below);
    electron_quenching: {level: coefficient [cm^3 s^-1]} (explicit; no
      published value adopted yet);
    photoionization: {level: (frequency [s^-1], photoelectron energy [eV])}
      from the local field;
    line_columns: (N_He above, N_He below) [cm^-2] for the 58.4 nm line;
    kappa_cont_584: continuum absorption at 58.4 nm at the node [cm^-1].

    Returns a dict of event rates [cm^-3 s^-1] and energies [eV cm^-3 s^-1]
    whose energy sum equals the excitation energy produced (test)."""
    rad = dt.helium_radiative_data()
    A3S = rad['He_2_3S_1_1S']['A']
    A1P = rad['He_2_1P_1_1S']['A']
    A1P_b = rad['He_2_1P_2_1S']['A']
    A1S = dt.TWO_PHOTON_TOTAL
    out = dict(penning_ions={}, penning_electron_energy={},
               nonionizing_heat=0.0, quench_heat=0.0,
               photoionization_events={}, photon_M1=0.0,
               two_photon_decays=0.0, line_escape_up=0.0,
               line_escape_down=0.0, line_continuum_absorbed=0.0,
               branch_206um=0.0, unrated_partners=[])
    E = dict(E_LEVEL)
    P = dict(production)
    energy_in = sum(P.get(l, 0.0)*E[l] for l in ('2^3S', '2^1S', '2^1P'))

    def losses(level):
        pf, unrated = penning_frequency(level, neutral_density, T, table)
        if unrated:
            out['unrated_partners'] = sorted(set(out['unrated_partners'])
                                             | set(unrated))
        if level not in electron_quenching:
            raise ValueError('electron quenching coefficient of %s not'
                             ' given' % level)
        q = electron_quenching[level]*n_e
        nu_pi, Epe = photoionization.get(level, (0.0, 0.0))
        return pf, q, nu_pi, Epe

    # 2^1P: per excitation, decay to ground (resonance photon flight),
    # 2.06 um branch, Penning, quench, photoionization; re-excitations by
    # line absorption summed as a geometric series.
    pf, q, nu_pi, Epe = losses('2^1P')
    tot = A1P + A1P_b + sum(pf.values()) + q + nu_pi
    up, dn, cont, line = resonance_line_flight(T, line_columns[0],
                                               line_columns[1],
                                               kappa_cont_584,
                                               neutral_density.get('He', 0.0))
    a = A1P/tot
    r = a*line                                  # re-excitation per excit.
    if r >= 1.0:
        raise ValueError('resonance-line series does not converge')
    n_exc = P.get('2^1P', 0.0)/(1.0 - r)         # total excitations
    out['line_escape_up'] = n_exc*a*up
    out['line_escape_down'] = n_exc*a*dn
    out['line_continuum_absorbed'] = n_exc*a*cont
    out['branch_206um'] = n_exc*A1P_b/tot
    _collision_fates('2^1P', n_exc, pf, q, nu_pi, Epe, tot, f_ion, out, E)
    # 2^1S, fed also by the 2.06 um branch
    pf, q, nu_pi, Epe = losses('2^1S')
    tot = A1S + sum(pf.values()) + q + nu_pi
    n1S = P.get('2^1S', 0.0) + out['branch_206um']
    out['two_photon_decays'] = n1S*A1S/tot
    _collision_fates('2^1S', n1S, pf, q, nu_pi, Epe, tot, f_ion, out, E)
    # 2^3S
    pf, q, nu_pi, Epe = losses('2^3S')
    tot = A3S + sum(pf.values()) + q + nu_pi
    n3S = P.get('2^3S', 0.0)
    out['photon_M1'] = n3S*A3S/tot
    _collision_fates('2^3S', n3S, pf, q, nu_pi, Epe, tot, f_ion, out, E)
    if strict and out['unrated_partners']:
        raise ValueError('He(2^3S/2^1S/2^1P) de-excitation partners without'
                         ' an adopted rate: %s' % out['unrated_partners'])
    # energy ledger of the excitation (eV cm^-3 s^-1)
    E1P, E1S = E['2^1P'], E['2^1S']
    out['energy'] = dict(
        produced=energy_in,
        line_escape=(out['line_escape_up'] + out['line_escape_down'])*E1P,
        line_continuum=out['line_continuum_absorbed']*E1P,
        photon_206um=out['branch_206um']*(E1P - E1S),
        two_photon=out['two_photon_decays']*E1S,
        photon_M1=out['photon_M1']*E['2^3S'],
        collisional=out['_collisional_energy'],
    )
    out['energy']['residual'] = (energy_in - sum(
        v for k, v in out['energy'].items() if k != 'produced'))
    return out


def _collision_fates(level, n_exc, pf, q, nu_pi, Epe, tot, f_ion, out, E):
    """Penning (f_ion ionizing, 1 - f_ion non-ionizing heat), electron
    quenching (heat) and photoionization of n_exc excitations of a level;
    adds the level energy they take to out['_collisional_energy'] (for
    Penning ionization the level energy is the energy of the event
    He* + M -> He + M+ + e, degraded by the caller with B1)."""
    out.setdefault('_collisional_energy', 0.0)
    for sp, f in pf.items():
        rate = n_exc*f/tot
        out['penning_ions'][(level, sp)] = \
            out['penning_ions'].get((level, sp), 0.0) + f_ion*rate
        out['nonionizing_heat'] += (1.0 - f_ion)*rate*E[level]
        out['_collisional_energy'] += rate*E[level]
    out['quench_heat'] += n_exc*q/tot*E[level]
    out['_collisional_energy'] += n_exc*q/tot*E[level]
    if nu_pi > 0.0:
        out['photoionization_events'][level] = \
            out['photoionization_events'].get(level, 0.0) + n_exc*nu_pi/tot
        # the level energy goes into the He+ formed (with the photon's
        # 24.587 - E_level and the photoelectron's energy)
        out['_collisional_energy'] += n_exc*nu_pi/tot*E[level]
