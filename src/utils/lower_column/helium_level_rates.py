"""Loss channels of the He levels 2^3S, 2^1S, 2^1P at one node (DESIGN
rev8 B5, with the adopted choices stated below).

Every channel is a first-order loss frequency [s^-1] of the level with a
named outcome; the column driver turns the branching into level
transfers, ion seeds, photons and heat.  Nothing is defaulted: a partner
present at the node without an adopted rate refuses.

Radiative (NIST ASD A values, data_tables.helium_radiative_data; 2^1S
two-photon total of Drake 1986):
  2^3S -> 1^1S  M1 photon 19.82 eV;  2^1S -> 1^1S two photons;
  2^1P -> 1^1S  58.4 nm resonance photon (transferred by the column's CRD
                line transfer); 2^1P -> 2^1S 2.06 um photon + a 2^1S.
Heavy-particle de-excitation:
  2^3S + H, 2^3S + H2: the wind's definitions (wind_helium_rates:
    ioniz_HeI23S_H, ioniz_HeI23S_H2), total split by
    f_penning_HeI23S (read from Cool_coeff.f90, 0.9) into Penning
    ionization (He + H+ + e; He + H2+ + e) and associative ionization
    (HeH+ + e; HeH+ + H + e).  Below 200 K (He*+H) the rate at 200 K is
    used (adopted choice, edge value, 0.5x/2x sensitivity
    through edge_rate_scale); He*+H2 holds its 273 K value below 273 K
    (the edge rule written in its Fortran definition).
  2^1S + H: Movre et al. 1994 through the Garcia Munoz 2025 network fit
    (Penning H+ 0.9, associative HeH+ 0.1 of the total; adopted
    choice), edge value outside its 100-30000 K fit range;
  2^1P + H: 0 (no published rate; adopted choice), with the
    gas-kinetic estimate he21p_h_quenching_gas_kinetic_estimate reported
    (a geometric size, not a proven bound);
  every other pair: the adopted table (data_collection/penning_adopted.txt)
    with the ionization fraction f_ion (1 adopted; 0.5 sensitivity), the
    non-ionizing part a named excitation-transfer energy.  A row flagged
    products_dropped (He(2^3S, 2^1S, 2^1P) + C2H2; C2H2+ is outside the
    ion set) is one channel 'dropped_quench': the level returns to ground
    He and its whole excitation energy is a named dropped term.  The table's
    2^3S + H2 row is replaced by the wind definition (one definition).
Electron collisions (2^3S only; wind definitions, wind_helium_rates):
  q31g  2^3S -> 1^1S superelastic (heat + E(2^3S));
  q31a  2^3S -> 2^1S (heat - 0.796 eV), q31b  2^3S -> 2^1P (heat -
        1.398 eV): level transfers with their electron energy cost;
  q_s   2^3S -> singlets n >= 3 (heat - E_s), cascading to the singlet end
        level with a cascade photon;
  ionization 2^3S + e -> He+ + 2e (heat - (I_He - E(2^3S))).
  Below 1000 K (the lower end of every one of these definitions) the value
  at 1000 K is used (adopted choice, edge value, 0.5x/2x
  sensitivity through edge_rate_scale).
  He(2^1S), He(2^1P) electron quenching: 0 (adopted choice);
  singlet_quenching_gas_kinetic_estimate gives the gas-kinetic electron-impact
  estimate reported with every result.
Photoionization of the levels: by the stellar field (frequencies and
photon energies supplied by the caller for every populated level; a
missing entry refuses) and by the column's own photons (the level is an
absorber of the column transfer with its cross section; a missing cross
section of a populated level refuses).  sigma_HeI23S is the wind's
definition (cross_sec.f90), read here.
"""
import math

import numpy as np

from . import data_tables as dt
from . import garcia_munoz_network as gmn
from . import recombination_levels as rl
from . import wind_helium_rates as w

E_LEVEL = {'2^3S': 19.819614525, '2^1S': 20.615774823,
           '2^1P': 21.2180227112}       # eV, NIST ASD (Ek of the lines)
LEVELS = ('2^3S', '2^1S', '2^1P')
EDGE_ELECTRON_K = 1000.0
EDGE_HE_H_K = 200.0
A0_CM = 5.29177210903e-9                # Bohr radius [cm] (CODATA 2018)

_VF23 = None


def _sigma23_params():
    global _VF23
    if _VF23 is None:
        body = w._function_body(rl._X, 'sigma_HeI23S')
        names = ('E0A', 's0A', 'yaA', 'PA', 'ywA', 'y0A', 'y1A', 'EthB',
                 'E0B', 's0B', 'yaB', 'PB', 'ywB', 'y0B', 'y1B')
        _VF23 = {n: w._parameter(body, n) for n in names}
        hp_eV = w._parameter(rl._P, 'hp_eV')
        _VF23['x3'] = math.log10(hp_eV*rl.c_light/(357.340e-8))
        _VF23['x4'] = math.log10(hp_eV*rl.c_light/(271.940e-8))
    return _VF23


def sigma_HeI23S(E):
    """The wind's He(2^3S) photoionization cross section [cm^2]."""
    p = _sigma23_params()
    EthA = w.e_th_HeTR
    A = (p['E0A'], p['s0A'], p['yaA'], p['PA'], p['ywA'], p['y0A'],
         p['y1A'])
    B = (p['E0B'], p['s0B'], p['yaB'], p['PB'], p['ywB'], p['y0B'],
         p['y1B'])
    if E <= 0.0:
        return 0.0
    lE = math.log10(E)
    if lE <= p['x3']:
        s = rl.sigma_VFKY96(E, EthA, *A)
    elif lE >= p['x4']:
        s = rl.sigma_VFKY96(E, p['EthB'], *B)
    else:
        y3 = math.log10(rl.sigma_VFKY96(10**p['x3'], EthA, *A))
        y4 = math.log10(rl.sigma_VFKY96(10**p['x4'], p['EthB'], *B))
        s = 10**((y4 - y3)/(p['x4'] - p['x3'])*(lE - p['x3']) + y3)
    return 1e-18*s


def _edge(fn, T, T_edge, scale):
    """Rate at T, or (adopted choice) the rate at the lower
    edge of its published range times scale when T is below it."""
    if T < T_edge:
        return fn(T_edge)*scale, True
    return fn(T), False


def electron_channels(T, n_e, edge_rate_scale=1.0):
    """[(name, frequency [s^-1], outcome)] of 2^3S by electron impact."""
    E3 = E_LEVEL['2^3S']
    I_he = w.e_th_HeI
    out = []
    used_edge = False
    for name, fn, oc in (
            ('q31g', w.deexcitation_rate_HeI_23S_11S,
             dict(heat=E3)),
            ('q31a', w.excitation_rate_HeI_23S_21S,
             dict(heat=-(E_LEVEL['2^1S'] - E3), level='2^1S')),
            ('q31b', w.excitation_rate_HeI_23S_21P,
             dict(heat=-(E_LEVEL['2^1P'] - E3), level='2^1P')),
            ('q_singlets_n3', w.excitation_rate_HeI_23S_singlets_n3,
             dict(heat=-w._N3[0]*w.kb_eV, cascade_from=E3 + w._N3[0]*w.kb_eV)),
            ('electron_ionization', w.ionization_rate_HeI_23S,
             dict(heat=-(I_he - E3), ion='He+'))):
        k, e = _edge(fn, T, EDGE_ELECTRON_K, edge_rate_scale)
        used_edge = used_edge or e
        out.append((name, k*n_e, oc))
    return out, used_edge


def heavy_channels(level, n, T, f_ion=1.0, table=None, edge_rate_scale=1.0,
                   strict=True):
    """[(name, frequency [s^-1], outcome)] of a level with the neutrals.
    outcome: dict(kind='penning', partner, ion, fragments, extra_neutrals)
    or dict(kind='nonionizing', partner)."""
    table = table if table is not None else dt.penning_rate_table()
    rows = {r['partner']: r for r in table if r['level'] == level}
    out = []
    unrated = []
    used_edge = False
    for sp, dens in sorted(n.items()):
        if sp == 'He' or not dens > 0.0:
            continue
        if level == '2^3S' and sp in ('H', 'H2'):
            if sp == 'H':
                k, e = _edge(w.ioniz_HeI23S_H, T, EDGE_HE_H_K,
                             edge_rate_scale)
                used_edge = used_edge or e
                assoc = dict(kind='penning', partner='H', ion='HeH+',
                             fragments=(), extra_neutrals=('He',))
                penn = dict(kind='penning', partner='H', ion='H+',
                            fragments=(), extra_neutrals=())
            else:
                k = w.ioniz_HeI23S_H2(T)
                assoc = dict(kind='penning', partner='H2', ion='HeH+',
                             fragments=('H',), extra_neutrals=('He',))
                penn = dict(kind='penning', partner='H2', ion='H2+',
                            fragments=(), extra_neutrals=())
            fp = w.f_penning_HeI23S
            out.append(('penning:%s' % sp, fp*k*dens, penn))
            out.append(('associative:%s' % sp, (1.0 - fp)*k*dens, assoc))
            continue
        if level == '2^1S' and sp == 'H':
            # Movre et al. 1994 through the Garcia Munoz 2025 network fit
            # (lines 200, 201; adopted choice): Penning H+ and
            # associative HeH+; edge value outside 100-30000 K, scaled
            kp, e1 = gmn.rate('He21S_H_penning', T)
            ka, e2 = gmn.rate('He21S_H_associative', T)
            sc = edge_rate_scale if (e1 or e2) else 1.0
            used_edge = used_edge or e1 or e2
            out.append(('penning:H', sc*kp*dens,
                        dict(kind='penning', partner='H', ion='H+',
                             fragments=(), extra_neutrals=())))
            out.append(('associative:H', sc*ka*dens,
                        dict(kind='penning', partner='H', ion='HeH+',
                             fragments=(), extra_neutrals=('He',))))
            continue
        if level == '2^1P' and sp == 'H':
            # no published rate: 0 (adopted choice); the
            # gas-kinetic estimate he21p_h_quenching_gas_kinetic_estimate is
            # reported with every result
            continue
        if sp not in rows:
            unrated.append(sp)
            continue
        k = dt.penning_rate_coefficient(rows[sp], T)
        if dt.check_penning_row(rows[sp]):
            # products not carried: the whole quenching, f_ion not applied
            out.append(('dropped_quench:%s' % sp, k*dens,
                        dict(kind='dropped_quench', partner=sp)))
            continue
        out.append(('penning:%s' % sp, f_ion*k*dens,
                    dict(kind='penning', partner=sp, ion=sp + '+',
                         fragments=(), extra_neutrals=())))
        if f_ion < 1.0:
            out.append(('nonionizing:%s' % sp, (1.0 - f_ion)*k*dens,
                        dict(kind='nonionizing', partner=sp)))
    if strict and unrated:
        raise ValueError('He(%s) de-excitation partners without an adopted'
                         ' rate: %s' % (level, unrated))
    return out, used_edge


def unrated_partners(level, n, table=None):
    """Neutrals present (n > 0, not He) without an adopted rate with the
    level (the wind definitions for 2^3S + H, H2 count as adopted)."""
    table = table if table is not None else dt.penning_rate_table()
    rated = {r['partner'] for r in table if r['level'] == level}
    if level == '2^3S':
        rated |= {'H', 'H2'}
    if level in ('2^1S', '2^1P'):
        rated |= {'H'}      # 2^1S: Movre 1994 fit; 2^1P: 0 by decision
    return sorted(sp for sp, d in n.items()
                  if sp != 'He' and d > 0.0 and sp not in rated)


def radiative_channels(level):
    rad = dt.helium_radiative_data()
    if level == '2^3S':
        return [('M1', rad['He_2_3S_1_1S']['A'], dict(kind='M1'))]
    if level == '2^1S':
        return [('two_photon', dt.TWO_PHOTON_TOTAL, dict(kind='two_photon'))]
    return [('resonance_584', rad['He_2_1P_1_1S']['A'],
             dict(kind='line584')),
            ('branch_206um', rad['He_2_1P_2_1S']['A'],
             dict(kind='branch206', level='2^1S'))]


def he21p_h_quenching_gas_kinetic_estimate(T, n_H):
    """Gas-kinetic estimate [s^-1] of He(2^1P) + H de-excitation (a
    geometric size, not a proven bound; adopted choice: rate 0,
    this estimate reported): n_H pi
    (r_He* + r_H)^2 <v_rel>, the hydrogenic mean radii 5 a0 (He 2p) and
    1.5 a0 (H 1s), <v_rel> the Maxwellian mean relative speed of He and
    H."""
    if not (math.isfinite(T) and T > 0.0 and math.isfinite(n_H)
            and n_H >= 0.0):
        raise ValueError('T %r or n_H %r out of domain' % (T, n_H))
    r = (5.0 + 1.5)*A0_CM
    mu = 4.002602*1.00794/(4.002602 + 1.00794)*1.66053906660e-24
    v = math.sqrt(8.0*1.380649e-16*T/(math.pi*mu))
    return n_H*math.pi*r*r*v


def singlet_quenching_gas_kinetic_estimate(level, T, n_e):
    """Gas-kinetic electron-impact estimate [s^-1] of the quenching of
    He(2^1S) or He(2^1P), a geometric size, not a proven bound (adopted
    choice: rate 0, this estimate reported): n_e pi <r>^2 <v_e>, <r> the hydrogenic mean radius of the
    n = 2 electron (3n^2 - l(l+1))/2 a0 (6 a0 for 2s, 5 a0 for 2p), <v_e>
    the Maxwellian mean speed."""
    r = {'2^1S': 6.0, '2^1P': 5.0}[level]*A0_CM
    v = math.sqrt(8.0*1.380649e-16*T/(math.pi*9.1093837015e-28))
    return n_e*math.pi*r*r*v
