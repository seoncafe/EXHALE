"""Ions, anions, neutral changes, excitations and direct heat per absorbed
photon (DESIGN rev8 B1), from the Spencer-Fano degradation of the
photoelectron (src/utils/electron_degradation_spencer_fano.py, read-only
import; its he_photon_recycling option is off and recorded: the He
photons are transferred by B3a/B5 instead).

Per absorbed photon of energy E in the photoionisation channel of absorber
M: the primary event M + hv -> X+ + fragments + e(E_pe) with E_pe = E -
W_prim, W_prim the 0 K energy of that event from the ATcT enthalpies;
then the photoelectron's record at E_pe.  E_pe <= 0 (photon at or below
the threshold) is handled before Solution.record (which divides by E0):
one primary ion, no photoelectron.

Energy of one absorbed photon (closes exactly):
  E = W_prim + [direct heat + secondary ionization energy + excitation
                + chemical energy of the record](E_pe) (+ record closure)
The record's ionization energies are its own threshold constants (I_H,
I_HE, I_H2, I_H2_DI); the 0 K energies of the same events from ATcT differ
by < 1 meV (H2: 15.4258 against 15.4254 eV) and the difference is listed
separately (threshold_offset).
"""
import os
import sys

import numpy as np

from .data_tables import enthalpies_of_formation_0K

import electron_degradation_spencer_fano as sf   # noqa: E402

HEAT_KEYS = ('heat_coulomb', 'heat_recoil', 'heat_thermalized',
             'heat_fragments', 'E_rot_H2', 'E_vib_H2')
ION_ENERGY_KEYS = ('E_ion_HI', 'E_ion_HeI', 'E_ion_He23S', 'E_ion_H2',
                   'E_ion_H2_diss', 'E_ion_HI_by_He_photons')
EXCITATION_KEYS = ('E_exc_H', 'E_exc_He_singlet', 'E_exc_He_triplet',
                   'E_He23S_out', 'E_exc_H2_singlet',
                   'E_exc_H2_triplet_bound', 'E_exc_H_from_H2')
CHEMICAL_KEYS = ('E_diss_H2_chem', 'E_attach_chem')
HE_LEVEL_COUNTS = ('N_He_2_3S', 'N_He_2_3P', 'N_He_triplet_n3plus',
                   'N_He_2_1S', 'N_He_2_1P', 'N_He_singlet_n3plus')
H_LEVEL_COUNTS = ('N_H_2p', 'N_H_2s', 'N_H_n3', 'N_H_n4', 'N_H_n5plus')


def degradation_solution(n_HI, n_HeI, n_H2, n_e, T_e, E_max, dE=0.2):
    """Spencer-Fano solution for the node composition [cm^-3], with He
    photon recycling OFF (B5 owns the He photons) and no He(2^3S) target
    population (the metastables are B5's)."""
    gas = sf.Gas(n_HI=float(n_HI), n_HeI=float(n_HeI), n_H2=float(n_H2),
                 n_e=float(n_e), T_e=float(T_e), T_rot=float(T_e))
    opt = sf.Options(dE=float(dE), E_max=float(E_max),
                     he_photon_recycling=False)
    sol = sf.solve(gas, opt)
    sol.settings = dict(he_photon_recycling=False, dE=float(dE),
                        E_max=float(E_max))
    return sol


def primary_event_energy(absorber, ion, fragments, dfH0=None):
    """W_prim [eV]: 0 K energy of absorber -> ion + fragments + e."""
    h = dfH0 if dfH0 is not None else enthalpies_of_formation_0K()
    return h[ion] + sum(h[f] for f in fragments) - h[absorber]


def yields_per_photon(sol, E_photon, absorber, ion, fragments=(),
                      dfH0=None):
    """Everything one absorbed photon produces at a node (B1).

    Returns dict with
      cations {species: count}, anions {species: count},
      neutrals {species: net change}, he_levels {count key: count},
      h_levels {count key: count} (H excitation by the photoelectron),
      direct_heat, ionization_energy (secondary, record thresholds),
      excitation_energy {key: eV}, chemical_energy, W_prim [eV],
      threshold_offset [eV], closure (relative, of the record)."""
    h = dfH0 if dfH0 is not None else enthalpies_of_formation_0K()
    W = primary_event_energy(absorber, ion, fragments, h)
    E_pe = float(E_photon) - W
    cations = {ion: 1.0}
    anions = {}
    neutrals = {absorber: -1.0}
    for f in fragments:
        neutrals[f] = neutrals.get(f, 0.0) + 1.0
    out = dict(W_prim=W, E_pe=E_pe, direct_heat=0.0,
               ionization_energy=0.0,
               excitation_energy={k: 0.0 for k in EXCITATION_KEYS},
               chemical_energy=0.0,
               he_levels={k: 0.0 for k in HE_LEVEL_COUNTS},
               h_levels={k: 0.0 for k in H_LEVEL_COUNTS}, closure=0.0,
               threshold_offset=0.0)
    if E_pe < -1e-9:
        raise ValueError('photon below the 0 K threshold of %s -> %s'
                         % (absorber, ion))
    if E_pe <= 0.0:
        out.update(cations=cations, anions=anions, neutrals=neutrals)
        return out
    if E_pe > sol.E[-1]:
        raise ValueError('photoelectron energy %.3f eV above the solution'
                         ' range %.3f eV' % (E_pe, sol.E[-1]))
    r = sol.record(E_pe)
    if abs(r['N_ion_HI_by_He_photons']) > 0.0:
        raise RuntimeError('He photon recycling must be off')
    # secondary ions and the neutrals they consume or make
    add = lambda d, k, v: d.__setitem__(k, d.get(k, 0.0) + v)
    add(cations, 'H+', r['N_ion_HI'] + r['N_ion_H2_diss'])
    add(cations, 'He+', r['N_ion_HeI'] + r['N_ion_He23S'])
    add(cations, 'H2+', r['N_ion_H2'])
    add(anions, 'H-', r['N_H2_attach'])
    add(neutrals, 'H', -r['N_ion_HI'])
    add(neutrals, 'He', -r['N_ion_HeI'])
    # every H2 dissociation (N_H2_diss: excitation, DI, attachment)
    # consumes one H2 and makes two H atoms, less the H+ of DI and the H-
    # of attachment; H2 ionization consumes one H2
    n_diss = r['N_H2_diss']
    add(neutrals, 'H2', -(r['N_ion_H2'] + n_diss))
    add(neutrals, 'H', 2.0*n_diss - r['N_ion_H2_diss'] - r['N_H2_attach'])
    out['cations'] = {k: v for k, v in cations.items() if v != 0.0}
    out['anions'] = {k: v for k, v in anions.items() if v != 0.0}
    out['neutrals'] = {k: v for k, v in neutrals.items() if v != 0.0}
    out['direct_heat'] = sum(r[k] for k in HEAT_KEYS)
    out['ionization_energy'] = sum(r[k] for k in ION_ENERGY_KEYS)
    out['excitation_energy'] = {k: r[k] for k in EXCITATION_KEYS}
    out['chemical_energy'] = sum(r[k] for k in CHEMICAL_KEYS)
    out['he_levels'] = {k: r[k] for k in HE_LEVEL_COUNTS}
    out['h_levels'] = {k: r[k] for k in H_LEVEL_COUNTS}
    out['closure'] = r['closure']
    # record thresholds against the 0 K ATcT energies of the same events
    w0 = {'E_ion_HI': h['H+'] - h['H'], 'E_ion_HeI': h['He+'] - h['He'],
          'E_ion_H2': h['H2+'] - h['H2'],
          'E_ion_H2_diss': h['H+'] + h['H'] - h['H2']}
    cnt = {'E_ion_HI': r['N_ion_HI'], 'E_ion_HeI': r['N_ion_HeI'],
           'E_ion_H2': r['N_ion_H2'], 'E_ion_H2_diss': r['N_ion_H2_diss']}
    out['threshold_offset'] = sum(cnt[k]*w0[k] - r[k] for k in w0)
    return out


def energy_of_photon(y):
    """Sum of the energy terms of one photon (for the closure test)."""
    return (y['W_prim'] + y['direct_heat'] + y['ionization_energy']
            + sum(y['excitation_energy'].values()) + y['chemical_energy'])
