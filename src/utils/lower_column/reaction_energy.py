"""Reaction heat of the ion chain by Hess's law at 0 K (DESIGN rev8 B3).

One energy reference: every reaction energy is
    -dH_r(0 K) = sum dfH0(reactants) - sum dfH0(products)
with the ATcT v1.228 0 K enthalpies of formation (ions included; at 0 K
the free electron and the photon are 0).  The sensible enthalpy of the gas
at the local T is the gas's own thermal energy, carried by the column
energy balance, not by this ledger.

Local ledger at a node (the rev6 correction, kept in rev8): every photon
EMITTED at the node is subtracted there with its full energy; a photon
ABSORBED at a node is a new injection there (B3a).  So the heat of a
radiative reaction (radiative recombination, radiative attachment) at
its node is -dH_r - E_photon = -E_kin of the captured electron: the
photon takes the reaction energy plus that kinetic energy, which leaves
the gas.  For a Maxwellian electron gas and a rate coefficient k(T), the
mean kinetic energy of the captured electrons is
    <E_kin> = k_B T (3/2 + d ln k / d ln T),
which for the Kooij form k = alpha (T/300)^beta exp(-gamma/T) is
k_B T (3/2 + beta + gamma/T).
"""
import os
import re

from .data_tables import DATA, K_B_EV, enthalpies_of_formation_0K

KIDA_SUBSET = os.path.join(DATA, 'kida_subset.txt')


def kida_subset_reactions(path=KIDA_SUBSET):
    """{reaction id: dict(reactants, products, alpha, beta, gamma,
    formula)} for every row of kida_subset.txt.  Ids: 'kida2024:L<line>'
    for KIDA rows, 'estimate_MN:<cation>+<anion>' for the generic
    mutual-neutralization estimates (the ids the B2 reader uses)."""
    out = {}
    for line in open(path):
        if '|' not in line or line.startswith('#'):
            continue
        f = [x.strip() for x in line.split('|')]
        if f[0] == 'ESTIMATE_MN':
            lhs, rhs = f[1].split('->')
            react = [x.strip() for x in lhs.split(' + ')]
            a, b, g = (float(x) for x in f[2].split())
            # the B2 reader's id: comma-joined sorted reactants
            rid = 'estimate_MN:' + ','.join(sorted(set(react)))
            formula = 3
        else:
            if not re.match(r'^\d+$', f[0]):
                continue
            lhs, rhs = f[1].split('->')
            react = [x.strip() for x in lhs.split(' + ')]
            a, b, g = (float(x) for x in f[2].split())
            formula = int(f[5].split()[0])
            rid = 'kida2024:L%d' % int(f[0])
        prod = [x.strip() for x in rhs.split(' + ')]
        out[rid] = dict(reactants=react, products=prod, alpha=a, beta=b,
                        gamma=g, formula=formula)
    return out


def reaction_energy_eV(reactants, products, dfH0=None):
    """-dH_r(0 K) [eV]: the energy a reaction releases at 0 K.  A species
    without a 0 K enthalpy raises KeyError (the caller refuses)."""
    h = dfH0 if dfH0 is not None else enthalpies_of_formation_0K()
    missing = [s for s in list(reactants) + list(products) if s not in h]
    if missing:
        raise KeyError('no 0 K enthalpy of formation for %s' % missing)
    return sum(h[s] for s in reactants) - sum(h[s] for s in products)


def captured_electron_energy_eV(rx, T):
    """Mean kinetic energy [eV] of the electrons captured in a reaction
    with a Kooij rate coefficient (formula 3), Maxwellian at T."""
    if rx['formula'] != 3:
        raise ValueError('captured-electron energy needs a Kooij rate')
    return K_B_EV*T*(1.5 + rx['beta'] + rx['gamma']/T)


def is_radiative(rx):
    return 'Photon' in rx['products']


def chain_heat_at_node(reaction_rates, reactions, T, dfH0=None):
    """Local heat [eV cm^-3 s^-1] and emitted photon power [eV cm^-3 s^-1]
    of the ion chain at one node, from the individual reaction rates
    [cm^-3 s^-1] (B2 result).  Returns dict(heat, photon_power,
    photon_lines) with photon_lines = [(reaction id, rate, E_photon)]."""
    h = dfH0 if dfH0 is not None else enthalpies_of_formation_0K()
    heat = 0.0
    photon_power = 0.0
    lines = []
    for rid, rate in reaction_rates.items():
        if rate == 0.0:
            continue
        rx = reactions[rid]
        dE = reaction_energy_eV(rx['reactants'], rx['products'], h)
        if is_radiative(rx):
            Ekin = captured_electron_energy_eV(rx, T) \
                if 'e-' in rx['reactants'] else 0.0
            Eph = dE + Ekin
            photon_power += rate*Eph
            heat -= rate*Ekin
            lines.append((rid, rate, Eph))
        else:
            heat += rate*dE
    return dict(heat=heat, photon_power=photon_power, photon_lines=lines)


def neutral_enthalpy_change(tendencies, dfH0=None):
    """sum over neutrals of (net production rate) x dfH0 [eV cm^-3 s^-1]:
    the chemical energy stored in (positive) or released from the
    neutral composition."""
    h = dfH0 if dfH0 is not None else enthalpies_of_formation_0K()
    missing = [s for s in tendencies if s not in h]
    if missing:
        raise KeyError('no 0 K enthalpy of formation for %s' % missing)
    return sum(r*h[s] for s, r in tendencies.items())


def from_reader_reaction(r):
    """Energy record from a codex_ion_kinetics Reaction dataclass
    (stoichiometric mappings expanded with their multiplicities; the
    reader's mechanism names are mapped back to the 0 K table's names)."""
    back = {'CH2CO': 'H2CCO', 'C2H': 'CCH'}
    exp = lambda d: [back.get(k, k) for k, n in d.items() for _ in range(n)]
    law = {'Kooij': 3, 'ionpol1': 4, 'ionpol2': 5}.get(r.law, 0)
    a, b, g = (tuple(r.parameters) + (0.0, 0.0, 0.0))[:3]
    return dict(id=r.identifier, reactants=exp(r.reactants),
                products=exp(r.products), alpha=a, beta=b, gamma=g,
                formula=law)
