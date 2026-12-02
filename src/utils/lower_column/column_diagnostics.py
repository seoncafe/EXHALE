"""Diagnostics shared by the real-column run scripts.  Import-neutral: no
path manipulation and no driver import; the 0 K tables are passed in by the
caller from the driver tree it selected."""
import numpy as np

EV_ERG = 1.602176634e-12
TRACK = [('HCN', 99), ('CH2CO', 95), ('H2O', 99), ('NH3', 99), ('CH4', 99), ('OH', 99), ('H', 99),
         ('CO', 98)]


def formation_enthalpy(s, gas_names, enthalpies_eV):
    """0 K formation enthalpy [erg/molecule] in snapshot species order; gases
    from the driver's mechanism table, aerosols 0 (d2_pair.neutral_enthalpy
    rule, with the tables supplied by the caller)."""
    names = s['species'].tolist()
    gas = set(gas_names)
    if gas.difference(names) or gas.difference(enthalpies_eV):
        raise ValueError('Missing neutral gas in the native state or 0 K table')
    particles = [n not in gas for n in names]
    if np.any(s['stoich'][:, particles]):
        raise ValueError('Neutral reaction contains a species outside the gas table')
    return np.array([enthalpies_eV[n]*EV_ERG if n in gas else 0. for n in names])


def atomization_energy(s, h0):
    """0 K atomization energy [erg/molecule]: sum of the atoms' formation
    enthalpies minus the molecule's; 0 for aerosols."""
    names = s['species'].tolist()
    comp = s['composition'][:, :len(names)]
    h_atom = np.array([h0[names.index(a)] if a in names else 0. for a in s['atoms'].tolist()])
    gas = np.array([not n.endswith('aer') for n in names])
    return np.where(gas, comp.T @ h_atom - h0, 0.)
