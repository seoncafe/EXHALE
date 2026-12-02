"""Gas formation enthalpies at 0 K in native species order, erg per molecule."""
import sys
import numpy as np
from .data_tables import mechanism_neutral_composition
from .photodissociation_branches import enthalpies_0K


def formation_enthalpy(s):
    names = list(s['species'])
    gas = mechanism_neutral_composition()
    values = enthalpies_0K()
    if set(gas).difference(names) or set(gas).difference(values):
        raise ValueError('Missing neutral gas in the native state or 0 K table')
    particles = [name not in gas for name in names]
    if np.any(s['stoich'][:, particles]):
        raise ValueError('Neutral reaction contains a species outside the gas table')
    return np.array([values[n] * 1.602176634e-12 if n in gas else 0.0 for n in names])
