"""Material stoichiometry and fixed-temperature ion reaction coefficients.

Radiation injections are supplied separately. Neutral tendencies here
contain only the reactions explicitly supplied to the ion kinetics.
"""
from dataclasses import dataclass
import math
from numbers import Real


@dataclass(frozen=True)
class Species:
    charge: int
    elements: dict


@dataclass(frozen=True)
class Reaction:
    identifier: str
    reactants: dict
    products: dict
    law: str
    parameters: tuple
    Tmin_K: float
    Tmax_K: float
    source: str
    source_line: int
    frequency_key: str = ''
    temperature_policy: str = 'published_range'
    other_temperature_fits: tuple = ()


def nonnegative(value, name):
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(name+' must be a real number')
    value = float(value)
    if not math.isfinite(value) or value < 0:
        raise ValueError(name+' must be finite and nonnegative')
    return value


def validate_stoichiometry(reaction, species):
    """Photon is a zero-charge, zero-atom product, never a reactant."""
    if not reaction.identifier or not reaction.source or reaction.source_line <= 0:
        raise ValueError('Reaction identity and source location are required')
    totals = []
    order = 0
    for side, sign in ((reaction.reactants, -1), (reaction.products, 1)):
        if not side:
            raise ValueError('Both reaction sides must be explicit')
        atoms = {}; charge = 0
        for name, count in side.items():
            if type(count) is not int or count <= 0:
                raise ValueError('Stoichiometric counts must be positive integers')
            if name == 'Photon':
                if sign < 0:
                    raise ValueError('Use an external photochemical frequency for photon absorption')
                continue
            if name not in species:
                raise ValueError('Unknown reaction species: '+name)
            sp = species[name]
            if type(sp.charge) is not int or sp.charge not in (-1, 0, 1):
                raise ValueError('Only neutral and singly charged species are supported')
            charge += count*sp.charge
            for element, number in sp.elements.items():
                if type(number) is not int or number <= 0:
                    raise ValueError('Atomic counts must be positive integers')
                atoms[element] = atoms.get(element, 0)+count*number
            if sign < 0:
                order += count
        totals.append((charge, atoms))
    if totals[0] != totals[1]:
        raise ValueError('Reaction violates charge or element conservation: '+reaction.identifier)
    if order not in (1, 2, 3):
        raise ValueError('Only one-body, two-body, and three-body reactions are supported')
    return order


# Adopted: evaluate these KIDA formulas above their
# published upper temperature, and report that use at the local temperature.
# Grouped by the actual published interval to check the identity of each fit.
KIDA_EXTENDED_INTERVALS = {
    (10, 280): (
        659, 830, 831, 833, 834, 1052, 1053, 1060, 1061, 1062, 1069, 1079,
        1089, 1090, 1188, 1189, 1190, 1191, 1313, 1314, 1315, 1316, 1317, 1318,
        1349, 1407, 1408, 1507, 1508, 1517, 1518, 1604, 1605, 1609, 1645, 1652,
        1813, 1876, 1881, 1897, 1899, 2016, 2019, 2021, 2347, 2366, 2376, 2406,
        2479, 2524, 2525, 2528, 2540, 2548, 2763, 2860, 2864, 2900, 2901, 2903,
        2923, 3000, 3001, 3002, 3003, 3004, 3013, 3034, 3064, 3174, 3237, 3368,
        3369, 3370, 3382, 3396, 3426, 3436, 3437, 3438, 3439, 3440, 3451, 3452,
        3453, 3492, 3503, 3504, 3675, 3681, 3683, 3903, 3904, 3905, 3906, 4023,
        4027, 4417, 4433, 4437, 5764, 5765, 5766, 5772, 5773, 5791, 5793, 5795,
        5798, 5804, 5807, 5813, 5819, 5827, 5859, 5887, 5979, 6018, 6019, 6020,
        6027, 6028, 6038, 6112, 6123, 6140, 6172, 6173, 6175, 6220, 6222, 6245,
        6246, 6258, 6262, 6265, 6297, 6299, 6376, 6410, 6411, 6412, 6950, 6951,
        7100, 7101, 7102, 7103, 7105, 7106, 7107, 7108, 7109, 7111, 7112, 7113,
        7114, 7131, 7132, 7133, 7134, 7187, 7259, 7260, 7261, 7262, 7263, 7365,
        7367, 7368, 7376, 7377, 7381, 7404, 7405, 7406, 7411, 7416, 7417, 7418,
        7426, 7437, 7454, 7455, 7647, 7649, 7677, 7678, 7679, 7680, 7681, 7729,
        7730, 7797, 7798, 7816, 7817, 7818,
    ),
    (10, 300): (
        2382, 2383, 3579, 7704, 7705, 7706, 7707,
    ),
    (8, 163): (
        2981,
    ),
    (10, 50): (
        7011,
    ),
    (10, 298): (
        6952, 7012,
    ),
    (100, 300): (
        7425, 7432,
    ),
}
KIDA_EXTENSION_RANGE = {line: interval for interval, lines in KIDA_EXTENDED_INTERVALS.items()
                        for line in lines}
KIDA_FORMULA_ABOVE_RANGE_LINES = frozenset(KIDA_EXTENSION_RANGE)
# For both members, bind the published intervals and the upper fit identifier.
EXTENDED_FAMILIES = {
    line: (lower, upper)
    for lower, upper in ((7424, 7425), (7431, 7432))
    for line in (lower, upper)
}


def selected_temperature_fit(reaction, temperature_K):
    """Return (row id, evaluation T, status) for the published fit family.

    Only adjacent intervals separated by at most 1 K use a nearest endpoint.
    At the midpoint the lower-temperature fit supplies its upper endpoint.
    """
    T = nonnegative(temperature_K, 'temperature_K')
    if T <= 0:
        raise ValueError('temperature_K must be positive')
    line = reaction.source_line
    if line in EXTENDED_FAMILIES and reaction.other_temperature_fits:
        lower, upper = EXTENDED_FAMILIES[line]
        low_id, high_id = f'kida2024:L{lower}', f'kida2024:L{upper}'
        family = {(reaction.identifier, reaction.Tmin_K, reaction.Tmax_K),
                  *reaction.other_temperature_fits}
        expected_policy = 'formula_above_published_range' if line == upper else 'published_range'
        if (reaction.temperature_policy != expected_policy
                or family != {(low_id, 10, 99), (high_id, 100, 300)}
                or reaction.identifier != f'kida2024:L{line}' or reaction.law != 'Kooij'):
            raise ValueError('Invalid KIDA temperature family: '+reaction.identifier)
        if T > 300:
            return high_id, T, 'outside stated range'
    if reaction.temperature_policy == 'formula_above_published_range':
        if (KIDA_EXTENSION_RANGE.get(line) != (reaction.Tmin_K, reaction.Tmax_K)
                or reaction.identifier != f'kida2024:L{line}' or reaction.law != 'Kooij'
                or bool(reaction.other_temperature_fits) != (line in EXTENDED_FAMILIES)):
            raise ValueError('Unauthorized KIDA temperature extension: '+reaction.identifier)
        if T > reaction.Tmax_K:
            return reaction.identifier, T, 'outside stated range'
    intervals = [(reaction.identifier, reaction.Tmin_K, reaction.Tmax_K),
                 *reaction.other_temperature_fits]
    intervals.sort(key=lambda interval: interval[1])
    for identifier, lo, hi in intervals:
        if lo <= T <= hi:
            return identifier, T, 'inside'
    for lower, upper in zip(intervals, intervals[1:]):
        a, b = lower[2], upper[1]
        if a < T < b and b-a <= 1.:
            if T <= a+(b-a)/2:
                return lower[0], a, 'between published fits'
            return upper[0], b, 'between published fits'
    return None, None, 'outside stated range'


def extended_reaction_ids(reactions, temperature_K):
    """Active catalog identifiers using the extrapolated formula at this level."""
    T = nonnegative(temperature_K, 'temperature_K')
    if T == 0:
        raise ValueError('temperature_K must be positive')
    return tuple(r.identifier for r in reactions
                 if r.temperature_policy == 'formula_above_published_range'
                 and selected_temperature_fit(r, T) == (r.identifier, T, 'outside stated range'))


def temperature_fit_status(reaction, temperature_K):
    """Report the adopted temperature treatment to the column."""
    if reaction.temperature_policy == 'formula_above_published_range':
        return selected_temperature_fit(reaction, temperature_K)[2]
    if reaction.other_temperature_fits:
        chosen, _, status = selected_temperature_fit(reaction, temperature_K)
        if chosen == reaction.identifier and status == 'between published fits':
            return status
    # The coefficient evaluator enforces applicability on reachable reactions.
    return 'inside'


def _base_coefficient(reaction, temperature_K, photochemical_rates=None):
    """Return the coefficient for reaction order 1, 2, or 3.

    Units are s^-1, cm^3 s^-1, or cm^6 s^-1, respectively.

    KIDA formula numbers 3, 4, 5 correspond to Kooij, ionpol1, ionpol2.
    Wakelam et al. 2024, A&A 689 A63, section 2.2 equations (1)/(2),
    explicitly defines alpha as branching fraction, beta as Langevin
    coefficient and gamma as x at 300 K. The rounded published constants
    are used without re-expanding the 2012 expression.
    The adopted temperature policy is attached to each KIDA record.
    """
    T = nonnegative(temperature_K, 'temperature_K')
    lo = nonnegative(reaction.Tmin_K, 'Tmin_K')
    hi = nonnegative(reaction.Tmax_K, 'Tmax_K')
    if T <= 0 or lo <= 0 or hi < lo:
        raise ValueError('Invalid temperature or rate range: '+reaction.identifier)
    if reaction.temperature_policy == 'constant_300K_unknown':
        expected = {840: 4.8e-9, 4734: 1.e-9}
        line = reaction.source_line
        if (line not in expected or reaction.identifier != 'kida2024:L'+str(line)
                or reaction.law != 'Kooij' or tuple(reaction.parameters) != (expected[line], 0., 0.)
                or lo != 300. or hi != 300.):
            raise ValueError('Unauthorized constant-temperature exception')
        # User decision: temperature dependence unknown. Caller records
        # this policy and evaluates 0.5x/2x sensitivity separately.
        return expected[line]
    if reaction.temperature_policy not in ('published_range', 'formula_above_published_range'):
        raise ValueError('Unknown temperature policy')
    if not lo <= T <= hi:
        # The extraction can contain several disjoint fits to one KIDA
        # reaction number. This row contributes zero inside a sibling fit.
        chosen, endpoint, _ = selected_temperature_fit(reaction, T)
        if chosen is None:
            raise ValueError('Temperature outside rate validity: '+reaction.identifier)
        if chosen != reaction.identifier:
            return 0.
        T = endpoint
    if reaction.law == 'external':
        counts = reaction.reactants
        if (not counts or 'Photon' in counts
                or any(type(n) is not int or n <= 0 for n in counts.values())
                or sum(counts.values()) != 1):
            raise ValueError('External frequency requires exactly one material reactant')
        if photochemical_rates is None or reaction.frequency_key not in photochemical_rates:
            raise ValueError('Missing local photochemical rate: '+reaction.frequency_key)
        return nonnegative(photochemical_rates[reaction.frequency_key], 'photochemical rate')
    p = reaction.parameters
    if any(isinstance(x, bool) or not isinstance(x, Real) or not math.isfinite(x) for x in p):
        raise ValueError('Rate parameters must be finite real numbers')
    if reaction.law == 'constant' and len(p) == 1:
        value = p[0]
    elif reaction.law in ('Kooij', 'ionpol1', 'ionpol2') and len(p) == 3:
        a, b, g = p
        if reaction.law == 'Kooij':
            value = a*(T/300.)**b*math.exp(-g/T)
        elif reaction.law == 'ionpol1':
            value = a*b*(0.62+0.4767*g*math.sqrt(300./T))
        else:
            value = a*b*(1.+0.0967*g*math.sqrt(300./T)+g*g*300./(10.526*T))
    else:
        raise ValueError('Unsupported rate law or parameter count')
    return nonnegative(value, 'reaction coefficient')


def validate_rate_scales(rate_scales, reaction_ids):
    """Validate dimensionless rate sensitivities against the active catalog.

    A zero scale disables an event only for that sensitivity calculation;
    it does not bypass data validity or authorize a different rate law.
    """
    if rate_scales is None:
        return {}
    if not isinstance(rate_scales, dict):
        raise ValueError('rate_scales must map reaction identifiers to factors')
    unknown = set(rate_scales) - set(reaction_ids)
    if unknown:
        raise ValueError('Unknown rate scale identifiers: '+repr(sorted(unknown, key=str)))
    return {key: nonnegative(value, 'rate scale '+str(key))
            for key, value in rate_scales.items()}


def coefficient(reaction, temperature_K, photochemical_rates=None, *,
                rate_scales=None, reaction_ids=None):
    """Evaluate the adopted coefficient, then apply its explicit sensitivity.

    Units are s^-1, cm^3 s^-1, or cm^6 s^-1 for reaction orders 1, 2, or 3.
    With no catalog supplied, only this reaction may have a scale. A scale
    mapping for several reactions requires their active catalog in reaction_ids;
    all keys and the evaluated reaction must belong to that catalog.
    """
    catalog = {reaction.identifier} if reaction_ids is None else set(reaction_ids)
    if reaction.identifier not in catalog:
        raise ValueError('Evaluated reaction is absent from the active catalog')
    scales = validate_rate_scales(rate_scales, catalog)
    value = _base_coefficient(reaction, temperature_K, photochemical_rates)
    return nonnegative(value*scales.get(reaction.identifier, 1.),
                       'scaled reaction coefficient')


def solve_ion_kinetics(*, cation_sources, anion_sources, neutral_densities,
                       temperature_K, species, reactions, photochemical_rates=None,
                       rate_coefficient=None, rate_scales=None,
                       relative_tolerance=1e-10, max_evaluations=10000):
    """Solve fixed-source, charge-neutral ion kinetics at one atmospheric level."""
    from .ion_kinetics import steady_ions
    return steady_ions(cation_sources, anion_sources, neutral_densities,
                       temperature_K, species, reactions, photochemical_rates,
                       rate_coefficient, rate_scales, relative_tolerance,
                       max_evaluations)
