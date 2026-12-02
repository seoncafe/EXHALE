"""Chemical heating and closure on the native Photochem grid.

Input enthalpies are erg per molecule. Rates and tendencies are volumetric
on the source grid. Face fluxes are upward and in molecules per cm2 per s.
All inputs describe one accepted state.
"""

from collections import Counter
import hashlib
import math
import re

import numpy as np


def _array(value, shape, label, *, nonnegative=False):
    arr = np.asarray(value, dtype=float)
    if arr.shape != shape or not np.all(np.isfinite(arr)):
        raise ValueError(f'{label}: expected finite values with shape {shape}')
    if nonnegative and np.any(arr < 0):
        raise ValueError(f'{label}: negative values')
    return arr


def applied_source_hash(tendency):
    """Digest of the shape and canonical little-endian float64 values."""
    arr = np.asarray(tendency, dtype='<f8', order='C')
    digest = hashlib.sha256(repr(arr.shape).encode('ascii') + b'\n')
    digest.update(arr.tobytes())
    return digest.hexdigest()


def _sides(equation, arrow):
    left, right = equation.split(arrow)
    return tuple(Counter(token.strip() for token in
                         re.sub(r'\(\s*\+\s*M\s*\)', ' + M', side).strip().split('+'))
                 for side in (left, right))


def _weighted(matrix, weights):
    """Sum columns with compensation separately in each layer."""
    return np.array([math.fsum(row * weight) for row, weight in
                     zip(matrix, np.broadcast_to(weights, matrix.shape))])


def reaction_events(equations, mechanism_equations, species, density, coefficients):
    """Prepare indexed neutral reaction events from prepared Photochem arrays.

    The source mechanism equations are in YAML order. Runtime equations
    append generated reverse rows in input order. Repeated equations keep
    their own indices. Density is (layer, species) here.
    """
    species_index = {name: j for j, name in enumerate(species)}
    if len(species_index) != len(species) or {'hv', 'M'} & species_index.keys():
        raise ValueError('Expected unique material species')
    density = np.asarray(density, dtype=float)
    if density.ndim != 2 or density.shape[1] != len(species):
        raise ValueError('Expected layer by species densities')
    if np.any(density < 0) or not np.isfinite(density).all():
        raise ValueError('Densities must be finite and nonnegative')
    expected, reverse = [], []
    for j, eq in enumerate(mechanism_equations):
        reversible = '<=>' in eq
        lhs, rhs = _sides(eq, '<=>' if reversible else '=>')
        expected.append((lhs, rhs))
        if reversible:
            reverse.append(j)
    n_forward = len(expected)
    pairs = [(j, n_forward + k) for k, j in enumerate(reverse)]
    expected.extend((expected[j][1], expected[j][0]) for j in reverse)
    actual = [_sides(eq, '=>') for eq in equations]
    if actual != expected:
        raise ValueError('Photochem reaction indices disagree with the mechanism')
    events = _array(coefficients, (len(density), len(equations)),
                    'rate coefficients', nonnegative=True).copy()
    stoich = np.zeros((len(equations), len(species)), dtype=int)
    photon = np.zeros(len(equations), dtype=bool)
    radiative = np.zeros_like(photon)
    for j, (lhs, rhs) in enumerate(actual):
        photon[j] = bool(lhs['hv'])
        radiative[j] = bool(rhs['hv'])
        # sorted: the density product is rounded in this order; set order follows the hash seed
        for name in sorted((lhs.keys() | rhs.keys()) - {'M', 'hv'}):
            if name not in species_index:
                raise ValueError(f'Unknown species {name} in row {j}')
            k = species_index[name]
            stoich[j, k] = rhs[name] - lhs[name]
            for _ in range(lhs[name]):
                events[:, j] *= density[:, k]
    if not np.isfinite(events).all():
        raise ValueError('Nonfinite neutral reaction event rates')
    return events, stoich, photon, radiative, pairs


def mechanism_equation_order(mechanism):
    """Match Photochem's order of particle formation and gas reactions."""
    formation = [p['equation'] for p in mechanism.get('particles', [])
                 if p.get('formation') == 'reaction']
    return formation + [r['equation'] for r in mechanism['reactions']]


def extract_photochem_events(pc, accepted_usol, mechanism_equations):
    """Prepare a snapshot without integrating, then extract reaction events."""
    names = list(pc.dat.species_names)
    # production_and_loss prepares the atmosphere and also evaluates the
    # short-lived species that prep_atmosphere by itself leaves untouched.
    pc.production_and_loss(names[0], accepted_usol)
    rho = np.asarray(pc.wrk.densities).T
    # PhotochemData names end with hv and M. PhotochemWrk has the
    # hv slot (density 1) but no M slot.
    species = names[:-2]
    if names[-2:] != ['hv', 'M'] or rho.shape[1] != len(species) + 1:
        raise ValueError('Prepared density columns disagree with species names')
    return species, reaction_events(list(pc.dat.reaction_equations),
                                    mechanism_equations, species,
                                    rho[:, :-1], pc.wrk.rx_rates)


def evaluate_heat(event_data, *, dz, h0, composition, atomic_h0, climate_events,
                  emitted_energy, applied_ion, ion_digest, other_source,
                  face_flux, storage, accepted_rhs, closure_atol, h_temperature=None):
    """Return heat, source and closure records for an accepted snapshot.

    emitted_energy is energy per event on each reaction, including documented
    emitters without explicit hv products. Zero requires a classification
    by the caller. This term covers photons exported from the local thermal
    reaction account. Reabsorbed emission needs a matching photon source.
    other_source includes phase and distributed terms as signed species
    tendencies. This gas heat calculation supplies no separate latent term.
    atomic_h0 contains ground-state atomic enthalpies in the same reference
    as h0, ordered by the element columns of composition. The magnitude of
    each species' atomization enthalpy weights its residual. Species
    continuity is checked independently, including for isolated ground-state
    atoms whose atomization enthalpy is zero.
    closure_atol is a species residual tolerance in molecules cm^-3 s^-1.
    """
    events, stoich, photon, radiative, pairs = event_data
    nz, nr = events.shape
    ns = stoich.shape[1]
    shape = (nz, ns)
    composition = np.asarray(composition, dtype=float)
    if (composition.ndim != 2 or composition.shape[0] != ns
            or composition.shape[1] == 0 or not np.isfinite(composition).all()
            or np.any(composition < 0) or np.any(composition != np.floor(composition))):
        raise ValueError('Expected nonnegative integer species compositions')
    if np.any(stoich @ composition):
        raise ValueError('Neutral network fails element balance')
    dz = _array(dz, (nz,), 'layer thickness', nonnegative=True)
    if np.any(dz == 0):
        raise ValueError('Zero layer thickness')
    h0 = _array(h0, (ns,), 'chemical enthalpy')
    atoms = _array(atomic_h0, (composition.shape[1],), 'atomic enthalpies')
    atomic_reference = _weighted(composition, atoms)
    atomization_enthalpy = atomic_reference - h0
    ht = (None if h_temperature is None else
          _array(h_temperature, shape, 'temperature-dependent enthalpy'))
    owned = _array(climate_events, events.shape, 'climate-owned photolysis',
                   nonnegative=True)
    if np.any(owned[:, ~photon]) or np.any(owned > events):
        raise ValueError('Climate photon allocation exceeds photolysis events')
    emitted = _array(emitted_energy, (nr,), 'exported radiation per event',
                     nonnegative=True)
    if np.any(emitted[radiative] <= 0) or np.any(emitted[photon]):
        raise ValueError('Unassigned emitted photon or incompatible photolysis radiation')
    applied_ion = _array(applied_ion, shape, 'accepted ion source')
    if applied_source_hash(applied_ion) != ion_digest:
        raise ValueError('Ion source differs from the applied source digest')
    other = _array(other_source, shape, 'other material source')
    face = _array(face_flux, (nz + 1, ns), 'native faces')
    stored = _array(storage, shape, 'species storage')
    rhs = _array(accepted_rhs, shape, 'accepted species RHS residual')
    atol = _array(closure_atol, shape, 'species closure tolerance', nonnegative=True)

    net = events.copy()
    for f, r in pairs:
        if photon[f] or photon[r] or emitted[f] or emitted[r]:
            raise ValueError('Radiative reactions cannot use thermal reverse pairing')
        net[:, f] -= net[:, r]
        net[:, r] = 0.0
    chemical = np.column_stack([_weighted(net, col) for col in stoich.T])
    transport = (face[:-1] - face[1:]) / dz[:, None]
    terms = np.stack((chemical, applied_ion, other, transport, -stored))
    balance = np.array([[math.fsum(terms[:, j, s]) for s in range(ns)]
                        for j in range(nz)])
    species_gross = np.sum(np.abs(terms), axis=0)
    eps = np.finfo(float).eps
    # Include the unpaired forward/reverse scale in the arithmetic floor.
    reaction_gross = events @ np.abs(stoich)
    if np.any(np.abs(balance - rhs) > atol + eps * (species_gross + reaction_gross)):
        raise ValueError('Independent species continuity balance does not close')

    radiated = _weighted(events, emitted)
    delta0 = _weighted(stoich, -atomization_enthalpy)
    thermal = -_weighted(net[:, ~photon], delta0[~photon]) - radiated
    photon_input = _weighted(events[:, photon], delta0[photon])
    debit = _weighted(owned[:, photon], delta0[photon])
    correction = thermal - debit
    gross = (np.abs(events[:, ~photon] * delta0[~photon]).sum(axis=1)
             + radiated + np.abs(owned[:, photon] * delta0[photon]).sum(axis=1))
    ratio = np.divide(gross, np.abs(correction), out=np.full(nz, np.inf),
                      where=correction != 0)
    ratio[(gross == 0) & (correction == 0)] = 0
    residual_floor = _weighted(np.abs(rhs), np.abs(atomization_enthalpy))
    arithmetic_floor = eps * gross
    unresolved = (correction != 0) & (np.abs(correction) <=
                                      np.maximum(residual_floor, arithmetic_floor))
    resolved = np.where(unresolved, 0.0, correction)
    integral = lambda v: math.fsum(v * dz)
    ion_energy = _weighted(applied_ion, h0)
    other_energy = _weighted(other, h0)
    stored_energy = _weighted(stored, h0)
    lower, upper = _weighted(face[[0, -1]], h0)
    thermal_expected = math.fsum((integral(photon_input), integral(ion_energy),
                                  integral(other_energy), lower, -upper,
                                  -integral(stored_energy), -integral(radiated),
                                  -integral(_weighted(rhs, h0))))
    result = dict(thermal_reaction_heat=thermal, photon_chemical_input=photon_input,
                  climate_storage_debit=debit, unallocated_photon_storage=photon_input-debit,
                  radiated=radiated, ion_chemical_input=ion_energy,
                  raw_heat_correction=correction, heating=resolved, unresolved=unresolved,
                  cancellation_ratio=ratio, residual_noise_floor=residual_floor,
                  arithmetic_noise_floor=arithmetic_floor,
                  atomization_enthalpy=atomization_enthalpy, species_residual=balance,
                  species_absolute_scale=species_gross+reaction_gross,
                  bottom_enthalpy_flux=lower, top_enthalpy_flux=upper,
                  energy_residual=integral(thermal)-thermal_expected,
                  withheld_integral=integral(correction-resolved))
    if ht is not None:
        delta_t = np.column_stack([_weighted(ht - atomic_reference, row) for row in stoich])
        finite_t = (-_weighted(net[:, ~photon], delta_t[:, ~photon]) - radiated
                    -_weighted(owned[:, photon], delta_t[:, photon]))
        diff = finite_t - correction
        j = int(np.argmax(np.abs(diff)))
        result['sensible_diagnostic'] = dict(correction=diff, integral=integral(diff),
                                             largest_layer=j, difference=diff[j],
                                             reference_heat=correction[j])
    return result


def remap_shell_power(source_edges, destination_edges, power):
    """Conserve shell power by overlap in a shared increasing coordinate.

    Power is uniform per unit of the selected coordinate inside each source
    shell. Pass the native and destination shell edges in the same pressure
    coordinate. Build source power with the physical shell volumes first.
    """
    x, y = np.asarray(source_edges, float), np.asarray(destination_edges, float)
    if (x.ndim != 1 or y.ndim != 1 or min(x.size, y.size) < 2
            or not np.isfinite(x).all() or not np.isfinite(y).all()
            or np.any(np.diff(x) <= 0) or np.any(np.diff(y) <= 0)
            or y[0] > x[0] or y[-1] < x[-1]):
        raise ValueError('Destination edges must cover finite ordered source shells')
    p = _array(power, (x.size - 1,), 'source shell power')
    overlap = np.maximum(0., np.minimum(y[1:, None], x[None, 1:]) -
                         np.maximum(y[:-1, None], x[None, :-1]))
    return _weighted(overlap, p / np.diff(x))


def shomate_sensible_increment(temperature, anchor, ranges, coefficients):
    """Sensible enthalpy increment in erg/molecule between two valid T.

    Integrate the tabulated heat capacities across any interval joins.
    The additive enthalpy constants of distinct fits do not contribute.
    The caller supplies the separate h0-to-anchor enthalpy increment.
    """
    edges = np.asarray(ranges, dtype=float)
    if (edges.ndim != 1 or edges.size < 2 or not np.isfinite(edges).all()
            or np.any(np.diff(edges) <= 0)):
        raise ValueError('Invalid Shomate intervals')
    c = _array(coefficients, (edges.size - 1, 7), 'Shomate coefficients')
    if not all(math.isfinite(t) and t > 0 and edges[0] <= t <= edges[-1]
               for t in (temperature, anchor)):
        raise ValueError('Temperature outside Shomate intervals')

    def primitive(t, row):
        s = t/1000.
        a, b, c, d, e = row[:5]
        return a*s + b*s*s/2 + c*s**3/3 + d*s**4/4 - e/s

    lo, hi = sorted((temperature, anchor))
    changes = []
    for j, row in enumerate(c):
        a, b = max(lo, edges[j]), min(hi, edges[j+1])
        if b > a:
            changes.append(primitive(b, row) - primitive(a, row))
    # The primitive is in kJ/mol.
    return math.copysign(1., temperature-anchor) * math.fsum(changes) * 1e10 / 6.02214076e23
