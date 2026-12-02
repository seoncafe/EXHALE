"""Transfer of photons emitted inside the lower column (DESIGN rev8 B3a):
recombination continua and the He photons of B5, plane-parallel layers,
isotropic emission, continuum absorption, no scattering.

For photons emitted uniformly in layer j (optical thickness d_j at the
photon energy), the fraction absorbed in layer i (thickness d_i, optical
gap g between the two layers) is the exact slab-to-slab kernel
    P_ij = [E3(g) - E3(g + d_i) - E3(g + d_j) + E3(g + d_i + d_j)] / (2 d_j),
the fraction absorbed in its own layer
    P_jj = 1 - [1/2 - E3(d_j)] / d_j,
and the fraction leaving through a boundary with optical depth a between
the layer and that boundary
    P_out = [E3(a) - E3(a + d_j)] / (2 d_j).
These conserve the photon number exactly: sum_i P_ij + P_top + P_bottom
= 1.  Through the top face (the matching face) the outgoing part is a
boundary term, split with the wind's optical depth above the face
(face file) into energy handed to the wind region and energy escaping
the wind; no diffuse field returns from the wind (stated approximation of
the design).  The bottom face is the third boundary term.
"""
import numpy as np
from scipy.special import expn

SMALL = 1.0e-6     # optical thickness below which the series forms are used


def _E3(x):
    return expn(3, np.maximum(x, 0.0))


def _E3_difference(a, d):
    """E3(a) - E3(a + d), accurate for small d."""
    a = float(a)
    d = float(d)
    if d > SMALL:
        return float(_E3(a) - _E3(a + d))
    if a > 0.0:
        # dE3/dx = -E2, dE2/dx = -E1
        return d*float(expn(2, a)) - 0.5*d*d*float(expn(1, a))
    # a = 0: 1/2 - E3(d) = d - (d^2/2)(-ln d + 3/2 - gamma) + ...
    return d - 0.5*d*d*(-np.log(d) + 1.5 - np.euler_gamma) if d > 0 else 0.0


def _second_difference(g, di, dj):
    """E3(g) - E3(g+di) - E3(g+dj) + E3(g+di+dj)."""
    return _E3_difference(g, dj) - _E3_difference(g + di, dj)


def transfer_matrix(dtau, tau_wind=0.0):
    """Photon fates for emission in each layer.

    dtau: optical thickness of each layer [n], ordered bottom (0) to top
    (n-1) at one photon energy; tau_wind: optical depth of the wind above
    the matching face at that energy.
    Returns (P, top_to_wind, top_to_space, bottom), with P[i, j] the
    fraction of the photons emitted in layer j absorbed in layer i."""
    d = np.asarray(dtau, dtype=float)
    n = d.size
    cum = np.concatenate([[0.0], np.cumsum(d)])     # optical depth of faces
    P = np.zeros((n, n))
    top_face = np.zeros(n)
    top_space = np.zeros(n)
    bottom = np.zeros(n)
    for j in range(n):
        dj = d[j]
        if dj <= 0.0:
            # transparent layer: emission at a plane; fractions are E2/2
            # of the optical distance (limit d_j -> 0 of the kernels)
            for i in range(n):
                if i == j:
                    continue
                if i > j:
                    g = cum[i] - cum[j + 1]
                else:
                    g = cum[j] - cum[i + 1]
                P[i, j] = 0.5*(float(expn(2, g)) - float(expn(2, g + d[i]))) \
                    if g > 0 or d[i] > 0 else 0.0
                if g == 0.0 and d[i] > 0:
                    P[i, j] = 0.5*(1.0 - float(expn(2, d[i])))
            a_top = cum[n] - cum[j + 1]
            a_bot = cum[j]
            top_face[j] = 0.5*float(expn(2, a_top)) if a_top > 0 else 0.5
            top_space[j] = 0.5*float(expn(2, a_top + tau_wind)) \
                if a_top + tau_wind > 0 else 0.5
            bottom[j] = 0.5*float(expn(2, a_bot)) if a_bot > 0 else 0.5
            continue
        P[j, j] = 1.0 - _E3_difference(0.0, dj)/dj
        for i in range(n):
            if i == j:
                continue
            if i > j:
                g = cum[i] - cum[j + 1]
            else:
                g = cum[j] - cum[i + 1]
            P[i, j] = _second_difference(g, d[i], dj)/(2.0*dj)
        a_top = cum[n] - cum[j + 1]
        a_bot = cum[j]
        top_face[j] = _E3_difference(a_top, dj)/(2.0*dj)
        top_space[j] = _E3_difference(a_top + tau_wind, dj)/(2.0*dj)
        bottom[j] = _E3_difference(a_bot, dj)/(2.0*dj)
    return P, top_face - top_space, top_space, bottom


def transfer_emission(emission, dz, kappa, tau_wind=0.0):
    """Absorption rate [photons cm^-3 s^-1] in each layer and the three
    boundary photon fluxes [photons cm^-2 s^-1] for an emission rate
    [photons cm^-3 s^-1] at one energy.

    emission, dz [cm], kappa [cm^-1] per layer (bottom to top)."""
    emission = np.asarray(emission, dtype=float)
    dz = np.asarray(dz, dtype=float)
    dtau = np.asarray(kappa, dtype=float)*dz
    P, wind, space, bottom = transfer_matrix(dtau, tau_wind)
    column_emission = emission*dz                 # photons cm^-2 s^-1
    absorbed_column = P @ column_emission
    return dict(absorbed=absorbed_column/dz,
                to_wind=float(np.dot(wind, column_emission)),
                to_space=float(np.dot(space, column_emission)),
                to_bottom=float(np.dot(bottom, column_emission)),
                emitted=float(column_emission.sum()))


def absorber_split(kappa_by_absorber):
    """Share of each absorber in the absorption of each layer:
    {absorber: share array}, from kappa_s = n_s sigma_s [cm^-1]."""
    tot = sum(np.asarray(k, dtype=float) for k in kappa_by_absorber.values())
    return {s: np.where(tot > 0.0, np.asarray(k, dtype=float)
                        / np.where(tot > 0.0, tot, 1.0), 0.0)
            for s, k in kappa_by_absorber.items()}
