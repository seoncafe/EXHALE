# EXHALE versions

EXHALE is developed in four versions, each on its own branch of
<https://github.com/seoncafe/EXHALE>. Each version keeps the physics, inputs
and outputs of the previous one and adds what is listed below. From v1.10 on,
the "This branch" section of `README.md` describes that version, and
section 1 of `docs/EXHALE_user_manual.pdf` lists its changes in detail.

## v1.00 (branch [`v1.00`](https://github.com/seoncafe/EXHALE/tree/v1.00))

The reference version. It solves the 1-D radiation hydrodynamics of
photoionization-driven atmospheric escape: H, He, metastable He 2^3S, trace
metals, molecular chemistry with H2, H2+, H3+ and HeH+, and the connection to
the lower atmosphere. The wind is marched in physical time, with an optional
stationary Newton solve. In a molecular run with
`Molecular carrier transport: True`, H2 (and OH, H2O and CO with the oxygen
chemistry) is a transported carrier, with at most 8 carrier rows in a cell;
the molecular ions are in local chemical equilibrium. The closure of the
elemental fluxes with the lower atmosphere
(`src/utils/element_flux_closure.py`) solves the wind of each iteration as a
stationary state by default (`wind_route: jfnk`).

## v1.10 (branch [`v1.10`](https://github.com/seoncafe/EXHALE/tree/v1.10))

- H2+, H3+ and HeH+ are transported carriers beside H2 when
  `Molecular carrier transport: True`, with at most 11 carrier rows in a cell.
- `Ionization transport: True` with `Coupled carrier solve: True` is accepted
  in a molecular gas, where the ionization stages become Newton carrier rows.
- The stationary solver brings the composition, density and temperature of
  the lower ghost cells to a common fixed point (thermochemical closure of
  the lower boundary); the certification reports this closure and flags cells
  where H3+ lies outside the validity range of the H3+ cooling.
- An optional finite-duration test of regional stabilization for atomic
  physical-time marching (`Regional convergence: True` and the
  `Regional ...` inputs), with its output files and plots
  (`EXHALE_plots.py --regional`).
- The elemental-flux closure marches the wind of each iteration by default
  (`wind_route: march`).

## v1.20 (branch [`v1.20`](https://github.com/seoncafe/EXHALE/tree/v1.20))

The physical model of v1.10, computed faster in a physical-time march: the
cell-independent spectral integrands are tabulated once on the photon grid;
the density-free spectral integrals of a cell are reused within a coupled
source step while the attenuation changes by less than a factor 1 + 1e-9 in
every photon bin; a molecular cell is solved for its free fractions only; the
Jacobian of the carrier chemistry is formed by forward-mode differentiation;
and more cell loops run in parallel. These algorithms add no input key.
v1.20 adds the input key `Composition extrapolation: none|secant|anderson <m>`
(default `none`), which chooses the composition from which the next pass of
the stationary composition-flow alternation starts.

## v1.30 (branch [`v1.30`](https://github.com/seoncafe/EXHALE/tree/v1.30))

The wind of v1.20, with the lower atmosphere coupled to the radiation the
wind transmits:
- Every equilibrium write of `Hydro_ioniz.txt` / `Ion_species.txt` also
  writes `wind_face_optical_depth.txt`: the radial continuum optical depth of
  the wind above the base face over 0.85-120.1 nm and its H2 column in
  temperature layers for the Lyman-Werner lines.
- The elemental-flux closure uses it by default
  (`wind_attenuated_starlight: true`): the lower column receives the
  starlight that the wind transmits (the H I Lyman-series and He I resonance
  lines are not attenuated), and its temperature is solved in thermal
  equilibrium with the conducted heat, the recombination heat of inflowing
  atoms, the heat of the ion chemistry driven by the transmitted ionizing
  radiation, and the optically thin H3+ infrared loss
  (`src/utils/lower_column/`).
- The closure also requires the spectrum transmitted by the new wind to agree
  with the one the column was solved under (residual `eps_rad`), and its
  energy coupling defaults to the value of `wind_attenuated_starlight`, so it
  is on by default.

## Common to all versions

Marching in physical time is the default solution route; the stationary
Newton solve is optional. `Composition relaxation: w [when oscillating]` sets
the weight w of the composition returned to the wind in the stationary
molecular carrier alternation, applied on every update or only when an update
reverses direction. The loss of He 2^3S on H2 uses the measured rate of
Lindinger et al. (1974) up to 700 K, the Cohen & Lane (1977) collision rate
from 900 K, and a geometric join between them.
