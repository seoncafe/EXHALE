#!/usr/bin/env python3
"""Photochem -> EXHALE lower-atmosphere profile (milestones E2 and E3).

Solves a gas-giant photochemistry model to steady state on a T(p), K_zz(p)
column -- prescribed (`--tp-file`, milestone E2) or solved for by the
radiative-convective climate model (`--climate`, milestone E3,
`radiative_convective_column.py`) -- and writes the handoff: one
`lower_atmosphere_profile.dat` and the minimal `base.inp` that carries the
same `solution_id`.  The EXHALE key that consumes it is

    Lower atmosphere profile: lower_atmosphere_profile.dat

The trial elemental fluxes ARE imposed on the chemistry: `--trial-flux-H`
and `--trial-flux-He` [g/s, outward positive] become a flux upper boundary
condition on the carriers at the photochemical model top, so that the
composition the file hands over is the composition of a column that is
losing what the wind takes.  A zero trial flux sets no boundary condition at
all, which is the closed-top solution E2 and E3 wrote.  What the solution
then delivers across its own top is measured with `gas_fluxes()` and written
beside the imposed value as `measured_flux_H` / `measured_flux_He`, so the
closure driver can check that the boundary condition took before it forms a
residual from it.  The `F_H` and `F_He` COLUMNS still carry the stated trial
values at every level; measuring the flux level by level over the overlap is
the wind's side of the closure (`element_flux_closure.py`, milestone E4).

With `--climate` the column is a solution and not an input: the climate
step fixes the tropopause, and with it the water cold trap, which the
chemistry solver then applies through the mechanism's H2O condensate
particle.  Two elemental sums are reported in that case, one over the gas
phase and one including the condensed carriers; their difference IS the cold
trap.

THE MODEL TOP IS THE MATCHING SURFACE
(md/AN_overlap_structural_design_20261008.md).  Above p_match the gas is the
wind's: EXHALE alone gives T(p), r(p) and the hydrogen partition there, so
the chemistry column ends with its top FACE at p_match, where the escape
fluxes cross, and nothing of it is held isothermal above the match.
`steady_state_with_top_face_at_match` places the face there on the
solution's own grid (Photochem lays its levels out uniformly in altitude, so
one number fixes every level) and re-converges the chemistry on it,
iterating to the fixed point, and refuses if that will not settle.  The
temperature the chemistry runs on is the climate column with the rise the
column energy balance gives it under the conducted heat, up to the face
(`set_chemistry_temperature`, a persistent T(p) of Photochem).

THE HYDROGEN OF THE ESCAPE FLUX IS SPLIT AS THE WIND SPLITS IT.  With
`--trial-flux-H2` [g/s of hydrogen nuclei carried by H2, outward positive]
the H2 flux through the top face is that number and atomic H carries the
rest of the elemental hydrogen flux, negative where the wind mixes atoms
down into the column (`impose_elemental_escape_flux`).  The atoms that come
in recombine in the column, and their binding energy D0/2 per atom is
deposited in its energy balance with the shape of the column's own
H + H + M rate (`recombination_heating_of_inflowing_atoms`).

The driving pattern is the one `docs/p1_matched_comparison.py` validated on
2026-08-26 and is not re-derived here: dilution-only stellar flux, the Zahnle
set restricted to an atom list, the climate grid cut so the photochemical
grid can sit above it, elemental abundances mapped BY NAME, and the robust
stepper in blocks.

Environment: run this under a Python that has Photochem v0.9.3 built from
the source in `photochem/` -- upstream with the EXHALE corrections of
`README_photochem.md` section 4, which says what to download and how to
build it -- and its data photochem_clima_data v0.3.4.  Every profile this
writes records the Photochem version that made it in its
`# source_version` header line.

Example (HD 209458 b, the P1 configuration):

  python3 src/utils/photochem_to_lower_profile.py <run_dir> \\
      --mp 0.720 --r-ref 1.36 \\
      --tp-file vulcan_work/hd209_vulcan/atm/atm_HD209_Kzz.txt \\
      --stellar-flux vulcan_work/hd209_vulcan/atm/stellar_flux/Gueymard_solar.txt \\
      --r-star 1.155 --a-orb 0.0480 --p-match 1e-6
"""
import argparse
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lower_profile_schema as sch                       # noqa: E402
import radiative_convective_column as rcc                # noqa: E402
import wind_face_response as wfr                         # noqa: E402
from wind_face_response import (                         # noqa: E402,F401
    WIND_FACE_TAU_FORMAT, WIND_FACE_TAU_LAMBDA_MAX_NM, H2_LW_LINES_A,
    HC_ERG_NM, read_wind_face_optical_depth, h2_lyman_werner_line_depth, sample_cells)

# Lodders 2009 as VULCAN reads it from
# fastchem_vulcan/input/solar_element_abundances.dat, i.e. the same elemental
# vector the P1 comparison gave both codes, so the two producers of E2
# differ in their chemistry and not in what they were told the gas is made of.
SOLAR_ABUNDANCES = dict(H=1.0, He=9.69170e-2, C=2.77588e-4, N=8.18465e-5,
                        O=6.06178e-4, S=1.31826e-5)


def parse_abundances(spec):
    """`--abundances He=0.0969,O=6.1e-4` on top of the Lodders vector."""
    out = dict(SOLAR_ABUNDANCES)
    if not spec:
        return out
    for item in spec.split(','):
        if not item.strip():
            continue
        name, _, val = item.partition('=')
        out[name.strip()] = float(val)
    return out


def read_tp_file(path, p_unit):
    """T(p) and, when the file carries a third column, K_zz(p).

    Accepts the two-or-three column tables both codes already keep (VULCAN's
    `atm/atm_*_Kzz.txt` among them): '#' comments and any non-numeric header
    lines are skipped.
    """
    rows = []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            try:
                rows.append([float(w) for w in s.split()])
            except ValueError:
                continue                     # a column-name header line
    if len(rows) < 2:
        sch.refuse('the T(p) file %s carries fewer than two levels' % path)
    ncol = min(len(r) for r in rows)
    a = np.array([r[:ncol] for r in rows], dtype=float)
    P = a[:, 0]*(sch.BAR if p_unit == 'bar' else 1.0)      # -> dyn/cm^2
    T = a[:, 1]
    Kzz = a[:, 2] if ncol >= 3 else None
    o = np.argsort(-P)
    return P[o], T[o], (Kzz[o] if Kzz is not None else None)


def stellar_flux_at_planet(args):
    """(wavelength [nm], flux density [erg cm^-2 s^-1 nm^-1], dilution) of
    the stellar spectrum at the planet, before any attenuation by the wind.

    A spectrum tabulated per nm in erg/cm^2/s/nm needs no numerical
    conversion (1 erg/cm^2/s/nm = 1 mW/m^2/nm, the unit Photochem and clima
    read); one tabulated per angstrom does, in both columns at once: the
    grid divides by 10 and the flux density multiplies by 10, so that the
    integral over wavelength is unchanged.  Only the dilution (R_star/a)^2
    is applied on top, and only when the spectrum is at the stellar surface.
    """
    wl, f = np.loadtxt(args.stellar_flux, unpack=True)
    if args.wavelength_unit == 'A':
        wl, f = wl/10.0, f*10.0
    if args.flux_at_planet:
        dilution = 1.0
    else:
        if args.r_star is None or args.a_orb is None:
            sch.refuse('--r-star and --a-orb are needed to dilute a stellar-'
                       'surface spectrum (or state --flux-at-planet)')
        dilution = (args.r_star*sch.RSUN/(args.a_orb*sch.AU))**2
    return wl, f*dilution, dilution


def write_flux_table(path, wl, flux):
    """The flux file Photochem and clima read: wavelength [nm], flux density
    [mW/m^2/nm]."""
    with open(path, 'w') as fh:
        fh.write('Wavelength (nm)               Solar flux (mW/m^2/nm)\n')
        for w, y in zip(wl, flux):
            fh.write('%.17e                  %.17e\n' % (w, y))


def write_flux_file(args, path, transmission=None):
    """Stellar flux at the planet, in mW/m^2/nm, on a wavelength grid in nm,
    times `transmission` (the wind's, on the same samples) when one is
    given.  Without a transmission Photochem and clima both read this one
    file."""
    wl, f, dilution = stellar_flux_at_planet(args)
    if transmission is not None:
        f = f*transmission
    write_flux_table(path, wl, f)
    return dilution


# --------------------------------------------------------------------------
# RADIATION THROUGH THE MATCHING FACE
# (md/matching_face_radiation_python_20261010.md)
#
# One geometric convention for every stellar flux that crosses the face.
# The face fluxes the wind hands over (escape fluxes, conducted heat, the
# recombination heat of the inflowing atoms) are per unit face area of the
# wind's own normalization: the wind takes the stellar beam xi_w F at
# normal incidence on every shell, xi_w = dayside_dilution() of
# global_parameters (parameters.f90, function dayside_dilution; 1 for the
# '2D approximate method: Mdot' of the LHS 1140 b runs).  A column under
# that face describes the same horizontal average only if it receives the
# same stellar energy per unit area, xi_w F, with the angular distribution
# that average implies:
#   xi_w = 1    the substellar ray: all of the beam at mu = 1;
#   xi_w = 1/2  the dayside hemisphere: diurnal factor 1, mu uniform on
#               [0, 1] (the projected area of a hemisphere is uniform in
#               mu), mean mu 1/2;
#   xi_w = 1/4  the planet average: diurnal factor 1/2, mu as above.
# Per model (`per_model`, what each code assumes by itself; the default is
# `wind`, see --face-geometry):
#   Photochem: photon_flux * diurnal_fac at one zenith angle
#     (photochem_common.f90:311; diurnal_fac 0.5, photochem_types.f90:399;
#     the zenith is --zenith, 48 deg), i.e. 0.5 cos(48 deg) F = 0.335 F on
#     the horizontal;
#   clima: diurnal_fac 0.5 (clima_radtran.f90:51) over a Gauss-Legendre
#     quadrature of mu on [0, 1] with weights summing to 1
#     (clima_eqns.f90:26-40, number-of-zenith-angles 4 of the settings file),
#     i.e. 0.5 x 1/2 F = F/4.
# `wind` gives both the wind's xi_w.  Photochem carries one angle: it takes
# the insolation-weighted mu of the distribution, <mu^2>/<mu> = 2/3 for mu
# uniform on [0, 1] (48.19 deg), and the diurnal factor that makes its
# horizontal energy xi_w: xi_w/(2/3).
FACE_GEOMETRIES = ('per_model', 'wind')
PHOTOCHEM_DIURNAL_FACTOR = 0.5          # photochem_types.f90:399
CLIMATE_DIURNAL_FACTOR = 0.5            # clima_radtran.f90:51
HEMISPHERE_INSOLATION_WEIGHTED_MU = 2.0/3.0
# The face file, its reader, the H2 Lyman-Werner line depth and the
# transmission of each beam are defined once, in wind_face_response.py, for
# this adapter and for the closure.


def climate_quadrature(n):
    """clima's zenith quadrature (clima_eqns.f90 zenith_angles_and_weights):
    Gauss-Legendre nodes mapped onto mu in [0, 1], weights summing to 1."""
    x, w = np.polynomial.legendre.leggauss(int(n))
    return 0.5*x + 0.5, 0.5*w


def face_geometry(name, xi_wind=None, zenith_deg=48.0, n_climate_angles=4):
    """How each column model takes the stellar beam (the convention of the
    block above).

    Returns a dict: photochem_zenith_deg, photochem_diurnal_fac (None: leave
    Photochem's own), climate_zenith_u (None: clima's own quadrature),
    climate_photon_scale (None: 1), and, for the transmission through the
    wind and the X-ray deposit, the beams of each model: `*_mu` (direction
    cosines) and `*_beam` (fraction of the beam, so that the energy per unit
    horizontal area is sum(beam mu) F), with the totals `*_energy_factor`.
    """
    if xi_wind is not None and (not np.isfinite(xi_wind) or not 0.0 < xi_wind <= 1.0):
        sch.refuse('the wind\'s dayside dilution must be finite and in (0, 1]')
    mu_q, w_q = climate_quadrature(n_climate_angles)
    if name == 'per_model':
        mu_p = np.cos(np.radians(zenith_deg))
        return dict(name=name, xi_wind=xi_wind,
                    photochem_zenith_deg=float(zenith_deg),
                    photochem_diurnal_fac=None,
                    photochem_mu=np.array([mu_p]),
                    photochem_beam=np.array([PHOTOCHEM_DIURNAL_FACTOR]),
                    photochem_energy_factor=PHOTOCHEM_DIURNAL_FACTOR*mu_p,
                    climate_zenith_u=None, climate_photon_scale=None,
                    climate_mu=mu_q,
                    climate_beam=CLIMATE_DIURNAL_FACTOR*w_q,
                    climate_energy_factor=float(
                        CLIMATE_DIURNAL_FACTOR*np.sum(w_q*mu_q)))
    if name != 'wind':
        raise ValueError('face geometry must be one of %s' % (FACE_GEOMETRIES,))
    if xi_wind is None:
        sch.refuse('--face-geometry wind needs the wind\'s dayside dilution:'
                   ' give --wind-face-optical-depth (its header states it) or'
                   ' --wind-dilution')
    xi = float(xi_wind)
    if abs(xi - 1.0) < 1e-9:
        # the substellar ray: Photochem at mu = 1 with no diurnal factor;
        # clima's quadrature collapsed onto mu = 1 and its fixed diurnal 0.5
        # undone by the photon scale
        return dict(name=name, xi_wind=xi, photochem_zenith_deg=0.0,
                    photochem_diurnal_fac=1.0,
                    photochem_mu=np.array([1.0]), photochem_beam=np.array([1.0]),
                    photochem_energy_factor=1.0,
                    climate_zenith_u=np.ones(n_climate_angles),
                    climate_photon_scale=1.0/CLIMATE_DIURNAL_FACTOR,
                    climate_mu=np.array([1.0]), climate_beam=np.array([1.0]),
                    climate_energy_factor=1.0)
    if abs(xi - 0.5) < 1e-9 or abs(xi - 0.25) < 1e-9:
        mu_p = HEMISPHERE_INSOLATION_WEIGHTED_MU
        d_p = xi/mu_p
        scale = xi/(CLIMATE_DIURNAL_FACTOR*float(np.sum(w_q*mu_q)))
        return dict(name=name, xi_wind=xi,
                    photochem_zenith_deg=float(np.degrees(np.arccos(mu_p))),
                    photochem_diurnal_fac=d_p,
                    photochem_mu=np.array([mu_p]), photochem_beam=np.array([d_p]),
                    photochem_energy_factor=xi,
                    climate_zenith_u=None, climate_photon_scale=scale,
                    climate_mu=mu_q,
                    climate_beam=CLIMATE_DIURNAL_FACTOR*scale*w_q,
                    climate_energy_factor=xi)
    sch.refuse('the wind\'s dayside dilution %.6g is none of 1, 1/2, 1/4, the'
               ' three conventions dayside_dilution() returns' % xi)


def wind_face_transmission(wl, face, mu, beam, line_depth=None):
    """Fraction of the stellar flux at each sample wl [nm] that crosses the
    wind and reaches the column, for a model taking the beam at the
    direction cosines `mu` with beam fractions `beam`, energy-weighted over
    them: sum_i beam_i mu_i t_i / sum_i beam_i mu_i, with t_i the
    transmission of beam i (wind_face_response.beam_transmission: the face
    continuum at the beam's slant and the H2 Lyman-Werner lines of
    `line_depth`, (nu, tau) or None)."""
    mu = np.atleast_1d(np.asarray(mu, dtype=float))
    beam = np.atleast_1d(np.asarray(beam, dtype=float))
    if np.any(mu <= 0.0) or np.any(beam < 0.0) or np.sum(beam*mu) <= 0.0:
        raise ValueError('direction cosines must be positive and the beam'
                         ' non-negative')
    t = wfr.beam_transmission(wl, face, mu, line_depth)
    return np.sum((beam*mu)[:, None]*t, axis=0)/np.sum(beam*mu)


def band_power(wl, F, lo, hi):
    """Integral of F [erg cm^-2 s^-1 nm^-1] over lo <= wl < hi, as the sum
    over the samples' cells."""
    edges = sample_cells(wl)
    m = (wl >= lo) & (wl < hi)
    return float(np.sum(F[m]*np.diff(edges)[m]))


# THE TRANSMITTED X-RAYS AND EUV AS A HEATING OF THE COLUMN (design rev3
# F3, scratch_wind_face_coupling_20261117/DESIGN_rev3.txt).  The climate
# model's bins start at its first wavelength edge (clima, MEASURED:
# rad.sol.wavl[0] = 100.000 nm), so what the wind transmits below that edge
# is absorbed in the column and is in neither the climate nor the column
# energy balance.  The deposition takes the whole spectrum below that edge:
# the spectrum cell holding the edge is split there, the part below
# deposited, the part above left to clima (no gap, no overlap).
#
# Every absorber s of the column with a Photochem cross-section file
# (photochem_clima_data xsections/<s>.h5, tables read, never edited) splits
# its absorbed photons into three channels by the file's own datasets:
#   photoionisation    one ion s+ and one photoelectron of E - I_s
#                      (I_s: the absorber's own first ionization energy,
#                      IONIZATION_ENERGY_EV); I_s is booked as ionization
#                      energy, the photoelectron energy is divided by the
#                      Spencer-Fano record (below) into direct heat,
#                      secondary ionization and the rest (excitation and
#                      chemical energy).  Only photons above the threshold
#                      ionize: a spectrum cell straddling hc/I_s is split
#                      there, its part above the threshold ionizes (with
#                      the photoelectron energy of that part), and the
#                      tabulated ionisation of the part below it, and of
#                      any cell wholly below it (0.1 nm table rows that
#                      straddle the threshold; CH4 rows to 120 nm), creates
#                      no ion: no modelled reservoir supplies the deficit,
#                      so that absorption is booked as unassigned and
#                      counted (`ionisation_below_threshold_*`);
#   photodissociation  the photon energy is booked as dissociation energy
#                      (bond, internal excitation and fragment kinetic
#                      energy, not separated: the tables do not resolve
#                      them), not as heat;
#   unassigned         photoabsorption - ionisation - dissociation:
#                      bound-bound absorption followed by re-emission,
#                      fluorescence or predissociation not in the
#                      dissociation table (the H Lyman-series lines above
#                      91.2 nm, the H2 Lyman and Werner bands at 84.9-99.9
#                      nm, the N2 bands); recorded, never heat.
# Where ionisation + dissociation exceed the absorption (independently
# interpolated tables of one source; MEASURED in the 0.3.4 tables: at most
# 1.06e-5 of the absorption, CH4) both are scaled down together to the
# absorption (their ratio kept) and the scaling is recorded; an excess above
# BRANCH_EXCESS_REFUSE refuses.  A channel cross section where the
# absorption is zero refuses.
# Heat share of the photoelectron: the Spencer-Fano deposition record of
# electron_degradation_spencer_fano.py at the column's own composition (He,
# H2, H at the match; electron fraction XRAY_COLUMN_ELECTRON_FRACTION),
# counted as: Coulomb, elastic recoil, thermalized electrons and
# dissociation-fragment kinetic energy (`f_heat` of that tool), plus the H2
# rotational excitation and the H2 vibrational excitation, both
# collisionally relaxed at the column's densities (MEASURED: He + H2
# de-excite H2(v = 1) at 240 K and 1 microbar at 1.6e-4 s^-1, Jozwiak et al.
# 2024 as h2_vibrational_relaxation.f90 tabulates them, against 5.6e-6
# s^-1, the largest radiative rate of the ladder: 0.97, rising with depth;
# rotational decay is slower still).  The gas of that record holds H, He,
# H2 and electrons; trace molecules are not electron targets.
# NOT INCLUDED AS HEAT: the ionization energy (primary and secondary), the
# electronic excitation, the dissociation and the unassigned energy; the
# part of them the ion chemistry and the excitation transfer return as heat
# (design rev4 model B) is not computed here; the ledger keeps each apart.
# Table coverage of the deposition samples (design rev6 F3: a missing table
# is not a physical zero and refuses), for every absorber present:
#  - inside the table: the table;
#  - within one table spacing beyond either end: the end row held (the row
#    stands for its own bin; N2 ends at 99.9 nm, the climate edge is
#    100.000001 nm), the absorbed energy recorded;
#  - beyond the short (X-ray) end, a molecule of H, C, N, O atoms: the
#    independent-atom approximation (atomic_photoionization_verner.py:
#    every shell of every atom, Verner et al. 1996 / Verner & Yakovlev 1995
#    as phfit2.f evaluates them), all of it photoionization of the shell
#    that absorbs (inner shells included, each with its own threshold);
#    the binding of a shell above the absorber's first ionization energy
#    is booked as its own ledger term, inner_shell_vacancy (inner-shell
#    vacancy or excited ion state: its Auger and fluorescence relaxation is
#    not followed); CH4 below 5.7 nm is the case;
#  - beyond the long end, a free atom (He, H, C, N, O): up to its
#    ionization threshold the atomic continuum of the same fits (N ends at
#    84.9 nm against its 85.31 nm threshold, O at 91.0 against 91.04);
#    beyond the threshold the ground-state continuum is zero (lines not in
#    the table are stated as not included);
#  - anything else refuses, naming the absorber and the range.
# Samples of the response above the climate edge (Photochem's range) take
# the table with zero outside it, as Photochem itself does.
XRAY_COLUMN_ELECTRON_FRACTION = 1.0e-8   # estimate: X-ray ion pairs against
                                         # H3+ dissociative recombination
XRAY_SF_ENERGY_STEP = 0.2                # eV (MEASURED: f_heat 0.0458 vs
                                         # 0.0468 at 0.1 eV, 1.2 keV)
BRANCH_EXCESS_RECORD = 1.0e-5            # excess above it is flagged
BRANCH_EXCESS_REFUSE = 1.0e-4            # excess above it refuses
LEDGER_CLOSURE_TOL = 1.0e-10             # relative, of the absorbed energy
# The ledger categories [erg cm^-3 s^-1 by depth; erg cm^-2 s^-1 in the
# column], in the order of the records; they sum to `absorbed`.
LEDGER_KEYS = ('ionization_primary', 'inner_shell_vacancy', 'direct_heat',
               'photoelectron_secondary_ionization',
               'photoelectron_excitation_other', 'dissociation',
               'unassigned')
# First ionization energies [eV] of the molecules: NIST Chemistry WebBook
# evaluated values (Lias): H2O 12.621, CH4 12.61, NH3 10.070, CO 14.014
# (read 2026-11-17 for design rev4), CO2 13.777, N2 15.581, HCN 13.60, C2H2
# 11.400 (read 2026-11-17).  He, H, H2: the degradation tool's NIST values.
# Free atoms: NIST ASD ground-state ionization energies, C 11.2603,
# N 14.5341, O 13.6181 eV.  C2H4 10.5138 eV (NIST Chemistry WebBook
# evaluated, read 2026-11-18).
IONIZATION_ENERGY_EV = dict(H2O=12.621, CH4=12.61, NH3=10.070, CO=14.014,
                            CO2=13.777, N2=15.581, HCN=13.60, C2H2=11.400,
                            C=11.2603, N=14.5341, O=13.6181, C2H4=10.5138)
HC_EV_NM = 1239.841984
# the range above an inner-shell threshold whose molecular near-edge
# resonances the independent-atom approximation does not represent [eV]
NEAR_EDGE_EV = 30.0


def photoelectron_heat_share(x_He, x_H2, x_H, T_e, E_max,
                             x_e=XRAY_COLUMN_ELECTRON_FRACTION,
                             dE=XRAY_SF_ENERGY_STEP):
    """eta(E0) [function of the primary electron energy E0, eV]: the share
    of E0 that heats the column gas (see the block above), from one
    Spencer-Fano solve up to E_max; eta.ionization_share(E0) is the share of
    E0 spent on ionization potential energy (the E_ion_* keys of the
    record)."""
    import electron_degradation_spencer_fano as sf
    ntot = 1.0e13                         # the shares do not depend on it
    gas = sf.Gas(n_HI=x_H*ntot, n_HeI=x_He*ntot, n_H2=x_H2*ntot,
                 n_e=x_e*ntot, T_e=float(T_e), T_rot=float(T_e))
    sol = sf.solve(gas, sf.Options(dE=dE, E_max=float(E_max)))
    keys = ('heat_coulomb', 'heat_recoil', 'heat_thermalized',
            'heat_fragments', 'E_rot_H2', 'E_vib_H2')
    ion_keys = ('E_ion_HI', 'E_ion_HeI', 'E_ion_He23S', 'E_ion_H2',
                'E_ion_H2_diss', 'E_ion_HI_by_He_photons')
    E = sol.E
    pos = E > 0.0

    def share_of(ks):
        Y = sum(sol.Y[:, sf.IDX[k]] for k in ks)
        return np.where(pos, Y/np.where(pos, E, 1.0), 0.0)
    share = share_of(keys)
    ion_share = share_of(ion_keys)

    def eta(E0):
        return np.interp(E0, E[1:], share[1:])

    def ionization_share(E0):
        return np.interp(E0, E[1:], ion_share[1:])
    eta.ionization_share = ionization_share
    eta.record = sol
    return eta


def _ionization_energy_eV(sp):
    """The first ionization energy [eV] of an absorber of the column."""
    import electron_degradation_spencer_fano as sf
    table = dict(IONIZATION_ENERGY_EV, He=sf.I_HE, H=sf.I_H, H2=sf.I_H2)
    if sp not in table:
        sch.refuse('no ionization energy is stated for the absorber %s'
                   ' (IONIZATION_ENERGY_EV)' % sp)
    return table[sp]


def channel_cross_sections(species, data_dir=None):
    """Photochem's own cross sections of a species [cm^2] on its table
    wavelengths [nm] (photochem_clima_data xsections/<sp>.h5, datasets
    "photoabsorption", "photoionisation", "photodissociation"; the British
    spelling is the files' own identifier): a dict, or None when the
    species has no file."""
    import h5py
    if data_dir is None:
        import photochem_clima_data
        data_dir = os.path.join(os.path.dirname(
            photochem_clima_data.__file__), 'data')
    path = os.path.join(data_dir, 'xsections', species + '.h5')
    if not os.path.exists(path):
        return None
    with h5py.File(path, 'r') as h:
        for k in ('wavelengths', 'photoabsorption', 'photoionisation',
                  'photodissociation'):
            if k not in h or not hasattr(h[k], 'shape'):
                sch.refuse('%s holds no dataset %s' % (path, k))
        return dict(wl=np.array(h['wavelengths'], dtype=float),
                    absorption=np.array(h['photoabsorption'], dtype=float),
                    ionisation=np.array(h['photoionisation'], dtype=float),
                    dissociation=np.array(h['photodissociation'],
                                          dtype=float),
                    path=path, sha=sch.sha256_file(path))


# The absorbers of the deposition: wind_face_response.py states them, with
# the response rows they owe (REQUIRED_RESPONSE_NAMES).
XRAY_COLUMN_ABSORBERS = wfr.DEPOSITION_ABSORBERS
# Absorbers whose tabulated ionisation is an atomic continuum: no absorption
# longward of the ionization threshold.  He: I = 24.587389 eV (NIST ASD),
# 50.4259 nm; the 0.3.4 He table (Huebner 2015) has its last row at
# 51.75 nm (7.47e-18 cm^2), so linear interpolation from the 47.44 nm row
# puts absorption at 50.43-51.75 nm that ground-state He does not have (its
# resonance lines are not in the table and are stated as not included).
# H: I = 13.598434 eV (NIST ASD), 91.1753 nm; only the ionisation of the
# 91.2 nm row's cell beyond it is cut; the Lyman-series absorption above
# the edge is bound-bound and stays (unassigned).  The ionisation of the
# MOLECULES beyond their first ionization energy (CH4 98.3-120 nm, H2O
# 98.2-99.0, HCN 91.2-92.6, C2H2 108.8-109.8, N2 79.6-79.9, CO 88.5, CO2
# 90.0, H2 80.4, NH3 123.2-124.1 nm) lies in rows of real molecular
# absorption (bands; 0.1 nm rows straddling the threshold): not cut, it
# creates no ion and is unassigned.  The shells of the independent-atom
# approximation are atomic continua and are cut the same way.  The tables
# are not edited; Photochem uses the He table as it is.
ATOMIC_CONTINUUM_ABSORBERS = ('He', 'H', 'C', 'N', 'O')
# the response-row and photon-rate name of each channel of the tables
CHANNEL_ROW_PREFIX = dict(ionisation='photoionization',
                          dissociation='photodissociation',
                          unassigned='unassigned')


def _table_extended(tab, hold_max):
    """The table with each end row held over one table spacing beyond its
    end where that spacing is not wider than `hold_max` (the spectrum's
    cell: the row then stands for a bin no wider than a cell), as
    (wl, a, i, d)."""
    w = tab['wl']
    k = ('absorption', 'ionisation', 'dissociation')
    vals = [tab[c] for c in k]
    if w.size < 2:
        return [w] + vals
    s0, s1 = w[1] - w[0], w[-1] - w[-2]
    pre = s0 <= hold_max*(1.0 + 1e-9)
    post = s1 <= hold_max*(1.0 + 1e-9)
    out = [np.concatenate([[w[0] - s0] if pre else [], w,
                           [w[-1] + s1] if post else []])]
    for v in vals:
        out.append(np.concatenate([[v[0]] if pre else [], v,
                                   [v[-1]] if post else []]))
    return out


def _part_above_threshold(lo, hi, lam_th, top):
    """(width of [lo, min(hi, top)] above the threshold, i.e. at wavelengths
    below lam_th, its midpoint) of each cell; width 0 where none."""
    up = np.minimum(np.minimum(hi, top), lam_th)
    width = np.clip(up - lo, 0.0, None)
    return width, np.where(width > 0.0, 0.5*(lo + up), 0.0)


# THE SPARSE X-RAY ROWS OF THE MOLECULAR TABLES.  Below a few nm the 0.3.4
# molecular tables (Huebner 2015 parts) hold a few rows several nm apart,
# and linear interpolation between them crosses the C, N, O K edges and the
# power-law fall of the continuum: MEASURED against the independent Henke
# et al. 1993 atomic sums at 1-20 nm, table / Henke 0.05-5 (N2 0.05 at
# 3 nm, CO 0.11 at 4 nm, H2O 0.32 at 2 nm, H2 4.95 at 2 nm), while the
# Verner independent-atom sum agrees with Henke to 0.94-1.10 (1.2 in the
# C L region at 5-6 nm) (scratch_wind_face_adapter_20261117/
# iaa_tables_comparison.txt).  So below XRAY_TABLE_LIMIT a molecule takes the
# independent-atom cross section in place of its table (the table is not
# edited).  The limit of each molecule, from its own table: the largest
# tabulated wavelength not above min(lambda_dense, lambda_100eV), where
# lambda_dense is where the table becomes dense (every row spacing from
# there to 100 nm at most XRAY_DENSE_SPACING_NM, so no interpolation across
# an atomic edge) and lambda_100eV = hc/100 eV = 12.40 nm (above 100 eV the
# molecular structure of the continuum is small away from the edges;
# measured here as Verner/Henke 0.94-1.10 and table/Henke 0.92-1.06 where
# the tables are dense).  Free atoms keep their tables.
XRAY_DENSE_SPACING_NM = 0.11
XRAY_IAA_MIN_EV = 100.0


def xray_table_limit_nm(sp, tab):
    """The wavelength [nm] below which a molecule takes the independent-atom
    cross section in place of its table (block above); None for a free atom
    or a table dense from its start."""
    if sp in ATOMIC_CONTINUUM_ABSORBERS:
        return None
    w = np.asarray(tab['wl'], dtype=float)
    gaps = np.where((np.diff(w) > XRAY_DENSE_SPACING_NM) & (w[1:] < 100.0))[0]
    lam_dense = w[gaps[-1] + 1] if gaps.size else w[0]
    cap = min(lam_dense, HC_EV_NM/XRAY_IAA_MIN_EV)
    rows = w[w <= cap*(1.0 + 1e-12)]
    if rows.size == 0 or rows[-1] <= w[0]:
        return None
    return float(rows[-1])


def absorber_channels(sp, tab, lam, lo, hi, edge, hold_max=None, I_s=None,
                      atoms=None, missing='refuse'):
    """The channel cross sections of one absorber on the spectral intervals
    lo..hi [nm] (midpoints lam; the deposition takes them below `edge`),
    after the coverage rule and the branch-excess rule (block above).
    The intervals are those of subinterval_cells: none straddles a
    threshold, so each lies wholly above or below every shell's threshold.
    `hold_max`: the spectrum's cell width (the end-row hold); `I_s`: the
    first ionization energy (default IONIZATION_ENERGY_EV; for a surveyed
    species without one, its tabulated ionisation is counted as
    absorption only); `atoms`: the formula for the independent-atom sum
    (default atomic_photoionization_verner.MOLECULE_ATOMS); `missing`:
    'refuse' (deposition absorbers) or 'mark' (surveyed species: an
    interval without table or independent-atom coverage gets zero here and
    is marked in `missing`, for the survey's sum-rule bound).

    Returns a dict: absorption, dissociation [cm^2]; `ion_parts`, one per
    ionizing shell, each with its threshold I [eV], and for the deposited
    part (`dep`) and the whole cell (`full`) the ionizing cross section
    [cm^2] (the tabulated one times the share of the cell above the
    threshold) and the midpoint wavelength of that share [nm];
    `unassigned_dep`, `unassigned_full` [cm^2] (absorption - ionizing -
    dissociation, the tabulated ionisation below the threshold included);
    the masks and records of the coverage, the excess and the
    below-threshold ionisation."""
    import atomic_photoionization_verner as apv
    if hold_max is None:
        hold_max = float(np.max(hi - lo))
    w_ext, a_ext, i_ext, d_ext = _table_extended(tab, hold_max)
    a = np.interp(lam, w_ext, a_ext, left=0.0, right=0.0)
    i = np.interp(lam, w_ext, i_ext, left=0.0, right=0.0)
    d = np.interp(lam, w_ext, d_ext, left=0.0, right=0.0)
    t0, t1 = float(tab['wl'][0]), float(tab['wl'][-1])
    dep = lo < edge
    held = dep & (((lam < t0) & (lam >= w_ext[0])) |
                  ((lam > t1) & (lam <= w_ext[-1])))
    short = dep & (lam < w_ext[0])
    long_ = dep & (lam > w_ext[-1])
    if I_s is None:
        I_s = (_ionization_energy_eV(sp) if missing == 'refuse' or
               sp in IONIZATION_ENERGY_EV or sp in ATOMIC_CONTINUUM_ABSORBERS
               else np.inf)
    atoms = apv.MOLECULE_ATOMS.get(sp) if atoms is None else atoms
    formula = apv.molecule_shells(sp, np.array([1.0e3]), atoms) is not None
    iaa = np.zeros_like(lam, dtype=bool)
    gap = np.zeros_like(lam, dtype=bool)
    if np.any(long_):
        if sp in ATOMIC_CONTINUUM_ABSORBERS:
            # a free atom: up to its threshold the atomic continuum of the
            # Verner fits fills the gap (N ends at 84.9 nm against 85.31,
            # O at 91.0 against 91.04); beyond it the continuum is zero and
            # its lines are not in the table (stated as not included)
            iaa |= long_ & (lo < HC_EV_NM/I_s)
        else:
            gap |= long_
    if np.any(short):
        # the independent-atom sum where it holds (above XRAY_IAA_MIN_EV)
        ok = short & (lam < HC_EV_NM/XRAY_IAA_MIN_EV) & formula
        iaa |= ok
        gap |= short & ~ok
    if np.any(gap):
        if missing == 'refuse':
            sch.refuse('%s: no photoabsorption table and no independent-atom'
                       ' coverage at %.3f-%.3f nm of the deposition (table'
                       ' %.3f-%.3f nm); a missing table is not a zero'
                       % (sp, lo[gap].min(), hi[gap].max(), t0, t1))
        # a surveyed species ('mark'): no absorption here from this
        # function; the survey adds, for the marked intervals, the
        # sum-rule bound on the species' integrated absorption
        # (sum_rule_absorption_bound in absorbed_energy_by_species)
        a = np.where(gap, 0.0, a)
        i = np.where(gap, 0.0, i)
        d = np.where(gap, 0.0, d)
    lam_x = xray_table_limit_nm(sp, tab) if formula else None
    if lam_x is not None:
        iaa = iaa | (dep & (lam < lam_x))
    if np.any(iaa) and not formula:
        sch.refuse('%s: no independent-atom formula for %.3f-%.3f nm'
                   % (sp, lam[iaa].min(), lam[iaa].max()))
    if np.any(a < 0.0) or np.any(i < 0.0) or np.any(d < 0.0) or \
            not np.all(np.isfinite(a + i + d)):
        sch.refuse('%s: a negative or non-finite cross section' % sp)
    bad = (a <= 0.0) & (i + d > 0.0)
    if missing == 'refuse' and np.any(bad):
        sch.refuse('%s: a channel cross section without absorption at %.3f'
                   ' nm' % (sp, lam[bad][0]))
    pos = a > 0.0
    excess = np.where(pos, (i + d - a)/np.where(pos, a, 1.0), 0.0)
    # a surveyed species ('mark') contributes its absorption only: its
    # branch split is not used, and its excess is not refused (CH3OH in the
    # 0.3.4 table: 2.2e-4 at 63.4-63.8 nm)
    if missing == 'refuse' and np.any(excess > BRANCH_EXCESS_REFUSE):
        k = int(np.argmax(excess))
        sch.refuse('%s: ionisation + dissociation exceed the absorption by'
                   ' %.3e of it at %.3f nm (limit %.0e)'
                   % (sp, excess[k], lam[k], BRANCH_EXCESS_REFUSE))
    scaled = excess > 0.0
    scale = np.where(scaled, a/np.where(scaled, i + d, 1.0), 1.0)
    i, d = i*scale, d*scale
    u = np.maximum(a - i - d, 0.0)
    # ionizing shells: the table's first ionization, and in the
    # independent-atom samples every shell of every atom
    # (label, threshold, cross section, continuum of an atom: its part
    # longward of the threshold is an interpolation tail and is cut)
    shells = [('%s (table)' % sp, I_s, np.where(iaa, 0.0, i),
               sp in ATOMIC_CONTINUUM_ABSORBERS)]
    if np.any(iaa):
        E_iaa = HC_EV_NM/lam[iaa]
        a_iaa = np.zeros(int(iaa.sum()))
        for label, th, sig in apv.molecule_shells(sp, E_iaa, atoms):
            full = np.zeros_like(lam)
            full[iaa] = sig
            shells.append((label, th, full, True))
            a_iaa += sig
        a = np.where(iaa, 0.0, a)
        a[iaa] = a_iaa
        d = np.where(iaa, 0.0, d)
        u = np.where(iaa, 0.0, u)
        excess = np.where(iaa, 0.0, excess)
        scaled = scaled & ~iaa
    wdep = np.clip(np.minimum(hi, edge) - lo, 0.0, None)
    wfull = hi - lo
    parts = []
    below_dep = np.zeros_like(lam)
    below_full = np.zeros_like(lam)
    cut = np.zeros_like(lam)
    for label, th, sig, atomic in shells:
        lam_th = HC_EV_NM/th
        wd, md = _part_above_threshold(lo, hi, lam_th, edge)
        wf, mf = _part_above_threshold(lo, hi, lam_th, np.inf)
        fd = np.where(wdep > 0.0, wd/np.where(wdep > 0.0, wdep, 1.0), 0.0)
        ff = wf/wfull
        parts.append(dict(label=label, I=th, sig_dep=sig*fd, lam_dep=md,
                          sig_full=sig*ff, lam_full=mf))
        if atomic:
            # an atomic continuum has no absorption longward of its
            # threshold: the tail is removed from the absorption
            cut += sig*np.where(wdep > 0.0, 1.0 - fd, 1.0 - ff)
        else:
            below_dep += sig*(1.0 - fd)
            below_full += sig*(1.0 - ff)
    a = np.maximum(a - cut, 0.0)
    # independent-atom samples within NEAR_EDGE_EV above an inner-shell
    # threshold (above 100 eV), where molecular near-edge structure is not
    # represented
    E_s = HC_EV_NM/lam
    near = np.zeros_like(lam, dtype=bool)
    for pt in parts[1:]:
        if pt['I'] > 100.0:
            near |= iaa & (E_s >= pt['I']) & (E_s < pt['I'] + NEAR_EDGE_EV)
    return dict(absorption=a, dissociation=d, ion_parts=parts, near_edge=near,
                unassigned_dep=u + below_dep, unassigned_full=u + below_full,
                ionisation_below_threshold=below_dep,
                continuum_tail_cut=cut,
                excess=np.maximum(excess, 0.0), scaled=scaled,
                table_range=(t0, t1), iaa=iaa, held=held, xray_limit_nm=lam_x,
                missing=gap,
                ionisation=sum(pt['sig_dep'] for pt in parts))


def subinterval_cells(wl, edge, thresholds_eV):
    """The spectral intervals of the deposition: the cells of the samples
    below the face file's end, each split at the climate edge and at every
    threshold wavelength hc/I (thresholds_eV) inside it, so that no interval
    straddles a threshold or the edge and every interval is attenuated with
    its own optical depth (a cell-averaged opacity in the Beer law would
    give 1 - exp(-f tau) for a fraction f of a cell that absorbs, where the
    split gives f (1 - exp(-tau))).  Returns (parent sample index into the
    attenuated samples, lo, hi) [nm]."""
    wl = np.asarray(wl, dtype=float)
    edges = sample_cells(wl)
    resp = np.where(wl < WIND_FACE_TAU_LAMBDA_MAX_NM)[0]
    cuts = sorted(set([float(edge)] + [HC_EV_NM/float(I) for I in thresholds_eV
                                       if np.isfinite(I) and I > 0.0]))
    cuts = np.array(cuts)
    par, lo, hi = [], [], []
    for k, j in enumerate(resp):
        a, b = edges[j], edges[j + 1]
        inner = cuts[(cuts > a) & (cuts < b)]
        pts = np.concatenate([[a], inner, [b]])
        par.extend([k]*(pts.size - 1))
        lo.extend(pts[:-1])
        hi.extend(pts[1:])
    return np.array(par, dtype=int), np.array(lo), np.array(hi)


def deposition_thresholds(species, atoms_of=None):
    """Threshold energies [eV] that split the spectral cells: each
    species' first ionization energy (where stated) and every shell of the
    atoms of its formula."""
    import atomic_photoionization_verner as apv
    out = []
    for sp in species:
        if sp in IONIZATION_ENERGY_EV or sp in ('He', 'H', 'H2'):
            out.append(_ionization_energy_eV(sp))
        atoms = (atoms_of or {}).get(sp) or apv.MOLECULE_ATOMS.get(sp)
        if atoms:
            out.extend(apv.shell_thresholds(atoms))
    return out


def xray_deposit_in_column(z, n_tot, mix, wl, F_top, mu, beam, eta,
                           xs=None, data_dir=None, deposit_edge_nm=100.0, spectral_events=False):
    """Energy the column absorbs from the transmitted flux below
    `deposit_edge_nm` (the climate model's first wavelength edge), split by
    channel (block above), on the chemistry's own levels, and the response
    of the frozen column to the face flux.

    z [cm] ascending cell centres (top cell last, its face the matching
    face), n_tot [cm^-3], mix {species: mixing ratio}, wl [nm] the
    spectrum's samples, F_top [erg cm^-2 s^-1 nm^-1] the flux at the face
    normal to each beam ([B, L], or [L] for every beam), `mu`/`beam` the
    beams' direction cosines and fractions.  Each level holds the cell of
    width np.gradient(z) about it (the top cell's upper face the matching
    face); each cell absorbs what crosses its upper face minus what leaves
    its lower face (energy-conserving at any optical depth of a cell).
    `xs` {species: dict of channel_cross_sections} replaces the files.

    Returns (q_abs, q_heat) [erg cm^-3 s^-1] and a record: incident,
    absorbed, heat, heat_share, by_absorber (absorbed energy), the ledger
    (LEDGER_KEYS, by depth `ledger_depth` and integrated `ledger`, with its
    closure), the column's absorbed photon rates of every channel
    [photons cm^-2 s^-1] (`photon_rates`, deposition band;
    `photon_rates_response`, below 120.1 nm), the rate coefficients of
    every channel at the column top [s^-1] (`top_rates`, below 120.1 nm),
    the branch-excess and coverage records, the boundary cell, and the
    response weights on the samples below the face file's end (`response`:
    wl; the deposited-heat row [B, L] in nm, so that it times the face flux
    summed over beams and samples is the column's deposited direct heat
    [erg cm^-2 s^-1]; the column-top rows {name: [B, L]} = beam x sigma_X
    lambda/(h c) x cell width [cm^2 erg^-1 nm], so that a row times the
    face flux is the photolysis or photoionization rate coefficient J_X at
    the column top [s^-1], design rev3 R1)."""
    z = np.asarray(z, dtype=float)
    n_tot = np.asarray(n_tot, dtype=float)
    wl = np.asarray(wl, dtype=float)
    mu = np.atleast_1d(np.asarray(mu, dtype=float))
    beam = np.atleast_1d(np.asarray(beam, dtype=float))
    if not np.isfinite(deposit_edge_nm):
        sch.refuse('the deposition edge is not finite')
    edges = sample_cells(wl)
    # The deposition takes exactly the spectrum below the edge, the climate
    # model (inter2 over its bins from that edge up) exactly the spectrum
    # above it: the cell holding the edge is split there, so the two meet
    # without gap or overlap.  A spectrum wholly on one side of the edge
    # leaves the other side empty.
    if deposit_edge_nm > WIND_FACE_TAU_LAMBDA_MAX_NM:
        sch.refuse('the deposition edge %.4f nm lies above the face file\'s'
                   ' end %.1f nm' % (deposit_edge_nm,
                                     WIND_FACE_TAU_LAMBDA_MAX_NM))
    # the samples of the response: those the face file attenuates
    resp = wl < WIND_FACE_TAU_LAMBDA_MAX_NM
    lam_p = wl[resp]
    hold_max = float(np.max(np.diff(edges)[resp]))
    k_edge = int(np.clip(np.searchsorted(edges, deposit_edge_nm,
                                         side='right') - 1, 0, wl.size - 1))
    boundary = dict(edge_nm=float(deposit_edge_nm),
                    sample_nm=float(wl[k_edge]),
                    cell_nm=(float(edges[k_edge]), float(edges[k_edge + 1])),
                    deposited_nm=float(np.clip(
                        deposit_edge_nm - edges[k_edge], 0.0,
                        edges[k_edge + 1] - edges[k_edge])))
    F_p = np.asarray(F_top, dtype=float)
    F_p = np.broadcast_to(F_p if F_p.ndim == 2 else F_p[None, :],
                          (mu.size, wl.size))[:, resp]
    w = np.gradient(z)
    present = []
    for sp in XRAY_COLUMN_ABSORBERS:
        if sp not in mix:
            continue
        tab = xs.get(sp) if xs is not None else \
            channel_cross_sections(sp, data_dir)
        if tab is None:
            continue
        if not isinstance(tab, dict):
            sch.refuse('the cross sections of %s are not a channel table'
                       ' (channel_cross_sections)' % sp)
        present.append((sp, tab))
    # the spectral intervals (subinterval_cells): every quantity below is
    # on them; the response weights are summed back onto the samples
    par, lo, hi = subinterval_cells(
        wl, deposit_edge_nm, deposition_thresholds([sp for sp, _ in present]))
    lam = 0.5*(lo + hi)
    dlam_full = hi - lo
    dlam_dep = np.clip(np.minimum(hi, deposit_edge_nm) - lo, 0.0, None)
    F = F_p[:, par]
    E = HC_EV_NM/lam
    photons_per_erg = lam/(HC_ERG_NM)
    absorbers = []
    for sp, tab in present:
        ch = absorber_channels(sp, tab, lam, lo, hi, deposit_edge_nm,
                               hold_max=hold_max)
        n = np.asarray(mix[sp], dtype=float)*n_tot
        # the column of each level's cell (width w, the depth weights of
        # every integral here) and the column above the cell's upper face,
        # from the matching face (the top cell's upper face) down
        col = n*w
        N_up = np.concatenate([np.cumsum(col[::-1])[::-1][1:], [0.0]])
        I_s = _ionization_energy_eV(sp)
        fsi = getattr(eta, 'ionization_share', None)
        a = ch['absorption']
        pos = a > 0.0

        def over_a(x):
            return np.where(pos, x/np.where(pos, a, 1.0), 0.0)
        # energy shares of the absorbed energy in the deposited part of each
        # cell (sum 1 where a > 0): each ionizing shell's part above its
        # threshold, at the photon energy of that part (>= its threshold)
        share = {k: np.zeros_like(lam) for k in LEDGER_KEYS}
        for pt in ch['ion_parts']:
            fk = over_a(pt['sig_dep'])
            on = fk > 0.0
            Ek = np.where(on, HC_EV_NM/np.where(on, pt['lam_dep'], 1.0), 1.0)
            Epe = np.where(on, np.maximum(Ek - pt['I'], 0.0), 0.0)
            heat = eta(Epe)
            sec = fsi(Epe) if fsi is not None else np.zeros_like(Epe)
            # the binding of the ionized shell up to the absorber's first
            # ionization energy, and above it (inner-shell vacancy or
            # excited ion state; its relaxation is not followed)
            share['ionization_primary'] += fk*min(pt['I'], I_s)/Ek
            share['inner_shell_vacancy'] += fk*max(pt['I'] - I_s, 0.0)/Ek
            share['direct_heat'] += fk*Epe/Ek*heat
            share['photoelectron_secondary_ionization'] += fk*Epe/Ek*sec
            share['photoelectron_excitation_other'] += \
                fk*Epe/Ek*(1.0 - heat - sec)
        share['dissociation'] = over_a(ch['dissociation'])
        share['unassigned'] = over_a(ch['unassigned_dep'])
        f = dict(dissociation=share['dissociation'],
                 unassigned=share['unassigned'],
                 unassigned_full=over_a(ch['unassigned_full']),
                 below_threshold=over_a(ch['ionisation_below_threshold']))
        absorbers.append(dict(sp=sp, ch=ch, n=n, col=col, N_up=N_up, f=f,
                              share=share,
                              I=I_s, sha=tab.get('sha')))
    if not absorbers:
        sch.refuse('the column carries no absorber with a Photochem'
                   ' cross-section table')
    # Each cell absorbs exactly what crosses its upper face minus what
    # leaves its lower face, exp(-tau_up/mu) (1 - exp(-dtau/mu)), shared
    # among the absorbers by their opacity in the cell: energy is conserved
    # however thick a cell is (a cell-centre attenuation times the cell's
    # opacity is not, once dtau/mu ~ 1).
    tau_up = sum(ab['ch']['absorption'][None, :]*ab['N_up'][:, None]
                 for ab in absorbers)                            # (nz, nl)
    dtau = sum(ab['ch']['absorption'][None, :]*ab['col'][:, None]
               for ab in absorbers)
    thick = dtau > 0.0
    q_abs = np.zeros(z.size)
    ledger_depth = {k: np.zeros(z.size) for k in LEDGER_KEYS}
    event_spectra = {}
    by_sp = {}
    rates = {}
    rates_resp = {}
    top_rates = {}
    W_heat = np.zeros((mu.size, lam.size))
    W_photon = {}
    excess_energy = {}
    below_energy = {}
    coverage_energy = {}
    for b, (m, bf) in enumerate(zip(mu, beam)):
        # the energy each cell absorbs per unit horizontal area and unit
        # face flux density of the beam, all absorbers together
        cell = bf*m*np.exp(-tau_up/m) * \
            -np.expm1(-dtau/m)
        per_opacity = np.where(thick, cell/np.where(thick, dtau, 1.0), 0.0)
        for ab in absorbers:
            sp = ab['sp']
            # absorbed in the cell by this absorber per unit face flux
            # density, per unit horizontal area (Gc) and per unit volume (G)
            Gc = per_opacity*ab['col'][:, None]*ab['ch']['absorption'][None, :]
            G = Gc/w[:, None]
            Gw = np.sum(Gc, axis=0)                  # column, per unit flux
            dep = G*(F[b]*dlam_dep)[None, :]          # erg cm^-3 s^-1 / bin
            q = dep.sum(axis=1)
            q_abs += q
            by_sp[sp] = by_sp.get(sp, 0.0) + float(np.sum(q*w))
            for k in LEDGER_KEYS:
                ledger_depth[k] += (dep*ab['share'][k][None, :]).sum(axis=1)
            W_heat[b] += Gw*ab['share']['direct_heat']*dlam_dep
            pos = ab['ch']['absorption'] > 0.0
            xr = np.where(pos, ab['ch']['excess'], 0.0)
            excess_energy[sp] = excess_energy.get(sp, 0.0) + float(
                np.sum(Gw*F[b]*dlam_dep*xr))
            below_energy[sp] = below_energy.get(sp, 0.0) + float(
                np.sum(Gw*F[b]*dlam_dep*ab['f']['below_threshold']))
            for key, sel in (('iaa', ab['ch']['iaa']),
                             ('held', ab['ch']['held']),
                             ('near_edge', ab['ch']['near_edge'])):
                coverage_energy[(sp, key)] = coverage_energy.get(
                    (sp, key), 0.0) + float(np.sum((Gw*F[b]*dlam_dep)[sel]))
            # photons of each channel: absorbed in the column (deposited
            # part `rates`, whole cells `rates_resp`) and the rate
            # coefficient at the column top (the matching face: the beam's
            # photons crossing the face, no column attenuation) with its
            # response row
            a_ = ab['ch']['absorption']
            pos_ = a_ > 0.0
            terms = {}
            for part_index, pt in enumerate(ab['ch']['ion_parts']):
                if spectral_events:
                    key = (sp, 'ionization', part_index, float(pt['I']))
                    fraction = pt['sig_dep'] / np.where(pos_, a_, 1.0)
                    value = dep * (fraction * pt['lam_dep'] / HC_ERG_NM)
                    if key in event_spectra:
                        event_spectra[key] += value
                    else:
                        event_spectra[key] = value
                t = terms.setdefault('ionisation', [0.0, 0.0, 0.0])
                fd = np.where(pos_, pt['sig_dep']/np.where(pos_, a_, 1.0),
                              0.0)
                ff = np.where(pos_, pt['sig_full']/np.where(pos_, a_, 1.0),
                              0.0)
                t[0] = t[0] + fd*pt['lam_dep']/HC_ERG_NM*dlam_dep
                t[1] = t[1] + ff*pt['lam_full']/HC_ERG_NM*dlam_full
                t[2] = t[2] + pt['sig_full']*pt['lam_full']/HC_ERG_NM \
                    * dlam_full
            terms['dissociation'] = [
                ab['f']['dissociation']*photons_per_erg*dlam_dep,
                ab['f']['dissociation']*photons_per_erg*dlam_full,
                ab['ch']['dissociation']*photons_per_erg*dlam_full]
            terms['unassigned'] = [
                ab['f']['unassigned']*photons_per_erg*dlam_dep,
                ab['f']['unassigned_full']*photons_per_erg*dlam_full, None]
            for c, (wd, wf, wtop) in terms.items():
                name = '%s:%s' % (CHANNEL_ROW_PREFIX[c], sp)
                if spectral_events and c != 'ionisation':
                    key = (sp, c, 0, 0.0)
                    value = G * (wd * F[b])
                    if key in event_spectra:
                        event_spectra[key] += value
                    else:
                        event_spectra[key] = value
                rates[name] = rates.get(name, 0.0) + float(
                    np.sum(Gw*wd*F[b]))
                rates_resp[name] = rates_resp.get(name, 0.0) + float(
                    np.sum(Gw*wf*F[b]))
                if wtop is None:
                    continue
                top_rates[name] = top_rates.get(name, 0.0) + float(
                    bf*np.sum(wtop*F[b]))
                row = W_photon.setdefault(name, np.zeros((mu.size,
                                                          lam.size)))
                row[b] += bf*wtop
    q_heat = ledger_depth['direct_heat']
    incident = float(np.sum(beam*mu*np.sum(F*dlam_dep[None, :], axis=1)))
    absorbed = float(np.sum(q_abs*w))
    ledger = {k: float(np.sum(v*w)) for k, v in ledger_depth.items()}
    total = sum(ledger.values())
    closure = (total - absorbed)/absorbed if absorbed > 0.0 else \
        (0.0 if total == 0.0 else np.inf)
    if not abs(closure) <= LEDGER_CLOSURE_TOL:
        sch.refuse('the deposition ledger does not close: sum of the'
                   ' channels %.12e against the absorbed %.12e erg/cm2/s'
                   % (total, absorbed))
    coverage = {}

    def n_samples(mask):
        """the number of spectrum samples (cells) a set of intervals
        touches"""
        return int(np.unique(par[mask]).size)
    for ab in absorbers:
        t0, t1 = ab['ch']['table_range']
        e = np.sum(beam[:, None]*mu[:, None]*F*dlam_dep[None, :], axis=0)
        sp = ab['sp']
        dep_b = dlam_dep > 0.0
        coverage[sp] = dict(
            table_nm=(t0, t1),
            independent_atom_samples=n_samples(ab['ch']['iaa'] & dep_b),
            independent_atom_incident=float(np.sum(e[ab['ch']['iaa']])),
            independent_atom_absorbed=coverage_energy.get((sp, 'iaa'), 0.0),
            independent_atom_near_edge_absorbed=coverage_energy.get(
                (sp, 'near_edge'), 0.0),
            end_row_held_samples=n_samples(ab['ch']['held'] & dep_b),
            end_row_held_absorbed=coverage_energy.get((sp, 'held'), 0.0),
            ionisation_below_threshold_samples=n_samples(
                (ab['ch']['ionisation_below_threshold'] > 0.0) & dep_b),
            ionisation_below_threshold_absorbed=below_energy.get(sp, 0.0),
            continuum_tail_cut_samples=n_samples(
                (ab['ch']['continuum_tail_cut'] > 0.0) & dep_b),
            max_excess=float(np.max(ab['ch']['excess'])),
            n_scaled=n_samples(ab['ch']['scaled'] & (dlam_dep > 0.0)),
            excess_flagged=bool(np.any(ab['ch']['excess'][dlam_dep > 0.0]
                                       > BRANCH_EXCESS_RECORD)),
            scaled_energy=excess_energy.get(ab['sp'], 0.0),
            I_eV=ab['I'], table_sha=ab['sha'])
    # rows whose weights are all zero are not response rows (no flux of
    # that channel can reach the column through these samples)
    W_photon = {k: v for k, v in W_photon.items() if np.any(v > 0.0)}

    def onto_samples(Wsub):
        """response weights of the intervals summed onto their samples"""
        Wp = np.zeros((mu.size, lam_p.size))
        for b in range(mu.size):
            np.add.at(Wp[b], par, Wsub[b])
        return Wp
    W_heat = onto_samples(W_heat)
    W_photon = {k: onto_samples(v) for k, v in W_photon.items()}
    dep_band = dlam_dep > 0.0
    rec = dict(incident=incident, absorbed=absorbed,
               heat=ledger['direct_heat'], by_absorber=by_sp,
               band_nm=((float(lo[dep_band][0]), float(min(
                   deposit_edge_nm, hi[dep_band][-1])))
                        if np.any(dep_band) else (np.nan, np.nan)),
               ledger=ledger, ledger_depth=ledger_depth,
               ledger_closure=float(closure), photon_rates=rates,
               photon_rates_response=rates_resp, top_rates=top_rates,
               coverage=coverage,
               boundary=boundary,
               response=dict(wl=lam_p, mu=mu, beam=beam, energy_flux=F_p,
                             heat=W_heat, photon=W_photon))
    rec['heat_share'] = rec['heat']/rec['absorbed'] if rec['absorbed'] > 0 \
        else 0.0
    if spectral_events:
        rec['native_events'] = (lo, hi, event_spectra)
    return q_abs, q_heat, rec


# What main() hands the column energy balance: the face file, the stellar
# flux at the planet and the geometry (filled only when
# --wind-face-optical-depth is given; empty, nothing changes), and the
# geometry every run uses (face_geometry).
FACE_RADIATION = {}
FACE_GEOMETRY = {}
# The eddy heat transport of the reference column and of the column energy
# balance (--eddy-heat-transport): 'kzz', the K_zz(p [bar]) the chemistry is
# solved with (lower_profile_schema.eddy_diffusion_coefficient, the one
# definition), and 'radiative_flux', the net upward radiative flux of the
# reference climate column it was solved with
# (radiative_convective_column.net_flux_function); empty when off.
EDDY_HEAT = {}
# number-of-zenith-angles of the climate settings file
# (photochem.utils.settings_file_for_climate default; the k05
# climate_settings.yaml states 4); radiative_convective_column refuses a
# climate object with another count when the convention changes its angles.
CLIMATE_ZENITH_ANGLES = 4


def wind_face_attenuation_note(wl, F0, t_pc, t_cl, geometry, face):
    """One sentence for the log and the profile notes: the power the wind's
    face file removes from what each column model takes, by band, per unit
    horizontal area of the model (its own energy factor)."""
    bands = (('X-ray 0.9-10 nm', 0.0, 10.0), ('EUV 10-91.2 nm', 10.0, 91.2),
             ('91.2-100 nm', 91.2, 100.0), ('100-120.1 nm', 100.0, 120.1))
    parts = []
    for name, lo, hi in bands:
        e0 = band_power(wl, F0, lo, hi)
        ep = band_power(wl, F0*t_pc, lo, hi)
        ec = band_power(wl, F0*t_cl, lo, hi)
        parts.append('%s %.4g -> Photochem %.4g, climate %.4g'
                     % (name, e0, ep, ec))
    return ('wind face file %s (producer %s, sha256 %s, xi_w %.3g, %d H2'
            ' layers): stellar band powers at normal incidence [erg cm^-2'
            ' s^-1] before and after the wind, %s; face geometry %s,'
            ' horizontal energy factors Photochem %.4f, climate %.4f'
            % (os.path.basename(face['path']),
               face['producer'].split()[0].rstrip(':'),
               face['sha'][:16], face['dilution'], len(face['layers']),
               '; '.join(parts), geometry['name'],
               geometry['photochem_energy_factor'],
               geometry['climate_energy_factor']))


def write_face_radiation_record(args, geometry, xi_wind, face, face_note,
                                column_heat):
    """`wind_face_radiation.txt` beside the profile: the face convention,
    the wind's face file and what it removed, the attenuation statement of
    the profile header, and the deposition of the transmitted X-ray/EUV in
    the column: its energy ledger integrated (header lines) and by depth on
    the chemistry levels (the data rows), the channel photon rates, the
    branch-excess and table-coverage records, the 100 nm boundary cell and
    the self-consistency of the response record."""
    _strict_heat_gate(args, column_heat)
    path = os.path.join(args.run_dir, 'wind_face_radiation.txt')
    g = geometry
    with open(path, 'w') as f:
        f.write('# radiation through the matching face\n')
        f.write('# face_geometry %s\n' % g['name'])
        f.write('# wind_dilution %s\n' % ('%.6g' % xi_wind
                                          if xi_wind is not None else 'none'))
        f.write('# photochem_zenith_deg %.6f diurnal_fac %s energy_factor'
                ' %.6f\n' % (g['photochem_zenith_deg'],
                             'own (0.5)' if g['photochem_diurnal_fac'] is None
                             else '%.6f' % g['photochem_diurnal_fac'],
                             g['photochem_energy_factor']))
        f.write('# climate_zenith_u %s photon_scale %s energy_factor %.6f\n'
                % ('own' if g['climate_zenith_u'] is None else
                   ' '.join('%.6f' % u for u in g['climate_zenith_u']),
                   'own (1)' if g['climate_photon_scale'] is None else
                   '%.6f' % g['climate_photon_scale'],
                   g['climate_energy_factor']))
        if face is not None:
            f.write('# wind_face_optical_depth %s sha256 %s producer %s\n'
                    % (os.path.abspath(face['path']), face['sha'],
                       face['producer']))
            f.write('# %s\n' % face_note)
        f.write('# stellar_flux_attenuation %s\n'
                % wfr.attenuation_statement(face))
        xr = (column_heat or {}).get('xray') or {}
        if ((column_heat or {}).get('native_thermal_rates') is not None
                and 'heat_share' not in xr):
            f.write('# direct photoelectron heat: unavailable; no direct'
                    ' deposition spectrum was evaluated\n')
        if xr.get('applied') or 'heat_share' in xr:
            f.write('# direct photoelectron heat: %s; response heat row is'
                    ' direct deposition only, excluding native ion-driver/D2'
                    ' heat and H3+ infrared cooling\n'
                    % ('applied to the thermal equation' if xr.get('applied')
                       else 'diagnostic, replaced by the native source'))
            f.write('# xray_column_incident_flux_cgs %.10E\n' % xr['incident'])
            f.write('# xray_column_absorbed_flux_cgs %.10E\n' % xr['absorbed'])
            f.write('# xray_column_heat_flux_cgs %.10E\n' % xr['heat'])
            f.write('# xray_heat_share %.6f (Spencer-Fano at 1 keV %.6f, x_e'
                    ' %.1e, T_e %.2f K)\n' % (xr['heat_share'], xr['eta_1keV'],
                                             xr['x_e'], xr['T_e']))
            f.write('# xray_half_heat_above_bar %.6E\n' % xr['p_half_heat_bar'])
            f.write('# xray_absorbed_by %s\n' % ' '.join(
                '%s %.6E' % kv for kv in sorted(xr['by_absorber'].items())))
        if xr.get('ledger') is not None:
            bd = xr['boundary']
            f.write('# deposition_band_nm %.6f %.6f (below the climate'
                    ' model\'s first edge; the cell %.4f-%.4f nm of the %.4f'
                    ' nm sample split at %.6f nm, %.4f nm of it deposited)\n'
                    % (xr['band_nm'][0], xr['band_nm'][1], bd['cell_nm'][0],
                       bd['cell_nm'][1], bd['sample_nm'], bd['edge_nm'],
                       bd['deposited_nm']))
            f.write('# ledger_absorbed_cgs %.10E\n' % xr['absorbed'])
            for k in LEDGER_KEYS:
                f.write('# ledger_%s_cgs %.10E\n' % (k, xr['ledger'][k]))
            f.write('# ledger_closure %.3E (sum of the channels over the'
                    ' absorbed, minus 1; tolerance %.0E)\n'
                    % (xr['ledger_closure'], LEDGER_CLOSURE_TOL))
            for name, v in sorted(xr['photon_rates'].items()):
                if v > 0.0:
                    f.write('# photon_rate_deposition_band %s %.10E'
                            ' photons/cm2/s\n' % (name, v))
            for name, v in sorted((xr.get('top_rates_photochem_beams')
                                   or {}).items()):
                f.write('# rate_coefficient_at_column_top %s %.10E s^-1'
                        ' (Photochem\'s beams, samples below 120.1 nm)\n'
                        % (name, v))
            for sp, c in sorted(xr['coverage'].items()):
                f.write('# absorber %s I_eV %.6f table_nm %.4f-%.4f'
                        ' independent_atom_samples %d incident_cgs %.4E'
                        ' absorbed_cgs %.4E (within %.0f eV above an inner'
                        '-shell edge %.4E) end_row_held_samples %d'
                        ' absorbed_cgs %.4E ionisation_below_threshold'
                        '_samples %d absorbed_cgs %.4E'
                        ' continuum_tail_cut_samples %d'
                        ' branch_excess_max %.3E scaled_samples %d'
                        ' flagged_above_%.0E %s scaled_energy_cgs %.4E'
                        ' table_sha256 %s\n'
                        % (sp, c['I_eV'], c['table_nm'][0], c['table_nm'][1],
                           c['independent_atom_samples'],
                           c['independent_atom_incident'],
                           c['independent_atom_absorbed'], NEAR_EDGE_EV,
                           c['independent_atom_near_edge_absorbed'],
                           c['end_row_held_samples'],
                           c['end_row_held_absorbed'],
                           c['ionisation_below_threshold_samples'],
                           c['ionisation_below_threshold_absorbed'],
                           c['continuum_tail_cut_samples'],
                           c['max_excess'], c['n_scaled'],
                           BRANCH_EXCESS_RECORD,
                           'T' if c['excess_flagged'] else 'F',
                           c['scaled_energy'], c['table_sha']))
            sv = xr.get('absorber_survey') or {}
            if sv:
                exc = [v for v in sv.values() if not v['included']]
                f.write('# absorber_survey_excluded_total_share %.4E (upper'
                        ' bound: data part %.4E plus sum-rule part %.4E;'
                        ' limit %.0E on this sum)\n'
                        % (xr['absorber_survey_excluded_share'],
                           sum(v['known_share'] for v in exc),
                           sum(v['bound_share'] for v in exc),
                           ABSORBER_SHARE_LIMIT))
                atol, neg = xr.get('absorber_survey_negatives', (0.0, {}))
                f.write('# absorber_survey_negative_levels_set_to_zero (within'
                        ' the solver tolerance %.1E in mixing ratio): %s\n'
                        % (atol, ' '.join('%s %d' % kv for kv in
                                          sorted(neg.items())) or 'none'))
                dc = xr['absorber_survey_decomposition']
                f.write('# absorber_survey_against_deposition largest'
                        ' relative share difference of the deposition'
                        ' absorbers: same intervals %.3E, survey intervals'
                        ' (quadrature) %.3E, with every species'
                        ' (competition) %.3E (He %.3E)\n'
                        % (dc['identity'], dc['quadrature'],
                           dc['competition'], dc['competition_He']))
            for sp, v in sorted(sv.items(), key=lambda kv: -kv[1]['share']):
                f.write('# absorber_survey %-8s share %.4E (known %.4E,'
                        ' sum-rule bound %.4E) column_above_'
                        '1-1/e_cm2 %.4E %s%s%s\n'
                        % (sp, v['share'], v['known_share'], v['bound_share'],
                           v['column'],
                           'deposition absorber' if v['included']
                           else 'not included',
                           '' if v['has_table'] else ' no table',
                           '' if v['bounded'] is None else
                           ' sum_rule_bound_nm %.3f-%.3f' % v['bounded']))
            rs = xr.get('response_check')
            if rs is not None:
                f.write('# response_record %s: rows %d, beams %d, samples %d;'
                        ' the weights applied to the consumed flux reproduce'
                        ' the column\'s own values to %.3E (largest relative'
                        ' difference)\n'
                        % (wfr.RESPONSE_RECORD_NAME, rs['rows'], rs['beams'],
                           rs['samples'], rs['max_rel']))
            if xr.get('heat_interpolated_over_deposited') is not None:
                f.write('# heat_on_column_balance_nodes: the deposited direct'
                        ' heat, placed with the shape of its heating per unit'
                        ' mass (the interpolation alone gave %.6f of it)\n'
                        % xr['heat_interpolated_over_deposited'])
            f.write('# ledger by depth on the chemistry levels [erg cm^-3'
                    ' s^-1]\n')
            f.write('# columns: p[bar] z[cm] absorbed %s\n'
                    % ' '.join(LEDGER_KEYS))
            L = xr['ledger_depth']
            for i in range(xr['p_bar'].size):
                f.write('%25.17E %25.17E %25.17E %s\n'
                        % (xr['p_bar'][i], xr['z'][i], xr['q_abs'][i],
                           ' '.join('%25.17E' % L[k][i] for k in LEDGER_KEYS)))
        if (column_heat or {}).get('native_thermal_rates') is not None:
            from lower_column.thermal_records import write_native_rates
            write_native_rates(f, *column_heat['native_thermal_rates'])
            if 'final_evaluation' in column_heat:
                from lower_column.thermal_records import write_column_summaries
                write_column_summaries(f, column_heat['final_evaluation'])
    print('wrote %s' % path)


# THE ABSORBER SET.  Every gas species of the mechanism with a nonzero
# column is surveyed on the consumed column at every deposition
# (absorbed_energy_by_species): its share of the energy the column absorbs
# below the climate edge, on split spectral intervals.
#  - Where a cross section is known (the deposition absorbers as the
#    deposition takes them; other species where their table or the
#    independent-atom sum within its validity covers an interval, by the
#    same rules) all species absorb together (cell-exact Beer-Lambert).
#  - Where a species outside the deposition absorbers has no known cross
#    section (outside its table's range, or no table at all), its absorbed
#    energy is bounded by the Thomas-Reiche-Kuhn sum rule:
#        E_x <= sum_b beam_b sum_j N_x(j) N_e (pi e^2/(m_e c))
#                 max over the uncovered intervals of
#                 F_nu,b exp(-tau_known,b(j)/mu_b),
#    N_x(j) its column in level cell j, N_e its electron count, F_nu the face
#    energy flux per unit frequency of beam b (the largest within each
#    interval) and tau_known the optical depth above cell j of the known
#    cross sections only.  Assumptions: the sum rule (the oscillator
#    strengths of ALL bound-bound and bound-free transitions of the species
#    sum to N_e, so integral sigma d nu = N_e pi e^2/(m_e c)); the absorbed
#    energy in a cell is at most n sigma dz times the energy flux reaching it
#    (1 - exp(-tau) <= tau, valid at any optical depth: no thin-limit
#    condition is needed), and the flux reaching it is at most the face flux
#    attenuated by the known absorbers (any further absorber only lowers
#    it); no oscillator strength of the covered ranges is subtracted.
#    A species without a composition of H, He, C, N, O atoms refuses.
#  - The share of a species is (its absorbed energy, known part plus bound)
#    over the absorbed total of the known cross sections; the known part is
#    itself computed without the uncovered opacity (less competition): an
#    upper bound too.
# The gate bounds the SUM of these shares over every species outside
# DEPOSITION_ABSORBERS: above ABSORBER_SHARE_LIMIT it refuses.  The limit
# is 1 percent of the absorbed energy: the
# omitted energy so bounded (at most 0.45 percent at He/H 1000, MEASURED,
# almost all of it the sum-rule part of N2H2, N2H4 and C2H3OH) is far below
# the other uncertainties of the deposition (the photoelectron heating
# efficiency, the cross sections: the molecular X-ray table rows differ
# from the atomic sums by factors 0.05-5, the independent-atom sum by about
# 10-30 percent near the C L region).  Every run records the bound of each
# species and the total, data part and sum-rule part separately.
ABSORBER_SHARE_LIMIT = 1.0e-2
ATOMIC_ELECTRONS = dict(H=1, He=2, C=6, N=7, O=8)
# pi e^2/(m_e c) [cm^2 Hz] (CODATA 2018: e 4.80320471e-10 esu, m_e
# 9.1093837015e-28 g, c 2.99792458e10 cm/s)
PI_E2_OVER_MC = np.pi*4.80320471e-10**2/(9.1093837015e-28*2.99792458e10)
C_CM_S = 2.99792458e10


def absorption_on_intervals(z, n_tot, cols_sig, lam, dl, F, mu, beam):
    """{species: absorbed energy}, the absorbed energy at and above each
    level, and the optical depth above each level cell [B][nz, nl], every
    species absorbing together (cell-exact Beer-Lambert as
    xray_deposit_in_column); cols_sig {species: (cell column [cm^-2] on the
    levels, cross section [cm^2] on the intervals)}."""
    up = {sp: np.concatenate([np.cumsum(c[::-1])[::-1][1:], [0.0]])
          for sp, (c, _) in cols_sig.items()}
    tau_up = sum(sg[None, :]*up[sp][:, None] for sp, (_, sg) in
                 cols_sig.items())
    dtau = sum(sg[None, :]*c[:, None] for sp, (c, sg) in cols_sig.items())
    thick = dtau > 0.0
    absorbed = {sp: 0.0 for sp in cols_sig}
    by_level = np.zeros(np.asarray(z).size)
    for b, (m, bf) in enumerate(zip(np.atleast_1d(mu), np.atleast_1d(beam))):
        cell = bf*m*np.exp(-tau_up/m)*-np.expm1(-dtau/m)
        per = np.where(thick, cell/np.where(thick, dtau, 1.0), 0.0) \
            * (F[b]*dl)[None, :]
        for sp, (c, sg) in cols_sig.items():
            e = per*sg[None, :]*c[:, None]
            absorbed[sp] += float(e.sum())
            by_level += e.sum(axis=1)
    return absorbed, np.cumsum(by_level[::-1])[::-1], tau_up


def survey_mixing_ratio(sp, x, nz, atol=0.0):
    """The mixing ratio of a surveyed species as a float array on the nz
    levels; refuses one of another shape, with a non-finite value, or with
    a value below -atol (a NaN or negative array is not a zero column).
    `atol`: the chemistry solver's absolute tolerance in mixing ratio
    (Photochem pc.var.atol, default 1e-23): a steady solution may carry
    values down to -atol, zero within that tolerance; they are set to zero
    and counted (returned second)."""
    try:
        a = np.asarray(x, dtype=float)
    except (TypeError, ValueError):
        sch.refuse('absorber survey: %s has a non-numeric mixing ratio' % sp)
    if a.shape != (nz,):
        sch.refuse('absorber survey: %s has a mixing ratio of shape %s, not'
                   ' (%d,)' % (sp, a.shape, nz))
    if not np.all(np.isfinite(a)):
        sch.refuse('absorber survey: %s has a non-finite mixing ratio' % sp)
    if not (atol >= 0.0 and np.isfinite(atol)):
        sch.refuse('absorber survey: invalid solver tolerance %r' % atol)
    if np.any(a < -atol):
        sch.refuse('absorber survey: %s has a negative mixing ratio %.3e'
                   ' (below the solver tolerance -%.1e)'
                   % (sp, float(a.min()), atol))
    neg = int(np.sum(a < 0.0))
    return np.maximum(a, 0.0), neg


def survey_species(sol, counts, particles, nz, data_dir=None, atol=0.0,
                   negatives=None):
    """(mixes, tables) of the survey from the Photochem solution `sol`:
    every gas species (in `counts`, not a particle) with a valid mixing
    ratio on the nz levels (survey_mixing_ratio with the solver tolerance
    `atol`; checked before anything is skipped) and a nonzero column; its
    table where it has one.  `negatives` (a dict) receives the number of
    levels set from [-atol, 0) to zero, by species."""
    tables, mixes = {}, {}
    for sp in counts:
        if sp in particles or sp not in sol:
            continue
        x, neg = survey_mixing_ratio(sp, sol[sp], nz, atol)
        if neg and negatives is not None:
            negatives[sp] = neg
        if not np.any(x > 0.0):
            continue                      # a valid zero column
        mixes[sp] = x
        tab = channel_cross_sections(sp, data_dir)
        if tab is not None:
            tables[sp] = tab
    return mixes, tables


def sum_rule_absorption_bound(col, n_e, gap, F_nu, tau_up, mu, beam):
    """Upper bound [erg cm^-2 s^-1] on the energy a species absorbs on the
    intervals `gap` (block above): col [cm^-2] its cell columns, n_e its
    electron count, F_nu [B, nl] the face energy flux per unit frequency
    (the largest within each interval), tau_up [nz, nl] the known optical
    depth above each cell (normal to the face)."""
    if not np.any(gap):
        return 0.0
    out = 0.0
    for b, (m, bf) in enumerate(zip(np.atleast_1d(mu), np.atleast_1d(beam))):
        reach = F_nu[b][None, gap]*np.exp(-np.minimum(tau_up[:, gap]/m,
                                                         700.0))
        out += bf*float(np.sum(col*reach.max(axis=1)))
    return out*n_e*PI_E2_OVER_MC


def absorbed_energy_by_species(z, n_tot, mixes, tables, formulas, wl, F, mu,
                               beam, edge, included, grid_species=None):
    """{species: dict(share (known part plus the sum-rule bound),
    known_share, bound_share, column above the level where 1 - 1/e of the
    energy is absorbed [cm^-2], bounded (lo, hi) nm of the uncovered
    intervals or None, has_table, included)} for every species of `mixes`
    (block above).  `tables` {species: table} for those that have one,
    `formulas` {species: {element: count}}, `included` the deposition
    absorbers; `grid_species` the species whose thresholds split the
    intervals (default every species of `mixes`)."""
    z = np.asarray(z, dtype=float)
    n_tot = np.asarray(n_tot, dtype=float)
    if z.ndim != 1 or z.size < 2 or not np.all(np.isfinite(z)) or \
            np.any(np.diff(z) <= 0.0):
        sch.refuse('absorber survey: the levels are not finite and ascending')
    if n_tot.shape != z.shape or not np.all(np.isfinite(n_tot)) or \
            np.any(n_tot < 0.0):
        sch.refuse('absorber survey: the densities are not finite,'
                   ' non-negative and on the levels')
    for sp, x in mixes.items():
        survey_mixing_ratio(sp, x, z.size)        # zero tolerance here
    Fa = np.asarray(F, dtype=float)
    if not np.all(np.isfinite(Fa)) or np.any(Fa < 0.0):
        sch.refuse('absorber survey: a negative or non-finite flux')
    w = np.gradient(z)
    wl = np.asarray(wl, dtype=float)
    edges = sample_cells(wl)
    resp = wl < WIND_FACE_TAU_LAMBDA_MAX_NM
    hold_max = float(np.max(np.diff(edges)[resp]))
    for sp in mixes:
        f = formulas.get(sp)
        if not f or any(a not in ATOMIC_ELECTRONS for a in f):
            sch.refuse('the surveyed species %s has no composition of H, He,'
                       ' C, N, O atoms: no electron count for its bound' % sp)
        if sp in included and sp not in tables:
            sch.refuse('the deposition absorber %s has no table' % sp)
    grid = list(mixes) if grid_species is None else list(grid_species)
    par, lo, hi = subinterval_cells(wl, edge,
                                    deposition_thresholds(grid, formulas))
    lam = 0.5*(lo + hi)
    dl = np.clip(np.minimum(hi, edge) - lo, 0.0, None)
    F = np.atleast_2d(np.asarray(F, dtype=float))[:, resp][:, par]
    # energy flux per unit frequency, the largest within each interval
    # (flat in wavelength: F_nu = F_lambda lambda^2/c, largest at hi)
    F_nu = F*1.0e7*(hi*1.0e-7)**2/C_CM_S
    sig, gap = {}, {}
    for sp in mixes:
        if sp in tables:
            ch = absorber_channels(
                sp, tables[sp], lam, lo, hi, edge, hold_max=hold_max,
                atoms=formulas[sp],
                missing='refuse' if sp in included else 'mark')
            sig[sp] = ch['absorption']
            gap[sp] = ch['missing'] & (dl > 0.0)
        else:
            sig[sp] = np.zeros_like(lam)
            gap[sp] = dl > 0.0
    cols_sig = {sp: (np.asarray(mixes[sp], dtype=float)*n_tot*w, sig[sp])
                for sp in sig}
    absorbed, cum, tau_up = absorption_on_intervals(z, n_tot, cols_sig, lam,
                                                    dl, F, mu, beam)
    total = sum(absorbed.values())
    # With no incident photons anywhere in the deposition band, every
    # species absorbs exactly zero, including in gaps in its opacity data.
    # A positive incident flux with no known absorption still has no
    # denominator for the excluded-species bound and must refuse.
    dark = not np.any(F[:, dl > 0.0])
    if not (np.isfinite(total) and (total > 0.0 or (dark and total == 0.0))):
        sch.refuse('the absorber survey absorbs no finite positive energy'
                   ' (%r)' % total)
    j1 = int(np.argmin(np.abs(cum - (1.0 - np.exp(-1.0))*total)))
    out = {}
    for sp in sig:
        n_e = sum(ATOMIC_ELECTRONS[a]*k for a, k in formulas[sp].items())
        g = gap[sp]
        bound = sum_rule_absorption_bound(cols_sig[sp][0], n_e, g, F_nu,
                                          tau_up, mu, beam)
        if not (np.isfinite(bound) and bound >= 0.0):
            sch.refuse('%s: no finite sum-rule bound' % sp)
        out[sp] = dict(known_share=0.0 if dark else absorbed[sp]/total,
                       bound_share=0.0 if dark else bound/total,
                       share=0.0 if dark else (absorbed[sp] + bound)/total,
                       column=0.0 if dark else float(np.sum(cols_sig[sp][0][j1:])),
                       bounded=((float(lo[g].min()), float(hi[g].max()))
                                if np.any(g) else None),
                       has_table=sp in tables, included=sp in included)
    return out


def excluded_absorber_share(survey):
    """The summed share of the surveyed species outside the deposition
    absorbers (an upper bound where sigma_ub was used); refuses invalid
    survey entries (a share not finite or negative, an inclusion flag not a
    bool) and a sum above ABSORBER_SHARE_LIMIT (or not finite)."""
    for sp, v in survey.items():
        sh = v.get('share')
        if not isinstance(v.get('included'), (bool, np.bool_)):
            sch.refuse('absorber survey: %s has no boolean inclusion flag'
                       % sp)
        # a real number only: no bool, no string (numeric or not), no None
        ok = (isinstance(sh, (int, float, np.integer, np.floating))
              and not isinstance(sh, (bool, np.bool_))
              and np.isfinite(sh) and sh >= 0.0)
        if not ok:
            sch.refuse('absorber survey: %s has an invalid share %r' % (sp, sh))
    excluded = float(sum(float(v['share']) for v in survey.values()
                         if not v['included']))
    if not excluded <= ABSORBER_SHARE_LIMIT:
        top = sorted((sp for sp, v in survey.items() if not v['included']),
                     key=lambda sp: -survey[sp]['share'])[:8]
        sch.refuse('the species outside the deposition absorbers take %.3e'
                   ' of the absorbed X-ray/EUV energy together (limit %.0e);'
                   ' largest: %s' % (excluded, ABSORBER_SHARE_LIMIT, ', '.join(
                       '%s %.3e' % (sp, survey[sp]['share']) for sp in top)))
    return excluded


def column_response_record(r_cl, r_pc):
    """The arrays of wind_face_response.npz (wind_face_response.py) from the
    deposition records of the climate beams (r_cl: the deposited-heat row)
    and of Photochem's beams (r_pc: the photon-number rows), with the check
    that the weights applied to the consumed flux reproduce the column's own
    deposited heat and channel photon rates (refused above 1e-10)."""
    a, b = r_cl['response'], r_pc['response']
    if a['wl'].shape != b['wl'].shape or np.any(a['wl'] != b['wl']):
        sch.refuse('the two beam sets of the response have different'
                   ' samples')
    Bc, Bp, L = a['mu'].size, b['mu'].size, a['wl'].size
    names = list(wfr.REQUIRED_RESPONSE_NAMES[1:])
    missing = [nm for nm in names if nm not in b['photon']]
    if missing:
        sch.refuse('the consumed column gives no response in the required'
                   ' channel(s) %s (absorber absent from the mechanism or'
                   ' zero cross section below 120.1 nm): the closure\'s'
                   ' radiation residual needs every row of'
                   ' REQUIRED_RESPONSE_NAMES' % ', '.join(missing))
    extra = sorted(set(b['photon']) - set(names))
    if extra:
        sch.refuse('response rows outside REQUIRED_RESPONSE_NAMES: %s'
                   % ', '.join(extra))
    W = np.zeros((1 + len(names), Bc + Bp, L))
    W[0, :Bc] = a['heat']
    for k, nm in enumerate(names):
        W[1 + k, Bc:] = b['photon'][nm]
    F = np.concatenate([a['energy_flux'], b['energy_flux']], axis=0)
    own = np.array([r_cl['heat']] + [r_pc['top_rates'][nm]
                                     for nm in names])
    got = wfr.response_values(W, F)
    rel = np.abs(got - own)/np.where(own != 0.0, np.abs(own), 1.0)
    if not np.all(rel <= 1.0e-10):
        sch.refuse('the response weights do not reproduce the column\'s own'
                   ' values (largest relative difference %.3e)'
                   % float(np.max(rel)))
    units = (['erg cm^-2 s^-1: direct heat deposited in the column below'
              ' the climate model\'s first edge (row x flux: weights in nm)']
             + ['s^-1: rate coefficient of this channel at the column top'
                ' (the matching face) below 120.1 nm (weights in cm^2'
                ' erg^-1 nm)'] * len(names))
    rec = dict(wavelength_nm=a['wl'],
               beam_mu=np.concatenate([a['mu'], b['mu']]),
               beam_weights=np.concatenate([a['beam'], b['beam']]),
               beam_model=np.array(['climate']*Bc + ['photochem']*Bp),
               consumed_energy_flux=F,
               response_names=np.array(wfr.REQUIRED_RESPONSE_NAMES),
               response_units=np.array(units),
               response_weights=W, response_consumed_value=own,
               required_channels=np.array(wfr.REQUIRED_RESPONSE_NAMES))
    return rec, dict(rows=W.shape[0], beams=Bc + Bp, samples=L,
                     max_rel=float(np.max(rel)))


def xray_heating_of_column(pc, args):
    """The transmitted X-ray/EUV heating as a `chemical_heating` of
    conducted_heat_column_balance (per node, in the units of A w D: shell
    area times column mass times the heating per unit mass), and its record
    (ledger, channel photon rates, the response record's arrays in
    FACE_RADIATION['response']); (None, record) when no radiative column is active. A
    face-free conducted column uses the original unattenuated spectrum."""
    rec = dict(heat=0.0, absorbed=0.0, incident=0.0, applied=False)
    if not FACE_RADIATION or FACE_RADIATION.get('climate') is None:
        return None, rec
    geo = FACE_RADIATION['geometry']
    # the photochemical grid only, the levels pc.var.z describes
    sol = pc.return_atmosphere(include_deep_atmosphere=False)
    counts = species_element_counts(pc)
    p_dyn = np.asarray(pc.wrk.pressure_hydro, dtype=float)
    z = np.asarray(pc.var.z, dtype=float)
    n_tot = np.asarray(pc.wrk.density, dtype=float)
    mix = {sp: np.asarray(sol[sp], dtype=float) for sp in XRAY_COLUMN_ABSORBERS
           if sp in sol and sp in counts}
    top = {sp: float(v[-1]) for sp, v in mix.items()}
    T_top = float(np.asarray(sol['temperature'], dtype=float)[-1])
    wl, F0, face = FACE_RADIATION['wl'], FACE_RADIATION['F0'], \
        FACE_RADIATION['face']
    edge = FACE_RADIATION['climate'].get('shortwave_first_edge_nm')
    if edge is None:
        sch.refuse('the climate solution does not state its first'
                   ' wavelength edge; the deposition cannot be partitioned'
                   ' against it')
    E_max = HC_EV_NM/wl.min() + 1.0
    # This direct-deposition diagnostic also supplies the response heat row.
    # Recompute its electron heat share from the current column, including
    # temperature-only changes; it is not the native ion-driver/D2 heat.
    eta = photoelectron_heat_share(top.get('He', 0.0), top.get('H2', 0.0),
                                   top.get('H', 0.0), T_top, E_max)
    # each beam crosses the wind at its own slant (continuum and H2 lines,
    # the one definition of wind_face_response.py); the climate model's
    # beams carry the deposition, Photochem's the photolysis and
    # photoionization rows of the response
    F_cl = (wfr.transmitted_energy_flux(face, wl, F0, geo['climate_mu']) if face is not None
            else np.broadcast_to(F0, (len(geo['climate_mu']), len(wl))))
    q_abs, q_heat, r = xray_deposit_in_column(
        z, n_tot, mix, wl, F_cl, geo['climate_mu'], geo['climate_beam'], eta,
        data_dir=args.data_dir, deposit_edge_nm=edge,
        spectral_events=getattr(args, "capture_native_events", False))
    # the absorber survey (block above column_response_record)
    nparticles = int(pc.dat.np)
    particles = set(list(pc.dat.species_names)[:nparticles])
    negatives = {}
    mixes, tables = survey_species(sol, counts, particles, z.size,
                                   args.data_dir, float(pc.var.atol),
                                   negatives)
    r['absorber_survey_negatives'] = (float(pc.var.atol), negatives)
    inc = set(XRAY_COLUMN_ABSORBERS)
    survey_args = (z, n_tot, mixes, tables, counts, wl, F_cl,
                   geo['climate_mu'], geo['climate_beam'], edge, inc)
    survey = absorbed_energy_by_species(*survey_args)
    r['absorber_survey'] = survey
    # the survey's agreement with the deposition, decomposed: the deposition
    # absorbers alone on the deposition's intervals (identity), on the
    # survey's intervals (quadrature), and with every species (competition)
    dep_share = {sp: (r['by_absorber'][sp]/r['absorbed'] if r['absorbed'] else 0.0)
                 for sp in r['by_absorber'] if sp in mixes}
    only = {sp: mixes[sp] for sp in dep_share}
    only_tab = {sp: tables[sp] for sp in dep_share}
    same = absorbed_energy_by_species(
        z, n_tot, only, only_tab, counts, wl, F_cl, geo['climate_mu'],
        geo['climate_beam'], edge, inc, grid_species=list(dep_share))
    quad = absorbed_energy_by_species(
        z, n_tot, only, only_tab, counts, wl, F_cl, geo['climate_mu'],
        geo['climate_beam'], edge, inc, grid_species=list(mixes))

    def max_rel(a, b):
        return max(abs(a[sp]['share']/b[sp] - 1.0) if b[sp] > 0.0 else 0.0
                   for sp in b)
    r['absorber_survey_decomposition'] = dict(
        identity=max_rel(same, dep_share),
        quadrature=max((abs(quad[sp]['share']/same[sp]['share'] - 1.0)
                        for sp in same if same[sp]['share'] > 0.0), default=0.0),
        competition=max((abs(survey[sp]['share']/quad[sp]['share'] - 1.0)
                         for sp in quad if quad[sp]['share'] > 0.0), default=0.0),
        competition_He=survey['He']['share']/quad['He']['share'] - 1.0
        if 'He' in quad and quad['He']['share'] > 0.0 else 0.0)
    print('  absorber survey against the deposition: same intervals %.3e,'
          ' survey intervals (quadrature) %.3e, with every species'
          ' (competition) %.3e (He %.3e)'
          % tuple(r['absorber_survey_decomposition'][k] for k in (
              'identity', 'quadrature', 'competition', 'competition_He')),
          flush=True)
    try:
        r['absorber_survey_excluded_share'] = excluded_absorber_share(survey)
    except SystemExit:
        for sp, v in sorted(survey.items(), key=lambda kv: -kv[1]['share']):
            print('  absorber survey %-8s share %.4E (known %.4E, sum-rule'
                  ' bound %.4E)%s%s' % (
                sp, v['share'], v['known_share'], v['bound_share'],
                '' if v['included'] else ' excluded',
                '' if v['bounded'] is None else ' bounded %.2f-%.2f nm'
                % v['bounded']), flush=True)
        raise
    if face is not None:
        F_pc = wfr.transmitted_energy_flux(face, wl, F0, geo['photochem_mu'])
        _, _, r_pc = xray_deposit_in_column(
            z, n_tot, mix, wl, F_pc, geo['photochem_mu'], geo['photochem_beam'],
            eta, data_dir=args.data_dir, deposit_edge_nm=edge)
        response, check = column_response_record(r, r_pc)
        FACE_RADIATION['response'] = response
        r['response_check'] = check
        r['photon_rates_photochem_beams'] = r_pc['photon_rates_response']
        r['top_rates_photochem_beams'] = r_pc['top_rates']
    del r['response']
    rho = n_tot*np.asarray(pc.wrk.mubar, dtype=float)*sch.MAMU
    per_mass = q_heat/rho
    lnp_asc = np.log(p_dyn)[::-1]
    pm_asc = per_mass[::-1]
    cum = np.cumsum((q_heat*np.gradient(z))[::-1])
    p_half = float(np.interp(0.5*cum[-1], cum, p_dyn[::-1]))/sch.BAR if cum[-1] else 0.0
    r.update(applied=True, p_half_heat_bar=p_half,
             eta_1keV=float(eta(1000.0)), T_e=T_top,
             x_e=XRAY_COLUMN_ELECTRON_FRACTION, p_bar=p_dyn/sch.BAR, z=z,
             q_abs=q_abs)

    def heating(d):
        # the shape: the heating per unit mass of the chemistry levels on
        # the balance's nodes; the amount: the deposited direct heat per
        # unit face area, exactly (the interpolation onto the nodes alone
        # changes the column total, MEASURED +1.7 per cent on the He/H 1000
        # replay), as the recombination heat above is placed
        h = np.interp(np.log(d['p_bar']*sch.BAR), lnp_asc, pm_asc,
                      left=0.0, right=pm_asc[-1])
        H = d['geom'].area*d['geom'].w*h
        H[0] = 0.0
        if r['heat'] == 0.0:
            return np.zeros_like(H)
        tot = np.sum(H)
        if not tot > 0.0:
            sch.refuse('the column energy balance has no node where the'
                       ' transmitted X-ray/EUV heat is deposited')
        r['heat_interpolated_over_deposited'] = float(
            tot/d['geom'].area[-1]/r['heat'])
        return H*d['geom'].area[-1]*r['heat']/tot
    return heating, r


def mechanism_files(args, wdir):
    """(mechanism, thermo, data_dir) for the requested network."""
    if args.mechanism is not None:
        return args.mechanism, (args.thermo or args.mechanism), args.data_dir
    from photochem.utils import zahnle_rx_and_thermo_files
    atoms = [a.strip() for a in args.atoms.split(',') if a.strip()]
    tag = 'zahnle_' + ''.join(atoms)
    rx = os.path.join(wdir, tag + '_rxns.yaml')
    th = os.path.join(wdir, tag + '_thermo.yaml')
    if not os.path.exists(rx):
        zahnle_rx_and_thermo_files(atoms_names=atoms, rxns_filename=rx,
                                   thermo_filename=th,
                                   remove_reaction_particles=True)
    return rx, th, args.data_dir


def model_top_radius(pc):
    """Radius [cm] of the face the upper boundary condition acts on.

    Photochem's own altitude grid states it: `var.top_atmos` is the top of
    the model domain measured from `dat.planet_radius`, i.e. the upper face
    of the topmost cell, which is exactly the surface the flux crosses.  It
    is used rather than the profile's hydrostatic `r` column because the
    boundary condition is applied on photochem's grid, and the two
    integrations need not agree to the last digit.
    """
    return float(pc.dat.planet_radius + pc.var.top_atmos)


def hydrogen_carrier_split(pc, counts):
    """Fraction of the hydrogen nuclei at the model top carried by atomic H.

    The elemental hydrogen flux has to be imposed on carriers, and at the
    top of a cool H2 atmosphere essentially all of it is H2.  The fraction
    is MEASURED here rather than assumed, so that a column whose top has
    dissociated splits the flux instead of putting it all on H2.
    """
    names = list(pc.dat.species_names)[:int(pc.dat.nq)]
    top = np.asarray(pc.wrk.usol, dtype=float)[:, -1]
    nuc_H = nuc_tot = 0.0
    for j, sp in enumerate(names):
        k = counts.get(sp, {}).get('H', 0)
        if k <= 0:
            continue
        nuc_tot += k*top[j]
        if sp == 'H':
            nuc_H += k*top[j]
    if nuc_tot <= 0.0:
        sch.refuse('the model top carries no hydrogen nuclei: an elemental '
                   'hydrogen flux cannot be imposed on it')
    return nuc_H/nuc_tot


# Atomic-H share of the hydrogen nuclei at the model top below which the
# whole elemental hydrogen flux is imposed on H2 (the dominant-carrier
# approximation), and the largest difference allowed between the share the
# boundary condition carries and the share of the converged top: either way
# at most 1% of the hydrogen flux leaves on the wrong carrier.
CARRIER_SHARE_TOL = 0.01
# Re-impositions of the measured split allowed before the adapter refuses.
CARRIER_ROUNDS = 8
# The most recent imposition (set by impose_elemental_escape_flux): the
# carrier decision ('split', 'H_atomic_share_used'), the stated mass fluxes
# and atomic share it was made with ('phi_H_gs', 'phi_He_gs', 'phi_H2_gs',
# 'f_atomic'), and 'r_top', the radius at imposition or the radius at which
# verify_coupled_escape_flux last verified the placed BCs (None for a closed top).
LAST_IMPOSITION = {}
# The atomic share a carrier round imposes (key 'H'): the share of the
# CONVERGED top.  None measures it on the composition the imposition sees;
# a re-solve on a new temperature first re-initializes the composition from
# the climate grid, whose top no longer carries the converged share.
CARRIER_SHARE_STATED = {'H': None}


def impose_elemental_escape_flux(pc, counts, phi_H_gs, phi_He_gs,
                                 phi_H2_gs=None, atomic_share=None):
    """Impose the elemental escape fluxes as a flux upper boundary condition.

    Phi_El [g/s, outward positive] is the mass of El nuclei leaving the top
    of the lower-atmosphere column per unit time.  It becomes a nuclei flux
    density at the model top,

        phi_El = Phi_El / m_El / (4 pi r_top^2)   [nuclei/cm^2/s],

    and is then imposed on the carriers of those nuclei.

    SIGN, determined from photochem's own right-hand side rather than
    guessed (`src/evoatmosphere/photochem_evoatmosphere_rhs.f90`, the upper
    boundary block): with `FluxBC` the top cell gets
    `rhs -= var%upper_flux/dz`, so a POSITIVE flux is a loss from the model
    top.  Outward positive is therefore photochem's convention as well, and
    no sign is flipped here.  `gas_fluxes()` returns the top flux with the
    same sign: in steady state its `top_fluxes` equals `upper_flux` for a
    species held at `FluxBC`.

    HYDROGEN CARRIERS STATED BY THE WIND.  With phi_H2_gs [g/s of the
    hydrogen nuclei H2 carries, outward positive] the H2 flux through the
    top face is phi_H2/(2 m_H)/(4 pi r_top^2) molecules and atomic H carries
    the rest of the elemental flux, (phi_H - phi_H2)/m_H/(4 pi r_top^2),
    which is negative (an inflow of atoms) where the wind's eddies mix the
    atomic hydrogen it makes aloft down through the matching surface.  These
    are the wind's own face fluxes (EXHALE_resolved.out
    base_face_H2_flux_cgs and the elemental flux), so the two models
    exchange the species fluxes of H and H2 and not only their sum.

    HYDROGEN CARRIER WITHOUT THE WIND'S SPLIT.  Without phi_H2_gs (no wind
    solution states one yet) the whole elemental hydrogen flux is put on
    H2, at half the nuclei flux because H2 carries two nuclei.  This is the
    dominant-carrier approximation, and it is applied only when the measured
    atomic-H share of the hydrogen nuclei at the model top is below 1%; the
    share is printed with the imposition.  Above 1% the flux is split
    between H and H2 in proportion to the nuclei each carries there, so the
    approximation never silently covers a dissociated top.  The share is
    that of the composition the imposition sees (the initial one on the
    first solve) unless a carrier round states it (CARRIER_SHARE_STATED);
    main() compares the share the boundary condition carries with that of
    the converged top and, where they differ by more than
    CARRIER_SHARE_TOL, re-imposes the measured split and re-solves.

    A zero elemental rate without a stated carrier split leaves its existing
    upper BCs in place. The unforced template starts closed. A stated H2 rate
    sets both H and H2 explicitly, including signed counterflow at zero net
    hydrogen loss.

    THE AREA IS THAT OF THE TOP FACE AS IT STANDS NOW.  The stated fluxes
    are mass loss rates [g/s] through the face, and the flux densities are
    those rates over 4 pi r_top^2 of the current grid.  Any later change of
    the grid moves r_top. In steady_state_with_top_face_at_match the
    condition is re-imposed at the new radius. Thermal placements rescale
    the flux densities by the ratio of face areas in _moving_grid.py.
    Before publication verify_coupled_escape_flux measures the BCs on the
    actual final grid and records its radius. `atomic_share` preserves the
    measured H/H2 split when the grid is updated.
    """
    r_top = model_top_radius(pc)
    area = 4.0*np.pi*r_top*r_top
    imposed = {}
    if phi_H2_gs is not None:
        phi_H = phi_H_gs/(sch.ATOMIC_WEIGHT['H']*sch.MAMU)/area
        phi_nuc_H2 = phi_H2_gs/(sch.ATOMIC_WEIGHT['H']*sch.MAMU)/area
        pc.set_upper_bc('H2', bc_type='flux', flux=phi_nuc_H2/2.0)
        pc.set_upper_bc('H', bc_type='flux', flux=phi_H - phi_nuc_H2)
        imposed['H'] = phi_H
        imposed['H2_molecules'] = phi_nuc_H2/2.0
        imposed['H_atoms'] = phi_H - phi_nuc_H2
        LAST_IMPOSITION['split'] = 'wind'
        print('  imposed elemental H escape: %.6e g/s -> %.6e nuclei/cm^2/s '
              'at r_top = %.6e cm, split as the wind states it: H2 %.6e '
              'molecules/cm^2/s, atomic H %.6e atoms/cm^2/s'
              % (phi_H_gs, phi_H, r_top, phi_nuc_H2/2.0,
                 phi_H - phi_nuc_H2))
    elif phi_H_gs != 0.0:
        LAST_IMPOSITION['split'] = 'column'
        phi_H = phi_H_gs/(sch.ATOMIC_WEIGHT['H']*sch.MAMU)/area
        if atomic_share is not None:
            f_atomic = atomic_share
        elif CARRIER_SHARE_STATED.get('H') is None:
            f_atomic = hydrogen_carrier_split(pc, counts)
        else:
            f_atomic = CARRIER_SHARE_STATED['H']
        LAST_IMPOSITION['f_atomic'] = f_atomic
        if f_atomic > CARRIER_SHARE_TOL:
            pc.set_upper_bc('H', bc_type='flux', flux=phi_H*f_atomic)
            pc.set_upper_bc('H2', bc_type='flux',
                            flux=phi_H*(1.0 - f_atomic)/2.0)
            how = ('split H/H2 by the measured nuclei share, atomic %.4f'
                   % f_atomic)
        else:
            # A preceding carrier round may have imposed a nonzero atomic flux.
            pc.set_upper_bc('H', bc_type='flux', flux=0.0)
            pc.set_upper_bc('H2', bc_type='flux', flux=phi_H/2.0)
            how = ('all on H2 (dominant carrier; atomic H carries %.3e of '
                   'the hydrogen nuclei at the top)' % f_atomic)
        imposed['H'] = phi_H
        imposed['H_atomic_share'] = f_atomic
        # The atomic share the boundary condition actually carries (0 on the
        # dominant-carrier branch); main() compares it with the converged top.
        LAST_IMPOSITION['H_atomic_share_used'] = (
            f_atomic if f_atomic > CARRIER_SHARE_TOL else 0.0)
        print('  imposed elemental H escape: %.6e g/s -> %.6e nuclei/cm^2/s '
              'at r_top = %.6e cm, %s' % (phi_H_gs, phi_H, r_top, how))
    if phi_He_gs != 0.0:
        phi_He = phi_He_gs/(sch.ATOMIC_WEIGHT['He']*sch.MAMU)/area
        pc.set_upper_bc('He', bc_type='flux', flux=phi_He)
        imposed['He'] = phi_He
        print('  imposed elemental He escape: %.6e g/s -> %.6e nuclei/cm^2/s'
              % (phi_He_gs, phi_He))
    LAST_IMPOSITION.update(phi_H_gs=phi_H_gs, phi_He_gs=phi_He_gs,
                           phi_H2_gs=phi_H2_gs,
                           r_top=(r_top if imposed else None))
    if phi_H2_gs is not None or phi_H_gs == 0.0:
        LAST_IMPOSITION['f_atomic'] = None
    return imposed, r_top


def impose_escape_flux_at_current_top(pc, counts):
    """Re-impose the escape fluxes of the most recent imposition with the
    top-face radius of the current grid, the same stated mass fluxes and the
    same hydrogen split (impose_elemental_escape_flux)."""
    return impose_elemental_escape_flux(
        pc, counts, LAST_IMPOSITION['phi_H_gs'], LAST_IMPOSITION['phi_He_gs'],
        LAST_IMPOSITION['phi_H2_gs'],
        atomic_share=LAST_IMPOSITION.get('f_atomic'))


def require_flux_imposed_at_final_top(imposed, r_top):
    """Refuse unless the escape flux was last imposed at the final top-face
    radius r_top [cm].

    The imposed numbers are flux densities: the stated mass fluxes over
    4 pi r^2 of the face they were imposed at.  The accepted state carries
    the stated mass fluxes only if that face is the final one, which
    steady_state_with_top_face_at_match guarantees for every state it
    accepts; this checks it on the state that is written.  No condition was
    imposed when `imposed` is empty, and nothing is checked then."""
    if not imposed:
        return
    r_bc = LAST_IMPOSITION.get('r_top')
    if r_bc != r_top:
        sch.refuse('the escape flux was last imposed at a top-face radius of'
                   ' %r cm, but the final top face stands at %r cm, so the'
                   ' state does not carry the stated mass fluxes'
                   % (r_bc, r_top))


def verify_coupled_escape_flux(pc, counts, imposed, requested, measured):
    """Check signed carrier and elemental rates at the actual final radius.

    BC readbacks use 1e-12 relative precision plus rounding for H cancellation.
    For an open element gas_fluxes must agree to 1e-8 times max(1 g/s, gross).
    For a closed element its finite diagnostic measures the top-cell residual.
    Each H/He carrier without an imposed flux must retain a closed BC. Update
    the radius only after all checks pass.
    """
    from lower_column.atmospheric_boundaries import imposed_boundaries
    from lower_column.neutral_ion_forcing import FLUX_BC, VELOCITY_BC

    r_top = model_top_radius(pc)
    if not math.isfinite(r_top) or r_top <= 0.0:
        sch.refuse('invalid radius of the final coupled escape boundary')
    phi_h, phi_he, phi_h2 = requested
    expected = {}
    if phi_h2 is not None:
        expected.update(H=phi_h-phi_h2, H2=phi_h2)
    elif phi_h != 0.0:
        share = LAST_IMPOSITION.get('H_atomic_share_used', math.nan)
        if not math.isfinite(share) or not 0.0 <= share <= 1.0:
            sch.refuse('invalid atomic-hydrogen share of the coupled escape boundary')
        expected['H2'] = phi_h*(1.0-share)
        if share != 0.0:
            expected['H'] = phi_h*share
    if phi_he != 0.0:
        expected['He'] = phi_he

    area = 4.0*math.pi*r_top*r_top
    mh = sch.ATOMIC_WEIGHT['H']*sch.MAMU
    mass = {'H': mh, 'H2': 2.0*mh, 'He': sch.ATOMIC_WEIGHT['He']*sch.MAMU}
    try:
        bc = imposed_boundaries(pc)
    except ValueError as exc:
        sch.refuse('invalid coupled upper boundary readback: '+str(exc))
    names = list(pc.dat.species_names[:pc.dat.nq])
    if set(expected).difference(names):
        sch.refuse('the final coupled escape boundary lacks an imposed carrier')
    realized = {'H': 0.0, 'H2': 0.0, 'He': 0.0}
    hydrogen_gross = abs(expected.get('H', 0.0)) + abs(expected.get('H2', 0.0))
    h_roundoff = 64.0*np.finfo(float).eps*hydrogen_gross
    for i, sp in enumerate(names):
        if sp not in expected and not any(counts.get(sp, {}).get(el, 0) for el in ('H', 'He')):
            continue
        kind = bc['upper_type'][i]
        if sp not in expected:
            if not ((kind == VELOCITY_BC and bc['upper_veff'][i] == 0.0) or
                    (kind == FLUX_BC and bc['upper_flux'][i] == 0.0)):
                sch.refuse('unexpected escape carrier at the final coupled boundary: '+sp)
            continue
        if kind != FLUX_BC:
            sch.refuse('the final coupled escape boundary requires FluxBC for '+sp)
        value = bc['upper_flux'][i]*area*mass[sp]
        if not math.isclose(value, expected[sp], rel_tol=1.e-12,
                            abs_tol=h_roundoff if sp == 'H' else 0.0):
            sch.refuse('signed integrated escape differs at the final coupled boundary for '+sp)
        realized[sp] = value

    for el, stated, actual, gross in (
            ('H', phi_h, math.fsum((realized['H'], realized['H2'])), hydrogen_gross),
            ('He', phi_he, realized['He'], abs(phi_he))):
        if not math.isclose(actual, stated, rel_tol=1.e-12,
                            abs_tol=64.0*np.finfo(float).eps*gross):
            sch.refuse('integrated elemental escape differs at the final coupled boundary for '+el)
        # gas_fluxes reconstructs escape by subtracting native top-cell
        # transport terms. Use the gross scale when the signed carriers cancel.
        # With no imposed carrier flux, gas_fluxes returns the finite-volume
        # steady-state residual times dz. The BC readbacks above establish
        # closure; a zero net H flux with opposing carriers still has gross > 0.
        if not math.isfinite(measured[el]) or (gross > 0.0 and not math.isclose(
                measured[el], stated, rel_tol=0.0, abs_tol=1.e-8*max(1.0, gross))):
            sch.refuse('measured elemental escape differs at the final coupled boundary for '+el)

    LAST_IMPOSITION['r_top'] = r_top if imposed else None


def escape_flux_state(pc, counts):
    """One log line: the top-face radius now, the radius the boundary
    condition was imposed with, and the stated and carried H, He and H2
    mass fluxes [g/s] of the current solution."""
    measured, r_now = measured_elemental_escape_flux(pc, counts)
    _, top = pc.gas_fluxes()
    h2 = (float(top.get('H2', 0.0))*2.0*4.0*np.pi*r_now*r_now
          * sch.ATOMIC_WEIGHT['H']*sch.MAMU)
    r_bc = LAST_IMPOSITION.get('r_top')
    return ('r_top %.9e cm, imposed at %s; H stated %.9e carried %.9e, He'
            ' stated %.9e carried %.9e, H2 stated %s carried %.9e g/s'
            % (r_now, 'none' if r_bc is None else '%.9e cm' % r_bc,
               LAST_IMPOSITION.get('phi_H_gs', 0.0), measured['H'],
               LAST_IMPOSITION.get('phi_He_gs', 0.0), measured['He'],
               'none' if LAST_IMPOSITION.get('phi_H2_gs') is None
               else '%.9e' % LAST_IMPOSITION['phi_H2_gs'], h2))


def measured_elemental_escape_flux(pc, counts, elements=('H', 'He')):
    """The elemental fluxes the solution carries across its own top [g/s].

    `gas_fluxes()` gives the top-of-atmosphere flux of every long-lived
    species in molecules/cm^2/s, outward positive, as a dict keyed by
    species name; summing by nuclei count and multiplying by
    `4 pi r_top^2 m_El` turns it into the same quantity the closure iterates
    on.  This is the lower model's own statement of what it is losing, and
    it is a measurement, not the imposed number.
    """
    _, top_fluxes = pc.gas_fluxes()
    r_top = model_top_radius(pc)
    area = 4.0*np.pi*r_top*r_top
    out = {}
    for el in elements:
        s = 0.0
        for sp, phi in top_fluxes.items():
            k = counts.get(sp, {}).get(el, 0)
            if k > 0:
                s += k*float(phi)
        out[el] = s*area*sch.ATOMIC_WEIGHT[el]*sch.MAMU
    return out, r_top


def photochemical_steady_state(args, wdir, flux_file, mech, thermo,
                               data_dir, abundances, column=None):
    """Run the model to steady state, truncating the column from above only
    as far as the thermodynamic data force (section 4.2, trap 2).

    `column` is `(P [dyn/cm^2], T [K], K_zz [cm^2/s] or None)` deep to
    shallow when the caller has already solved for it (`--climate`);
    otherwise the prescribed `--tp-file` is read.
    """
    from photochem.extensions import gasgiants
    from photochem import PhotoException

    if column is None:
        P, T, Kzz_in = read_tp_file(args.tp_file, args.p_unit)
    else:
        P, T, Kzz_in = column
    Kzz_stated = sch.eddy_diffusion_coefficient(P/sch.BAR, args)
    if Kzz_stated is not None:
        # A stated eddy coefficient is the one the chemistry is solved on,
        # not only the one the file reports: K_zz sets the quench levels, so
        # a column solved on one profile and handed over with another would
        # carry a composition nobody's K_zz produced.
        Kzz_in = Kzz_stated
    elif Kzz_in is None:
        sch.refuse('the T(p) file carries no K_zz column: state '
                   '--kzz-const, or --kzz-power with --kzz-ref')

    mp = args.mp*sch.MJ
    rp = args.r_ref*sch.RJ
    truncation = ''
    # The pressure the gas-giant stepper holds its top CELL CENTRE near on
    # the first solve: the matching level.  The face is then placed at the
    # matching level by steady_state_with_top_face_at_match.
    toa = args.p_match*sch.BAR

    # The thermodynamic data cap the temperature (NH2 fails above ~1900 K on
    # some sets).  The column is TRUNCATED, never clipped: a clipped T(p) is
    # a profile nobody solved.  Each retry drops the levels above the cap and
    # lowers the model top with them.
    caps = ([args.t_max] if args.t_max
            else [None, 4000.0, 3000.0, 2500.0, 2000.0, 1800.0])
    last_error = None
    for cap in caps:
        Pc, Tc, Kc = P, T, Kzz_in
        if cap is not None:
            keep = Tc <= cap
            # keep the deep part contiguous: truncate from the top down
            if not keep[0]:
                sch.refuse('the deepest level is already above the '
                           'temperature the thermodynamic data admit')
            n = int(np.argmax(~keep)) if (~keep).any() else len(Tc)
            Pc, Tc, Kc = Pc[:n], Tc[:n], Kc[:n]
            if len(Pc) < 10:
                sch.refuse('the temperature truncation leaves fewer than ten '
                           'levels')
        # The photochemical grid must sit above the climate grid:
        # 3*target_pressure < P_climate_top (trap 1).  Set the top AND cut
        # the grid, never one alone -- the stated TOA is kept and the climate
        # column is cut back to it, which is what makes the requirement hold
        # however shallow the supplied T(p) happened to reach.
        toa_try = toa
        keep = Pc >= 3.05*toa_try
        Pc, Tc, Kc = Pc[keep], Tc[keep], Kc[keep]
        if len(Pc) < 10:
            sch.refuse('the requested model top %.3e bar is not reachable: '
                       'cutting the column at 3.05 x TOA (%.3e dyn/cm^2) '
                       'leaves %d levels, fewer than the ten a solution '
                       'needs. Ask for a deeper top, or supply a T(p) or a '
                       'climate column that reaches above it'
                       % (toa_try/sch.BAR, 3.05*toa_try, len(Pc)))
        try:
            pc = gasgiants.EvoAtmosphereGasGiant(
                mech, flux_file, mp, rp, solar_zenith_angle=args.zenith,
                thermo_file=thermo, data_dir=data_dir)
            pc.gdat.verbose = False
            # The model-top pressure the gas-giant initialization places the
            # top at and the robust stepper holds it within a factor
            # pressure_factor (3, set by EvoAtmosphereGasGiant) of.
            pc.var.toa_pressure_maintenance.target_pressure = toa_try
            # Where the photochemical model bottom sits, in units of the
            # pressure of the deepest quench level.  The gas-giant helper's
            # own 5 assumes a hot deep atmosphere in which the chemistry
            # equilibrates below the model bottom; on a cold planet no
            # quench level lies inside any column the climate model can
            # reach (the deepest level of the grid IS returned as the quench
            # level), and the factor has to be 1 or the model asks for a
            # bottom deeper than the column it was given.
            pc.gdat.BOA_pressure_factor = args.boa_pressure_factor
            atoms = list(pc.gdat.gas.atoms_names)
            missing = [a for a in atoms if a not in abundances]
            if missing:
                sch.refuse('no abundance was stated for %s, which the '
                           'mechanism carries' % ', '.join(missing))
            tot = sum(abundances[a] for a in atoms)
            # BY NAME: the atom order differs from run to run (trap 4).
            pc.gdat.gas.molfracs_atoms_sun = np.array(
                [abundances[a]/tot for a in atoms])
            pc.initialize_to_climate_equilibrium_PT(Pc, Tc, Kc, 1.0, 1.0)
            if FACE_GEOMETRY.get('photochem_diurnal_fac') is not None:
                # the face convention's diurnal factor (face_geometry)
                pc.var.diurnal_fac = FACE_GEOMETRY['photochem_diurnal_fac']
        except PhotoException as exc:
            last_error = str(exc)
            print('  photochem refused the column (%s); truncating' % exc)
            continue
        except Exception as exc:
            if ('does not extend deeply enough for the requested '
                    'photochemical lower boundary') not in str(exc):
                raise
            sch.refuse(
                'the photochemical model asks for a bottom %.1fx deeper in '
                'pressure than its deepest quench level, which is below the '
                'climate column. On an atmosphere cold enough that the '
                'chemistry never equilibrates inside the column, the '
                'deepest quench level is the column bottom itself and '
                '--boa-pressure-factor must be 1 (it is %.1f here); on a hot '
                'one, deepen --climate-p-deep instead'
                % (args.boa_pressure_factor, args.boa_pressure_factor))
        if cap is not None:
            truncation = ('T(p) truncated at %.0f K, model top %.3e dyn/cm2'
                          % (cap, Pc.min()))
        toa = toa_try
        break
    else:
        sch.refuse('photochem refused every truncation of the column; last '
                   'error: %s' % last_error)

    print('  climate grid %.3e -> %.3e dyn/cm2, %d levels, T_top = %.0f K'
          % (Pc[0], Pc[-1], len(Pc), Tc[-1]))
    print('  atoms: %s  species: %d'
          % (list(pc.gdat.gas.atoms_names), len(pc.dat.species_names)))
    sys.stdout.flush()

    # The temperature the chemistry runs on, up to its top face: the
    # reference column itself, whole (the gas-giant initialization holds T
    # constant above the climate grid it was handed, which stops at 3 x its
    # top pressure).
    set_chemistry_temperature(pc, chemistry_temperature_profile(
        args, (P, T, Kzz_in)))

    # The closure's boundary condition, imposed before the column is stepped
    # so that the steady state it reaches is the state of a losing column.
    imposed, r_top_imposed = impose_elemental_escape_flux(
        pc, species_element_counts(pc), args.trial_flux_H, args.trial_flux_He,
        args.trial_flux_H2)

    def report(n, give_up, reached):
        print('  block %d: t = %.3e s%s%s'
              % (n + 1, pc.wrk.tn, '  STEADY' if reached else '',
                 '  GAVE UP' if give_up else ''), flush=True)
    give_up, reached = steady_state_with_stall_retry(pc, args.blocks,
                                                     'the first solve', report)

    if give_up or not reached:
        sch.refuse('the chemistry did not reach steady state, nor on the '
                   'retry from the stalled state at rtol %.0e '
                   '(reached_steady_state = %s, gave_up = %s). A non-steady '
                   'solution has no elemental flux to hand over'
                   % (STALL_RETRY_RTOL, reached, give_up))

    steady_state_with_top_face_at_match(pc, args.p_match*sch.BAR,
                                        args.blocks,
                                        passes=args.top_pressure_passes,
                                        solve='the first solve')
    return pc, reached, truncation, toa, imposed, r_top_imposed


# THE STEP BUDGET.  `--blocks` B is B blocks of 100 robust steps, and that is
# the budget every steady-state pass runs under: Photochem's own cap
# `var.nsteps_before_giveup` (100000 as EvoAtmosphereGasGiant sets it) is
# set to 100 B, so
# the stepper gives up on the stated budget and not on a cap the command
# line does not show.
#
# A STALLED PASS IS RETRIED ONCE.  A pass that ends without a steady state
# (the budget spent, or Photochem's `give_up`) is integrated once more from
# the state the stalled integration holds, with the relative tolerance
# STALL_RETRY_RTOL, and is accepted only under the unchanged criteria: the
# stepper's own steady state (longdy below conv_longdy after min_step_conv
# steps, or the equilibrium time reached, with the top pressure in range),
# and after it the top-face tolerance and the measured-flux and elemental
# conservation checks that every solution passes.  A second stall refuses.
# The retry moves the integrator off a period-2 limit cycle of the BDF
# steps across the switch of the condensation term (its Jacobian is
# discontinuous at the saturation ratio RHc), which keeps longdy flat at a
# fixed step without a steady state (md/k05_chemistry_failure_20261008.md:
# on the LHS 1140 b k = 5 column the retry reached steady state in 126 steps,
# with a handed-over state equal to that of every other completed path).
STALL_RETRY_RTOL = 1.0e-4


def steady_state_retries(pc):
    """The record of the retried passes of this solution (a list of pass
    labels), kept on the Photochem object."""
    if not hasattr(pc, 'steady_state_retries'):
        pc.steady_state_retries = []
    return pc.steady_state_retries


def robust_steps_to_steady_state(pc, blocks, report=None):
    """(give_up, reached_steady_state) of at most `blocks` blocks of 100
    robust steps from the state pc holds, Photochem's step cap set to the
    same budget.  `report(n, give_up, reached)` is called after each block."""
    pc.var.nsteps_before_giveup = 100*blocks
    pc.initialize_robust_stepper(pc.wrk.usol)
    give_up = reached = False
    for n in range(blocks):
        for _ in range(100):
            give_up, reached = pc.robust_step()
            if give_up or reached:
                break
        if report is not None:
            report(n, give_up, reached)
        if give_up or reached:
            break
    return give_up, reached


def steady_state_with_stall_retry(pc, blocks, label, report=None):
    """`robust_steps_to_steady_state`, and on a stall the single retry from
    the stalled state at STALL_RETRY_RTOL (the block comment above).  A
    retry is recorded as `label` in `steady_state_retries(pc)` and logged as
    `steady_state_retry rtol=1e-4 at pass <label>`."""
    give_up, reached = robust_steps_to_steady_state(pc, blocks, report)
    if reached and not give_up:
        return give_up, reached
    print('  steady_state_retry rtol=%.0e at pass %s: the pass stalled at'
          ' t = %.3e s (reached_steady_state = %s, gave_up = %s, %d steps'
          ' against a budget of %d); integrating once more from the stalled'
          ' state' % (STALL_RETRY_RTOL, label, float(pc.wrk.tn), reached,
                      give_up, int(pc.wrk.nsteps_total), 100*blocks),
          flush=True)
    rtol_stated = pc.var.rtol
    pc.var.rtol = STALL_RETRY_RTOL
    try:
        give_up, reached = robust_steps_to_steady_state(pc, blocks, report)
    finally:
        pc.var.rtol = rtol_stated
    steady_state_retries(pc).append(label)
    print('  steady_state_retry rtol=%.0e at pass %s: %s after %d steps,'
          ' t = %.3e s' % (STALL_RETRY_RTOL, label,
                           'STEADY' if reached and not give_up
                           else 'stalled again',
                           int(pc.wrk.nsteps_total), float(pc.wrk.tn)),
          flush=True)
    return give_up, reached


# The top face of the chemistry grid sits at the matching level to this
# tolerance in ln p.  The state handed over at the match is the top face's
# (level_at_top_face), so a face 1e-3 in ln p off the match moves it by 1e-3
# of a scale height, below every gradient the closure resolves.
TOP_FACE_TOL = 1.0e-3
TOP_PRESSURE_PASSES = 8


def top_face_pressure(pc):
    """(p_face, H): the pressure at the top FACE of the chemistry grid
    [dyn/cm^2], `var.top_atmos`, continued from the two top cell centres
    with their own logarithmic slope (the grid is uniform in altitude), and
    the pressure scale height there [cm]."""
    p = np.asarray(pc.wrk.pressure_hydro, dtype=float)
    z = np.asarray(pc.var.z, dtype=float)
    slope = (np.log(p[-1]) - np.log(p[-2]))/(z[-1] - z[-2])
    p_face = float(np.exp(np.log(p[-1])
                          + slope*(float(pc.var.top_atmos) - z[-1])))
    return p_face, -1.0/slope


def steady_state_with_top_face_at_match(pc, p_face_dyn, blocks,
                                        tol=TOP_FACE_TOL,
                                        passes=TOP_PRESSURE_PASSES,
                                        solve='the first solve'):
    """Re-solve the steady state on the grid whose top FACE is the matching
    level p_face_dyn [dyn/cm^2].

    Photochem lays its levels out uniformly in ALTITUDE between a pinned
    bottom and `top_atmos` (`vertical_grid`, `photochem/src/photochem/photochem_eqns.f90`),
    so the altitude of the top face fixes the pressure of every level, and
    the converged composition moves the pressure at a fixed altitude through
    the hydrostatic integration.  The map is therefore iterated: measure the
    face pressure of the converged solution (`top_face_pressure`), move the
    face by H ln(p_face/p_match), re-converge, until the face is at the
    match to `tol` in ln p.  Where two successive moves have opposite signs
    the step is halved (the map's slope is then near -1).

    Photochem's TOA-pressure maintenance is disabled for these passes and
    its previous state restored on every exit (success, refusal or
    exception), so this iteration is the only thing that places the top:
    with `toa_pressure_maintenance.enabled` false, initialize_robust_stepper
    skips its band check and relocation
    (photochem/src/photochem/photochem_evoatmosphere_integrate.f90:1010,
    1023-1036), toa_pressure_state returns WithinTol (:1271), so neither the
    extreme nor the post-convergence resynchronization is triggered by the
    top (:1210-1235), and resync_and_restart, reached at the scheduled
    restarts, updates the grid only when maintenance is enabled
    (:1392-1404).  Inside the passes the grid therefore stays fixed between
    the moves made here; the band maintenance would otherwise relocate the
    top to its target whenever the top-centre gas pressure (`wrk.pressure`,
    not the hydrostatic pressure this iteration measures, :1273) left a
    factor `pressure_factor` about the target at a convergence check.  The
    target itself is set to the top-centre hydrostatic pressure after each
    move and kept on exit, for the solves that follow with maintenance on.

    Each re-convergence is one steady-state pass under the step budget and
    the single stall retry of `steady_state_with_stall_retry`; `solve` names
    the solve the passes follow, for the record of a retry.

    THE ESCAPE FLUX FOLLOWS THE FACE.  The flux densities of the escape
    boundary condition are the stated mass fluxes over the area of the face
    they were imposed at (impose_elemental_escape_flux).  The face moves
    here, and it can also have moved before these passes, in the solve
    that ran with the TOA-pressure maintenance on.  Every pass therefore
    compares the current top radius with the radius of the last
    imposition, re-imposes the condition at the current radius where they
    differ, and re-converges; a state is accepted only with the face at the
    match AND the condition imposed at the radius it stands at, so that the
    mass flux it carries is the stated one to the convergence of the
    chemistry.

    FAILURE IS A REFUSAL: a column whose top will not settle at the match is
    not the column the matching surface needs.
    """
    from photochem import PhotoException

    # Everything that can raise before the passes runs before the
    # maintenance is disabled, so the finally below is the one place that
    # restores it.
    counts = species_element_counts(pc)
    maintenance = pc.var.toa_pressure_maintenance
    maintenance_enabled = bool(maintenance.enabled)
    moves = []
    maintenance.enabled = False
    try:
        for attempt in range(1, passes + 1):
            p_face, H = top_face_pressure(pc)
            off = float(np.log(p_face/p_face_dyn))
            r_bc = LAST_IMPOSITION.get('r_top')
            print('  escape flux at pass %d: %s'
                  % (attempt, escape_flux_state(pc, counts)), flush=True)
            print('  top face pass %d: face %.6e dyn/cm2 (%+.3e in ln p from'
                  ' the match), top centre %.6e dyn/cm2 (gas pressure'
                  ' %.6e), TOA target %.6e dyn/cm2, maintenance off'
                  % (attempt, p_face, off, float(pc.wrk.pressure_hydro[-1]),
                     float(pc.wrk.pressure[-1]),
                     float(maintenance.target_pressure)),
                  flush=True)
            at_face = abs(off) <= tol
            if at_face and (r_bc is None or r_bc == model_top_radius(pc)):
                return p_face, attempt
            if not at_face:
                step = H*off
                if len(moves) >= 1 and moves[-1]*step < 0.0:
                    step *= 0.5
                moves.append(step)
                try:
                    pc.update_vertical_grid(
                        TOA_alt=float(pc.var.top_atmos) + step)
                except PhotoException as exc:
                    sch.refuse('the top face could not be moved to the '
                               'matching level: %s' % exc)
                maintenance.target_pressure = float(
                    pc.wrk.pressure_hydro[-1])
            if r_bc is not None and r_bc != model_top_radius(pc):
                impose_escape_flux_at_current_top(pc, counts)
            give_up, reached = steady_state_with_stall_retry(
                pc, blocks, 'top face %d after %s' % (attempt, solve))
            if give_up or not reached:
                sch.refuse('the chemistry did not re-reach steady state with '
                           'its top face moved toward the matching level, '
                           'nor on the retry from the stalled state at rtol '
                           '%.0e (pass %d of %d, reached_steady_state = %s, '
                           'gave_up = %s)'
                           % (STALL_RETRY_RTOL, attempt, passes, reached,
                              give_up))
        p_face, _ = top_face_pressure(pc)
        sch.refuse('the top face will not settle at the matching level: after'
                   ' %d passes it stands %+.3e in ln p from it, against a'
                   ' tolerance of %.1e' % (passes,
                                           np.log(p_face/p_face_dyn), tol))
    finally:
        maintenance.enabled = maintenance_enabled


def chemistry_temperature_pressures(args, column, res=None):
    """Temperature knots in bar from the stored reference and conducted-heat grids."""
    from lower_column.thermal_fixed_point import temperature_pressure_nodes
    reference = np.asarray(column[0], dtype=float) / sch.BAR
    match = args.p_match
    cutoff = np.log(match) + 1.e-9
    grids = [np.array([match]), reference[np.log(reference) > cutoff]]
    if res is not None:
        thermal = np.asarray(res['domain']['p_bar'])
        grids.append(thermal[(np.log(thermal) > cutoff) & (thermal < reference[0])])
    return temperature_pressure_nodes(*grids)[::-1]


def chemistry_temperature_profile(args, column, res=None):
    """(P [dyn/cm^2], T [K], K_zz [cm^2/s]) deep to shallow, ending at the
    matching level, for `set_chemistry_temperature`: the reference column
    (P, T, K or None) with, under a conducted flux, the rise of the column
    solution `res` (`temperature_rise_at`) and its nodes added, so that the
    warmed layer under the match is on the profile the chemistry reads."""
    P, T, K = column
    Pq = chemistry_temperature_pressures(args, column, res) * sch.BAR
    x = np.log(Pq)
    lnP = np.log(np.asarray(P, dtype=float))
    Tq = np.interp(x, lnP[::-1], np.asarray(T, dtype=float)[::-1])
    if res is not None:
        Tq = Tq + temperature_rise_at(res, Pq)
    Kq = sch.eddy_diffusion_coefficient(Pq/sch.BAR, args)
    if Kq is None:
        Kq = np.interp(x, lnP[::-1], np.asarray(K, dtype=float)[::-1])
    return Pq, Tq, np.asarray(Kq, dtype=float)*np.ones_like(Pq)


def set_chemistry_temperature(pc, profile):
    """Hand Photochem the temperature and eddy profiles it runs on as a
    persistent T(p), K_zz(p) (`set_press_temp_edd_profile`), re-mapped onto
    every grid it takes afterwards.  Above the profile's top (the matching
    level) Photochem holds the top value, but no cell centre lies there:
    the top face is the match.

    The profile is mapped continuously (mode 1: at every right-hand-side
    evaluation, so T and K_zz stay functions of pressure as the composition
    moves the hydrostatic pressure), and the robust stepper keeps its
    TOA-pressure target: the call would otherwise reset it to Photochem's
    default 0.1 dyn/cm^2."""
    P, T, K = profile
    try:
        pc.destroy_stepper()
    except Exception:
        pass
    target = float(pc.var.toa_pressure_maintenance.target_pressure)
    pc.set_press_temp_edd_profile(np.ascontiguousarray(P),
                                  np.ascontiguousarray(T),
                                  np.ascontiguousarray(K),
                                  mode=1, maintain_toa_pressure=True,
                                  target_pressure=target)


def species_element_counts(pc):
    """Element counts BY NAME from Photochem's own composition matrix.

    Never parsed from the label: `O1D` and `N2D` are excited states, not
    formulas, and a formula parser would invent nuclei for them.
    """
    atoms = list(pc.dat.atoms_names)
    names = list(pc.dat.species_names)
    comp = np.asarray(pc.dat.species_composition)        # (natoms, nsp)
    counts = {}
    for j, sp in enumerate(names):
        if j >= comp.shape[1]:
            break
        c = {atoms[i]: int(comp[i, j]) for i in range(len(atoms))
             if comp[i, j] > 0}
        if c:
            counts[sp] = c
    return counts


# --------------------------------------------------------------------------
# The heat the escape wind conducts into the column (--conducted-heat-flux)
# --------------------------------------------------------------------------
# The column's own response to that flux is solved by
# conducted_heat_column_balance.py; this part couples it to the chemistry.
#
# Levels inserted into the T(p) column handed to the chemistry, so that the
# temperature structure the response puts below the match (e-folding depth
# 0.07-0.14 pressure scale heights on LHS 1140 b) reaches the chemistry's
# own grid rather than an interpolation across the climate grid's 0.36 H.
CHEMISTRY_LEVEL_SPACING = 0.05      # in ln p
CHEMISTRY_LEVEL_DEPTH = 8.0         # scale heights below p_match
# Levels of the written profile: every node of the column solution whose
# temperature rise exceeds this, so that the bath temperature EXHALE reads
# half a cell below its base face (linear in r between levels) is the
# solved one and not an interpolation across the chemistry grid.
PROFILE_LEVEL_DT_MIN = 1.0e-3       # K
COLUMN_TEMPERATURE_TOL = 1.0        # K, default of --column-energy-tolerance


def column_with_inserted_levels(P, T, Kzz, p_match_bar):
    """(P, T, Kzz) deep to shallow with levels added every
    CHEMISTRY_LEVEL_SPACING in ln p over CHEMISTRY_LEVEL_DEPTH scale heights
    below the match, T and K_zz linear in ln p (the climate stratosphere is
    an isotherm there, so the temperature profile is unchanged)."""
    pm = p_match_bar*sch.BAR
    x_new = np.log(pm) + np.arange(0.0, CHEMISTRY_LEVEL_DEPTH + 1e-9,
                                   CHEMISTRY_LEVEL_SPACING)
    lnP = np.log(P)
    keep = (x_new < lnP[0]) & (x_new > lnP[-1])
    x_new = x_new[keep]
    x_new = np.array([x for x in x_new
                      if np.min(np.abs(lnP - x)) > 1.0e-6])
    x_all = np.sort(np.concatenate([lnP, x_new]))[::-1]
    T_all = np.interp(x_all, lnP[::-1], T[::-1])
    K_all = (np.interp(x_all, lnP[::-1], Kzz[::-1]) if Kzz is not None
             else None)
    # Checkpoint identity includes the physical pressure grid. Scalar libm exp
    # gives each log-pressure node the same rounding on both launch paths.
    pressures = np.fromiter(map(math.exp, x_all), dtype=np.float64, count=x_all.size)
    return pressures, T_all, K_all


def temperature_rise_at(res, p_dyn):
    """The solved rise Delta T at pressures p_dyn [dyn/cm^2]: the column
    solution inside its domain, its value at the match above it (the
    reference column is an isotherm there), zero below it."""
    s = res['domain']['s']
    x = -np.log(np.asarray(p_dyn, dtype=float))
    out = np.interp(x, s, res['dT'], left=0.0, right=res['dT_match'])
    return out


# The top of the climate solve by default [dyn/cm^2]: 1e-8 bar, two decades
# above the matching level; only the climate column below the match is used.
CLIMATE_P_TOP_DYN = 1.0e-2

# The dissociation energy of H2 from its ground level, D0 = 36118.11 cm^-1
# (Huber & Herzberg 1979; the value molecular_reaction_heat.f90 uses for
# the same reaction), in erg.
D0_H2_ERG = 36118.11*6.62607015e-27*2.99792458e10


def production_rates_on_layers(production, nz, nprocesses):
    """Photochem's `ProductionLoss.production` [cm^-3 s^-1] as an (nz,
    nprocesses) array: one row for each layer, one column for each entry of
    `production_rx`, the layout the v0.9.3 interface declares
    (bindings/photochem/cython/ProductionLoss.pyx: "shape (nz,
    nproduction)").  The shape is checked against that declaration rather
    than inferred, so a square array (nz == nprocesses) is read in the
    declared orientation; any other shape is a refusal."""
    prod = np.asarray(production, dtype=float)
    if prod.ndim != 2 or prod.shape != (int(nz), int(nprocesses)):
        sch.refuse('Photochem returned a production array of shape %s; the '
                   'interface declares (nz, nproduction) = (%d, %d)'
                   % (prod.shape, int(nz), int(nprocesses)))
    return prod


def recombination_heating_of_inflowing_atoms(pc, args):
    """The heat the atomic hydrogen the wind mixes down through the matching
    surface releases in the column, as a `chemical_heating` of
    conducted_heat_column_balance (per node, in the units of A w D), and its
    record; (None, record) when no atoms come in.

    TOTAL: an inflow phi_in [atoms cm^-2 s^-1] of atomic H through the top
    face, at steady state, leaves the column as H2 (the elemental hydrogen
    flux is fixed), so by Hess's law the column receives
    F_chem = phi_in D0/2 [erg cm^-2 s^-1] whatever the path; the wind does
    not charge this energy, because the atoms leave its base cell before
    they recombine.  An outflow of atoms has no counterpart here: their
    dissociation was charged where it happened, in the wind.

    SHAPE: the column's own H + H (+ M) -> H2 (+ M) rate per unit mass,
    normalized to F_chem.  VALIDITY: that rate is dominated by the inflowing
    atoms wherever they raise q_H above its photolytic value, which is where
    the deposition matters; the record gives the ratio of the column's whole
    H + H rate times D0 to F_chem (1 when every recombination is of an
    inflowing atom, above 1 where photolytic atoms recombine as well, which
    then shares the shape but not the total)."""
    rec = dict(F_chem=0.0, phi_in=0.0, rate_ratio=float('nan'),
               reaction='')
    if args.trial_flux_H2 is None:
        return None, rec
    r_top = model_top_radius(pc)
    area = 4.0*np.pi*r_top*r_top
    phi_atomic = ((args.trial_flux_H - args.trial_flux_H2)
                  /(sch.ATOMIC_WEIGHT['H']*sch.MAMU)/area)
    if phi_atomic >= 0.0:
        return None, rec
    phi_in = -phi_atomic
    F_chem = phi_in*0.5*D0_H2_ERG
    pl = pc.production_and_loss('H2', pc.wrk.usol)
    names = [str(n).strip() for n in pl.production_rx]
    # the recombination itself, H + H (+ M) -> H2 (+ M); the abstractions
    # H + HX -> H2 + X also make H2 from an atom but release D0 - D(H-X)
    idx = [i for i, n in enumerate(names)
           if n.replace(' ', '').split('=>')[0] in ('H+H', 'H+H+M')]
    if not idx:
        sch.refuse('the mechanism has no H + H -> H2 reaction to place the '
                   'recombination heat of the inflowing atoms with')
    prod = production_rates_on_layers(pl.production, int(pc.var.nz),
                                      len(names))
    rate = np.sum(prod[:, idx], axis=1)                 # cm^-3 s^-1
    z = np.asarray(pc.var.z, dtype=float)
    dz = np.gradient(z)
    p_dyn = np.asarray(pc.wrk.pressure_hydro, dtype=float)
    rho = np.asarray(pc.wrk.density, dtype=float)*np.asarray(
        pc.wrk.mubar, dtype=float)*sch.MAMU
    per_mass = rate*D0_H2_ERG/rho                       # erg g^-1 s^-1
    rec.update(F_chem=float(F_chem), phi_in=float(phi_in),
               rate_ratio=float(np.sum(rate*dz)*D0_H2_ERG/F_chem),
               reaction='; '.join(names[i] for i in idx))
    lnp_asc = np.log(p_dyn)[::-1]
    pm_asc = per_mass[::-1]

    def heating(d):
        h = np.interp(np.log(d['p_bar']*sch.BAR), lnp_asc, pm_asc)
        H = d['geom'].area*d['geom'].w*h
        H[0] = 0.0
        tot = np.sum(H)
        if not tot > 0.0:
            sch.refuse('the column carries no H + H recombination below '
                       'the match to place the inflowing atoms\' heat with')
        return H*d['geom'].area[-1]*F_chem/tot
    return heating, rec


def conducted_heat_column_state(pc, args, counts, emission, T_reference,
                                p_floor_bar, native_heating=None):
    """Solve the column's temperature under the conducted flux with the
    composition the chemistry currently holds.  T_reference(p_dyn) is the
    climate temperature: the reference state, never the warmed one."""
    import conducted_heat_column_balance as chb
    sol = pc.return_atmosphere()
    p_dyn = np.asarray(sol['pressure'], dtype=float)
    p_bar = p_dyn/sch.BAR
    nparticles = int(pc.dat.np)
    particles = set(list(pc.dat.species_names)[:nparticles])
    gas = {sp: np.asarray(y, dtype=float) for sp, y in sol.items()
           if sp in counts and sp not in particles}
    mu = sch.mean_molecular_weight(gas, counts)
    mix = {sp: gas[sp] for sp in ('He', 'H2', 'H') + chb.EMITTERS
           if sp in gas}
    if EDDY_HEAT.get('levels_dyn') is not None:
        # The reference column's own nodes are added to the chemistry levels
        # the column is built from, so that T0 at the column's nodes (the
        # same lattice, ColumnResponse dlnp) is the solved T0 itself and not
        # an interpolation of it across the chemistry grid; the composition
        # at the added levels is the column's own interpolation rule
        # (ColumnResponse._profile_at: He and H2 and the particle mass
        # linear in ln p, the rest log-linear), so the column sees the same
        # composition as without them.
        lv = EDDY_HEAT['levels_dyn']
        lv = lv[lv <= p_dyn.max()]
        x_old = np.log(p_dyn)
        o = np.argsort(x_old)
        x_new = np.unique(np.concatenate([x_old, np.log(lv)]))
        x_new = x_new[np.concatenate([[True], np.diff(x_new) > 1e-9])]
        mu = np.interp(x_new, x_old[o], np.asarray(mu, dtype=float)[o])
        mix = {sp: (np.interp(x_new, x_old[o], v[o]) if sp in ('He', 'H2')
                    else np.exp(np.interp(x_new, x_old[o],
                                          np.log(np.maximum(v[o], 1e-300)))))
               for sp, v in mix.items()}
        p_dyn = np.exp(x_new)
        p_bar = p_dyn/sch.BAR
    # The uppermost chemistry value is at a cell center. Continue its
    # composition to the physical matching face and evaluate the reference
    # temperature there before integrating dr/dln(p).
    p_face_dyn = args.p_match*sch.BAR
    if p_face_dyn < np.min(p_dyn):
        top = int(np.argmin(p_dyn))
        p_dyn = np.append(p_dyn, p_face_dyn)
        mu = np.append(mu, mu[top])
        mix = {sp: np.append(values, values[top]) for sp, values in mix.items()}
        order = np.argsort(p_dyn)[::-1]
        p_dyn, mu = p_dyn[order], mu[order]
        mix = {sp: values[order] for sp, values in mix.items()}
        p_bar = p_dyn/sch.BAR
        p_bar[-1] = args.p_match
    T0 = T_reference(p_dyn)
    r_cm = sch.hydrostatic_radius(p_bar, T0, mu, args.mp, args.r_ref,
                                  args.p_ref)*sch.RJ
    col = chb.ColumnResponse(p_bar, T0, r_cm, mu*sch.MAMU, mix,
                             args.mp*sch.MJ, args.p_match, emission=emission,
                             nh3_h2_rate_analog=args.nh3_h2_rate_analog,
                             kzz=EDDY_HEAT.get('kzz'),
                             reference_radiative_flux=EDDY_HEAT.get(
                                 'radiative_flux'))
    chem, chem_rec = recombination_heating_of_inflowing_atoms(pc, args)
    xray, xray_rec = xray_heating_of_column(pc, args)
    if native_heating is not None:
        # The direct deposition ledger still supplies the radiation response.
        # Only the exact signed source enters the thermal equation here.
        xray_rec['applied'] = False
        xray = native_heating
    if xray is not None:
        # both are heatings held at fixed pressure: their sum is the one
        # `chemical_heating` the balance takes
        recomb = chem
        chem = (xray if recomb is None
                else (lambda d: recomb(d) + xray(d)))
    if args.column_band_transfer == 'thin':
        res = col.solve(args.conducted_heat_flux,
                        treatment=args.column_energy_treatment,
                        p_floor_bar=p_floor_bar, chemical_heating=chem)
    elif args.column_band_transfer == 'cooling_to_space_exchange':
        res = col.solve_with_included_exchange(
            args.conducted_heat_flux, treatment=args.column_energy_treatment,
            p_floor_bar=p_floor_bar, chemical_heating=chem)
    else:
        res = col.solve(args.conducted_heat_flux,
                        treatment=args.column_energy_treatment,
                        p_floor_bar=p_floor_bar,
                        transfer=args.column_band_transfer,
                        exchange_shift_max_K=args.column_exchange_shift_max,
                        chemical_heating=chem)
    res['recombination'] = chem_rec
    res['xray'] = xray_rec
    if native_heating is not None:
        from lower_column.thermal_coupling import verify_thermal_balance
        res['thermal_balance'] = verify_thermal_balance(chb, col, res, chem)
        res['native_thermal_rates'] = (np.array(pc.wrk.pressure_hydro)/sch.BAR,
                                       native_heating.heating)
    return res


def chemistry_on_new_temperature(pc, args, counts, Pc, Tc, Kc, profile):
    """Re-solve the chemistry on the temperature Tc of the climate grid Pc,
    starting from the solution it holds (`reinitialize_to_new_climate_PT`
    with the current mixing ratios), with the whole temperature profile up
    to the top face (`profile`, `chemistry_temperature_profile`) set as the
    one the chemistry runs on, the same escape boundary condition and the
    same placing of the top face as the first solve."""
    nparticles = int(pc.dat.np)
    names = list(pc.dat.species_names)
    nsl = int(pc.dat.nsl)
    gas_names = names[nparticles:len(names) - 2 - nsl]
    clim = pc.return_atmosphere_climate_grid()
    mix = {sp: np.asarray(clim[sp], dtype=float) for sp in gas_names}
    pc.reinitialize_to_new_climate_PT(Pc, Tc, Kc, mix)
    set_chemistry_temperature(pc, profile)
    impose_elemental_escape_flux(pc, counts, args.trial_flux_H,
                                 args.trial_flux_He, args.trial_flux_H2)
    n_solve = getattr(pc, 'new_temperature_solves', 0) + 1
    pc.new_temperature_solves = n_solve
    solve = 'new-temperature solve %d' % n_solve
    give_up, reached = steady_state_with_stall_retry(pc, args.blocks, solve)
    print('  chemistry on the warmed column: t = %.3e s%s%s'
          % (pc.wrk.tn, '  STEADY' if reached else '',
             '  GAVE UP' if give_up else ''), flush=True)
    if give_up or not reached:
        sch.refuse('the chemistry did not reach steady state on the column '
                   'warmed by the conducted heat flux, nor on the retry from '
                   'the stalled state at rtol %.0e (reached_steady_state '
                   '= %s, gave_up = %s)' % (STALL_RETRY_RTOL, reached,
                                            give_up))
    steady_state_with_top_face_at_match(pc, args.p_match*sch.BAR,
                                        args.blocks,
                                        passes=args.top_pressure_passes,
                                        solve=solve)


def reference_column_on_chemistry_grid(pc, args, column):
    """(T_reference(p), Pc, Tc, Kc): the reference column (P, T, K) [dyn/cm2,
    K, cm2/s], interpolated in ln p onto the climate grid Pc of the chemistry;
    K from the eddy-coefficient arguments when they state one."""
    P_ref, T_ref = column[0], column[1]
    lnP_ref = np.log(P_ref)[::-1]
    T_ref_asc = T_ref[::-1]

    def T_reference(p_dyn):
        return np.interp(np.log(p_dyn), lnP_ref, T_ref_asc)

    Pc = np.asarray(pc.gdat.P_clima_grid, dtype=float)
    Tc = T_reference(Pc)
    Kc = sch.eddy_diffusion_coefficient(Pc/sch.BAR, args)
    if Kc is None:
        Kc = np.interp(np.log(Pc), lnP_ref, column[2][::-1])
    return T_reference, Pc, Tc, Kc


def conducted_heat_iteration(pc, args, column, p_floor_bar):
    """Temperature and composition of the column under the conducted flux,
    iterated to agreement: column energy balance with the chemistry's
    composition, chemistry re-solved on the new temperature, until the
    matching-level temperature moves by less than
    --column-energy-tolerance [K].  Returns the last column solution and the
    record of the iterations."""
    import conducted_heat_column_balance as chb
    T_reference, Pc, Tc_ref, Kc = reference_column_on_chemistry_grid(
        pc, args, column)
    counts = species_element_counts(pc)
    emission = chb.LTEBandEmission()
    history = []
    previous = None
    for it in range(args.column_energy_max_iterations):
        res = conducted_heat_column_state(pc, args, counts, emission,
                                          T_reference, p_floor_bar)
        history.append(res['T_match'])
        print('  column energy balance %d: F = %.4g erg/cm2/s, treatment %s,'
              ' T_match = %.3f K (rise %.3f K, e-folding %.3f H, domain %.2f H,'
              ' %d Newton iterations)'
              % (it, args.conducted_heat_flux, args.column_energy_treatment,
                 res['T_match'], res['dT_match'], res['e_folding_H'],
                 res['depth_H'], res['newton_iterations']), flush=True)
        tl = res.get('thin_layer')
        if tl is not None and tl['exceeded'] and \
                args.column_band_transfer == 'thin':
            print('  WARNING: ' + tl['message'] + ' (thin_layer_limit_exceeded'
                  ' T; largest absorbed fraction %.4f, %s %s bin %.0f-%.0f'
                  ' cm^-1)' % (tl['max_absorbed'], tl['species'], tl['band'],
                               tl['bin_cm'][0], tl['bin_cm'][1]), flush=True)
        if 'exchange' in res and res['exchange'].get('included'):
            print('    transfer %s: the exchange inside the warmed layer is'
                  ' solved, T_match %.3f K above the cooling-to-space value'
                  % (args.column_band_transfer, res['exchange']['shift_K']),
                  flush=True)
        elif 'exchange' in res:
            print('    transfer %s: neglected exchange shifts T_match by'
                  ' %.3f K to first order (bound %.3g K)'
                  % (args.column_band_transfer, res['exchange']['shift_K'],
                     res['exchange']['shift_max_K']), flush=True)
        if previous is not None and \
                abs(res['T_match'] - previous) < args.column_energy_tolerance:
            res['iterations'] = it + 1
            res['T_match_history'] = history
            res['T_reference_fn'] = T_reference
            return res
        previous = res['T_match']
        Tc_new = Tc_ref + temperature_rise_at(res, Pc)
        chemistry_on_new_temperature(
            pc, args, counts, Pc, Tc_new, Kc,
            chemistry_temperature_profile(args, column, res))
    sch.refuse('the column temperature and the chemistry did not agree to '
               '%.3g K at the match in %d iterations (T_match history %s)'
               % (args.column_energy_tolerance,
                  args.column_energy_max_iterations,
                  ', '.join('%.2f' % t for t in history)))


def column_heat_note(args, res):
    """The notes sentence of a profile written under a conducted flux."""
    shares = sorted(res['band_shares'], key=lambda r: -abs(r[4]))[:3]
    rec = res.get('recombination') or {}
    chem = (' plus %.4g erg/cm2/s recombination heat of the inflowing'
            ' atomic H' % rec['F_chem']) if rec.get('F_chem', 0.0) > 0.0 \
        else ''
    xr = res.get('xray') or {}
    if res.get('native_thermal_rates') is not None:
        chem += ' with ion heating, neutral chemical heating and H3+ infrared cooling'
        if 'heat_share' not in xr:
            chem += ' (no direct deposition spectrum was evaluated)'
        else:
            chem += (' (direct photoelectron heat is diagnostic, replaced'
                 ' by the native source; response heat row contains direct'
                 ' deposition only, excluding native ion-driver/D2 heat and'
                 ' H3+ infrared cooling)')
    elif xr.get('applied'):
        chem += (' plus %.4g erg/cm2/s heat of the %.4g erg/cm2/s of'
                 ' photoionizing radiation the wind transmits (absorbed'
                 ' %.4g, half the heat above %.3e bar)'
                 % (xr['heat'], xr['incident'], xr['absorbed'],
                    xr['p_half_heat_bar']))
    head = ('Column energy balance below p_match under the conducted heat'
            ' flux %.4g erg/cm2/s' % args.conducted_heat_flux) + chem
    if args.eddy_heat_transport == 'on':
        head += ', with the eddy heat flux rho c_p K_zz (dT/dz + g/c_p)'
    return head + (' (conducted_heat_column_balance.py, %s%s):'
                   ' T_match %.2f K, rise %.2f K, e-folding %.3f H; bands %s;'
                   ' %d chemistry-temperature iterations.'
                   % (args.column_energy_treatment,
                      '' if args.column_band_transfer == 'thin'
                      else ', transfer ' + args.column_band_transfer,
                      res['T_match'], res['dT_match'], res['e_folding_H'],
                      ', '.join('%s %s %.0f%%' % (r[0], r[1], 100*r[4])
                                for r in shares), res['iterations']))


def write_column_heat_record(args, res):
    """`conducted_heat_column.txt` beside the profile: the column solution
    on its own nodes, with the band shares, the optical depths and the
    energy budget in the header."""
    _strict_heat_gate(args, res)
    d = res['domain']
    path = os.path.join(args.run_dir, 'conducted_heat_column.txt')
    q = res['q']
    q_nodes = np.concatenate([[q[0]], 0.5*(q[1:] + q[:-1]),
                              [args.conducted_heat_flux]])
    with open(path, 'w') as f:
        f.write('# column energy balance under the conducted heat flux'
                ' (conducted_heat_column_balance.py)\n')
        f.write('# conducted_heat_flux_cgs %.10E\n' % args.conducted_heat_flux)
        f.write('# treatment %s\n' % args.column_energy_treatment)
        if args.column_energy_treatment == 'nlte':
            f.write('# nh3_h2_rate_analog %s\n' % args.nh3_h2_rate_analog)
        if args.column_band_transfer == 'thin':
            tl = res['thin_layer']
            f.write('# thin_layer_limit_exceeded %s\n'
                    % ('T' if tl['exceeded'] else 'F'))
            f.write('# thin_layer_max_absorbed_fraction %.6E (limit %.2f) at'
                    ' %s %s bin %.0f-%.0f cm^-1\n'
                    % (tl['max_absorbed'], tl['limit'], tl['species'],
                       tl['band'].replace(' ', '_'), tl['bin_cm'][0],
                       tl['bin_cm'][1]))
        if args.column_band_transfer != 'thin':
            f.write('# transfer %s\n' % args.column_band_transfer)
            x = res['exchange']
            if x.get('included'):
                f.write('# exchange included: T_match shift %.4f K from the'
                        ' exchange (solved, %d iterations), heating/F %.4e,'
                        ' nodes from %.4e bar\n'
                        % (x['shift_K'], x['iterations'],
                           x['heating_over_F'], x['p_k0_bar']))
            else:
                f.write('# exchange neglected: first-order T_match shift'
                        ' %.4f K (bound %.3g K), heating/F %.4e, nodes from'
                        ' %.4e bar\n'
                        % (x['shift_K'], x['shift_max_K'],
                           x.get('heating_over_F', 0.0),
                           x.get('p_k0_bar', 0.0)))
            for e in res['escape']:
                f.write('# escape %-5s %-22s beta(match) %.5f'
                        ' beta_min(warmed) %.5f\n'
                        % (e['species'], e['band'], e['beta_match'],
                           e['beta_min_warm']))
        rec = res.get('recombination')
        if rec is not None and rec['F_chem'] > 0.0:
            f.write('# recombination heat of the inflowing atomic hydrogen:'
                    ' %.6E erg/cm2/s (%.6E atoms/cm2/s in, D0/2 each),'
                    ' deposited with the shape of %s; column rate x D0 over'
                    ' it %.4f\n' % (rec['F_chem'], rec['phi_in'],
                                    rec['reaction'], rec['rate_ratio']))
        xr = res.get('xray') or {}
        if (res.get('native_thermal_rates') is not None
                and 'heat_share' not in xr):
            f.write('# direct photoelectron heat: unavailable; no direct'
                    ' deposition spectrum was evaluated\n')
        if xr.get('applied') or 'heat_share' in xr:
            f.write('# direct photoelectron heat: %s; response heat row is'
                    ' direct deposition only, excluding native ion-driver/D2'
                    ' heat and H3+ infrared cooling\n'
                    % ('applied to the thermal equation' if xr.get('applied')
                       else 'diagnostic, replaced by the native source'))
            f.write('# photoionizing radiation the wind transmits (wind face'
                    ' file): incident %.6E, absorbed %.6E, heat %.6E'
                    ' erg/cm2/s (heat share %.4f; Spencer-Fano share at 1 keV'
                    ' %.4f, x_e %.1e, T_e %.1f K); half the heat above %.4E'
                    ' bar\n' % (xr['incident'], xr['absorbed'], xr['heat'],
                                 xr['heat_share'], xr['eta_1keV'], xr['x_e'],
                                 xr['T_e'], xr['p_half_heat_bar']))
        if xr.get('ledger') is not None:
            # the energy ledger of the deposition (by depth in
            # wind_face_radiation.txt)
            f.write('# deposition ledger [erg/cm2/s] below %.6f nm: absorbed'
                    ' %.10E %s; closure %.3E\n'
                    % (xr['band_nm'][1], xr['absorbed'],
                       ' '.join('%s %.10E' % (k, xr['ledger'][k])
                                for k in LEDGER_KEYS),
                       xr['ledger_closure']))
        f.write('# eddy_heat_transport %s\n' % args.eddy_heat_transport)
        fl = res.get('face_fluxes_below_match')
        if fl is not None:
            f.write('# flux through the face below the match [erg/cm2/s,'
                    ' down positive]: molecular %.6E eddy %.6E (reference T0:'
                    ' molecular %.6E eddy %.6E) at %.6E bar\n'
                    % (fl['mol'][-1], fl['eddy'][-1], fl['mol0'][-1],
                       fl['eddy0'][-1], fl['p_face'][-1]))
        ri = res.get('reference_imbalance')
        if ri is not None:
            f.write('# reference imbalance max|S0| %.6E r^2 erg/cm2/s'
                    ' (zero where T0 solves its own energy balance with this'
                    ' column\'s conduction); held reference radiative'
                    ' heating %.6E\n'
                    % (ri['max_abs_S0'],
                       res['budget'].get('reference_radiative_heating', 0.0)))
        f.write('# T_match_K %.10E\n' % res['T_match'])
        f.write('# dT_match_K %.10E\n' % res['dT_match'])
        f.write('# e_folding_H %.6f\n' % res['e_folding_H'])
        f.write('# domain_depth_H %.4f (limited by the floor: %s)\n'
                % (res['depth_H'], res['depth_limited_by_floor']))
        f.write('# iterations %d, T_match history %s\n'
                % (res['iterations'],
                   ' '.join('%.4f' % t for t in res['T_match_history'])))
        b = res['budget']
        f.write('# budget [r^2 erg cm^-2 s^-1, r in cm]: emission excess %.10E,'
                ' bottom flux %.10E, top flux %.10E, relative error %.3E\n'
                % (b['excess'], b['bottom_flux'], b['top'],
                   b['relative_error']))
        for r in res['band_shares']:
            f.write('# band %-5s %-22s %-4s share %.5f\n'
                    % (r[0], r[1], r[2], r[4]))
        for o in res['optical_depth']:
            f.write('# tau %-5s %-22s tau_bar(match) %.3e tau_max_g(match)'
                    ' %.3e absorbed fraction of the excess %.3e\n'
                    % (o['species'], o['band'], o['tau_bar_at_match'],
                       o['tau_max_g_at_match'],
                       o['absorbed_fraction_of_excess']))
        f.write('# columns: p[bar] T_reference[K] T[K] dT[K]'
                ' q_down[erg/cm2/s]\n')
        for i in range(d['s'].size):
            f.write('%25.17E %25.17E %25.17E %25.17E %25.17E\n'
                    % (d['p_bar'][i], d['T0'][i], res['T'][i], res['dT'][i],
                       q_nodes[i]))
        if (res or {}).get('native_thermal_rates') is not None:
            from lower_column.thermal_records import write_native_rates
            write_native_rates(f, *res['native_thermal_rates'])
            if 'final_evaluation' in res:
                from lower_column.thermal_records import write_column_summaries
                write_column_summaries(f, res['final_evaluation'])
    print('wrote %s' % path)


def level_at_top_face(cols, p_match_bar):
    """`cols` (deep to shallow) with a level at the matching level p_match,
    the top face of the chemistry grid, half a cell above its top centre.

    The face state is continued from the two top cell centres, linearly in
    ln p: ln q for every positive mixing ratio and element ratio (q_H rises
    steeply toward a face the wind's atoms come in through, and a linear q
    could cross zero), the temperature, the radius and K_zz themselves, the
    mean particle mass rho/n_tot; then n_tot = p/(k T) and rho = n_tot times
    that mass, so the gas stays ideal at the new level.  F_ columns are
    constants.  A table that already reaches the match (or above it) gets
    the level by interpolation (insert_level).  Under a conducted flux the
    temperature and the radius are then replaced by the column solution's
    (profile_with_column_temperature), which is defined up to the match."""
    p = cols['p']
    if np.any(p == p_match_bar) or p[-1] < p_match_bar:
        return sch.insert_level(cols, p_match_bar)
    w = (np.log(p_match_bar) - np.log(p[-1]))/(np.log(p[-1]) - np.log(p[-2]))
    out = {}
    for name, y in cols.items():
        y = np.asarray(y, dtype=float)
        a, b = y[-2], y[-1]
        if name == 'p':
            v = p_match_bar
        elif name.startswith('F_'):
            v = b
        elif (name.startswith('q_') or name.startswith('X_')) and a > 0.0 \
                and b > 0.0:
            v = float(np.exp(np.log(b) + w*(np.log(b) - np.log(a))))
        else:
            v = b + w*(b - a)
        out[name] = np.append(y, v)
    if 'n_tot' in out and 'rho' in out and out['T'][-1] > 0.0:
        m_a = cols['rho'][-2]/cols['n_tot'][-2]
        m_b = cols['rho'][-1]/cols['n_tot'][-1]
        out['n_tot'][-1] = p_match_bar*sch.BAR/(sch.KB*out['T'][-1])
        out['rho'][-1] = out['n_tot'][-1]*(m_b + w*(m_b - m_a))
    return out


def profile_with_column_temperature(cols, res, args):
    """The written profile under the conducted flux: levels added at the
    nodes of the column solution whose rise exceeds PROFILE_LEVEL_DT_MIN, the
    temperature of the column solution at every level (the reference plus
    the rise; composition as the chemistry left it, linear in ln p at the
    added levels), n_tot = p/(k T), rho = n_tot mu m_u at the level's mean
    molecular weight, and r re-integrated hydrostatically from the reference
    level on the new temperature."""
    d = res['domain']
    add = d['p_bar'][np.abs(res['dT']) >= PROFILE_LEVEL_DT_MIN]
    for p in add:
        cols = sch.insert_level(cols, float(p))
    p_bar = cols['p']
    mu = cols['rho']/(cols['n_tot']*sch.MAMU)
    T_ref_cols = res['T_reference_fn'](p_bar*sch.BAR)
    if 'chemistry_temperature_at_pressure' in res:
        T = res['chemistry_temperature_at_pressure'](p_bar)
    else:
        T = T_ref_cols + temperature_rise_at(res, p_bar*sch.BAR)
    cols['T'] = T
    cols['n_tot'] = p_bar*sch.BAR/(sch.KB*T)
    cols['rho'] = cols['n_tot']*mu*sch.MAMU
    cols['r'] = sch.hydrostatic_radius(p_bar, T, mu, args.mp, args.r_ref,
                                       args.p_ref)
    return cols


def cold_trap_note(p_bar, ratios_gas, ratios_all, p_match, sol,
                   climate=None):
    """The cold trap as the two elemental sums the design asks for.

    At the matching level, the oxygen the gas phase carries and the oxygen
    every carrier carries.  The first is what the wind inherits; the second
    is what the deep atmosphere holds; the ratio is the fraction of the
    oxygen the condensate keeps below.  The water mixing ratio at the
    tropopause -- the level the climate solve puts the trap at -- is quoted
    beside it, because that is the number the published estimates state.
    """
    p = np.asarray(p_bar, dtype=float)
    im = int(np.argmin(np.abs(p - p_match)))
    parts = []
    for el in ('O', 'C', 'N'):
        if el in ratios_gas and el in ratios_all:
            g, a = float(ratios_gas[el][im]), float(ratios_all[el][im])
            parts.append('%s/H gas %.4e vs all-carrier %.4e' % (el, g, a))
    note = 'cold trap at the match: ' + '; '.join(parts) if parts else ''
    q = sol.get('H2O')
    if q is not None and climate is not None:
        qa = np.asarray(q, dtype=float)
        it = int(np.argmin(np.abs(p - climate['P_trop_bar'])))
        note += ('; chemistry q_H2O at the tropopause (%.4g bar) %.4e, at '
                 'the match %.4e'
                 % (climate['P_trop_bar'], float(qa[it]), float(qa[im])))
    return note + '.'


def parse_adapter_args(argv=None):
    """Parse the ordinary adapter arguments without scientific execution."""
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    sch.add_common_arguments(ap)
    ap.add_argument('--tp-file', default=None,
                    help='prescribed T(p) [and K_zz(p)] column (milestone'
                         ' E2); mutually exclusive with --climate')
    ap.add_argument('--climate', action='store_true',
                    help='solve the radiative-convective column for T(p)'
                         ' instead of prescribing it (milestone E3)')
    ap.add_argument('--climate-p-deep', type=float, default=10.0,
                    help='deep boundary of the climate solve [bar]'
                         ' (default 10)')
    ap.add_argument('--climate-p-top', type=float, default=None,
                    help='top of the climate solve [dyn/cm^2]; default'
                         ' 1e-2 (1e-8 bar), above the matching level where'
                         ' the chemistry grid ends')
    ap.add_argument('--climate-layers', type=int, default=60,
                    help='number of climate layers (default 60)')
    ap.add_argument('--surface-albedo', type=float, default=0.0,
                    help='albedo of the deep boundary (default 0)')
    ap.add_argument('--climate-t-deep-guess', type=float, default=400.0,
                    help='start of the bracket of the deep-temperature'
                         ' fixed point (deep composition in chemical'
                         ' equilibrium) [K]; the root does not depend on it')
    ap.add_argument('--climate-t-trop-guess', type=float, default=120.0,
                    help='initial guess for the stratospheric temperature'
                         ' [K]; it is solved for, not imposed')
    ap.add_argument('--p-unit', default='dyn', choices=('dyn', 'bar'),
                    help='pressure unit of --tp-file (default dyn/cm^2)')
    ap.add_argument('--stellar-flux', required=True,
                    help='stellar spectrum, erg/cm^2/s/nm')
    ap.add_argument('--flux-at-planet', action='store_true',
                    help='the spectrum is already at the planet')
    ap.add_argument('--wavelength-unit', default='nm', choices=('nm', 'A'),
                    help='wavelength unit and flux-density denominator of'
                         ' --stellar-flux (default nm, i.e. erg/cm^2/s/nm)')
    ap.add_argument('--r-star', type=float, default=None,
                    help='stellar radius [R_sun], for the dilution')
    ap.add_argument('--a-orb', type=float, default=None,
                    help='orbital distance [AU], for the dilution')
    ap.add_argument('--atoms', default='H,He,N,O,C',
                    help='atom list of the Zahnle set (default H,He,N,O,C;'
                         ' add S for the gas-giant sulfur mechanism)')
    ap.add_argument('--mechanism', default=None,
                    help='use this mechanism file instead of a Zahnle set')
    ap.add_argument('--thermo', default=None)
    ap.add_argument('--data-dir', default=None)
    ap.add_argument('--abundances', default=None,
                    help='comma-separated El=value overrides of the Lodders'
                         ' 2009 vector, as number ratios to H')
    ap.add_argument('--zenith', type=float, default=None,
                    help='solar zenith angle of Photochem [deg] (default 48);'
                         ' under --face-geometry wind the convention sets it'
                         ' and stating it is refused')
    # DEFAULT `wind`: the column models take the stellar energy the wind's
    # input states (2D approximate method -> dayside_dilution), one
    # convention for every flux crossing the face. `per_model` keeps each
    # column model's own convention.
    ap.add_argument('--face-geometry', default='wind',
                    choices=FACE_GEOMETRIES,
                    help='how the column models take the stellar beam:'
                         ' per_model (Photochem 0.5 F at --zenith,'
                         ' the climate model F/4 over its zenith quadrature,'
                         ' each code\'s own convention) or wind (default; both take'
                         ' the wind\'s dayside dilution xi_w F per unit face'
                         ' area with the angular distribution it implies)')
    ap.add_argument('--wind-dilution', type=float, default=None,
                    help='the wind\'s dayside dilution xi_w (1, 0.5 or'
                         ' 0.25; EXHALE_setup.out "Dayside dilution") for'
                         ' --face-geometry wind without a face file; with'
                         ' --wind-face-optical-depth the file states it')
    ap.add_argument('--wind-face-optical-depth', default=None,
                    help='the wind\'s radial optical depth at the matching'
                         ' face below 120.1 nm (a file whose first line is'
                         ' "# EXHALE wind_face_optical_depth 1"; format in'
                         ' read_wind_face_optical_depth). Given, the'
                         ' spectrum Photochem and the climate model take is'
                         ' attenuated by it at each model\'s own slant, and'
                         ' the X-rays and EUV it transmits below the climate'
                         ' model\'s first wavelength edge are deposited in'
                         ' the column by channel, their direct heat in the'
                         ' column energy balance (with --climate and'
                         ' --conducted-heat-flux; ledger in'
                         ' wind_face_radiation.txt, response record'
                         ' wind_face_response.npz). Absent (default), the'
                         ' spectrum is the star\'s')
    ap.add_argument('--toa', type=float, default=None,
                    help='REFUSED: the model top is the matching level'
                         ' (its top face at --p-match). Kept only to say so')
    ap.add_argument('--p-top-bar', type=float, default=None,
                    help='REFUSED, for the reason --toa is')
    ap.add_argument('--trial-flux-H2', type=float, default=None,
                    help='the part of --trial-flux-H that H2 carries through'
                         ' the top face [g/s of hydrogen nuclei, outward'
                         ' positive]; atomic H carries the rest, negative'
                         ' where the wind mixes atoms down. The wind states'
                         ' it (EXHALE_resolved.out base_face_H2_flux_cgs).'
                         ' Without it the whole elemental flux goes on H2'
                         ' (split by the top\'s own atomic share above 1'
                         ' per cent)')
    ap.add_argument('--boa-pressure-factor', type=float, default=5.0,
                    help='the photochemical model bottom sits this factor'
                         ' deeper in pressure than the deepest quench level'
                         ' (photochem default 5); state 1 on an atmosphere'
                         ' too cold to carry a quench level inside the'
                         ' column')
    ap.add_argument('--t-max', type=float, default=None,
                    help='truncate the column above this temperature')
    ap.add_argument('--blocks', type=int, default=400)
    ap.add_argument('--conducted-heat-flux', type=float, default=0.0,
                    help='heat flux the escape wind conducts into the column'
                         ' through the matching level [erg cm^-2 s^-1],'
                         ' positive into the column (EXHALE_resolved.out'
                         ' base_conductive_flux_cgs). Nonzero solves the'
                         ' column energy balance below p_match'
                         ' (conducted_heat_column_balance.py) and iterates'
                         ' it with the chemistry; 0 (default) writes the'
                         ' profile without it')
    ap.add_argument('--column-energy-treatment', default='nlte',
                    choices=('nlte', 'nlte_partial', 'lte', 'rotational'),
                    help='band emission of the column energy balance: nlte'
                         ' (default; vibrational bands with published V-T'
                         ' rates as two-level systems, the rest in LTE),'
                         ' lte (every band in LTE, an upper bound on the'
                         ' cooling), rotational (rotational bands only, a'
                         ' lower bound), nlte_partial (two-level also for a'
                         ' band whose rates miss a partner, a lower bound on'
                         ' its emission)')
    ap.add_argument('--nh3-h2-rate-analog',
                    default='cd4_bending',
                    choices=('cd4_bending', 'water_bending_overtone'),
                    help='the analog whose measured k(H2)/k(He) turns the'
                         ' measured NH3 nu2 + He de-excitation rate into the'
                         ' unmeasured NH3 nu2 + H2 one (treatment nlte only):'
                         ' cd4_bending (default; CD4 bending modes, Siddles'
                         ' et al. 1994 Tables 1-2, 27.5-49), or'
                         ' water_bending_overtone (H2O 2nu2 at 295 K, Zittel'
                         ' & Masturzo 1991 Table I over Hovis & Moore 1980'
                         ' Table III, 9.06, held constant in T)')
    ap.add_argument('--column-band-transfer', default='thin',
                    choices=('thin', 'cooling_to_space',
                             'cooling_to_space_exchange'),
                    help='how the band emission of the column energy balance'
                         ' leaves the column: thin (default; all of it;'
                         ' flagged, not refused, when more than 10 per cent'
                         ' of a bin\'s excess is absorbed above: a WARNING'
                         ' and thin_layer_limit_exceeded T in the header) or'
                         ' cooling_to_space (the'
                         ' upward half escapes through the column above with'
                         ' the k-distribution transmission, Dickinson 1972'
                         ' Eq. 33; refused when the neglected exchange inside'
                         ' the warmed layer moves T_match by more than'
                         ' --column-exchange-shift-max) or'
                         ' cooling_to_space_exchange (cooling_to_space with'
                         ' that exchange solved instead of neglected: no such'
                         ' bound)')
    ap.add_argument('--column-exchange-shift-max', type=float,
                    default=1.0,
                    help='validity bound of cooling_to_space [K] (default 1)')
    ap.add_argument('--top-pressure-passes', type=int,
                    default=TOP_PRESSURE_PASSES,
                    help='largest number of re-pinned solves of the model top'
                         ' (default %d); the agreement they must reach,'
                         ' TOP_FACE_TOL (1e-3 in ln p), is not changed by it. A grid whose'
                         ' top converges by alternating passes needs more of'
                         ' them' % TOP_PRESSURE_PASSES)
    ap.add_argument('--column-energy-tolerance', type=float,
                    default=COLUMN_TEMPERATURE_TOL,
                    help='agreement of the matching-level temperature between'
                         ' successive column solutions [K] (default 1)')
    ap.add_argument('--column-energy-max-iterations', type=int, default=8)
    # DEFAULT off (from the measurement of
    # md/eddy_heat_transport_column_20261010.md): with the chemistry's
    # K_zz as a heat diffusivity no reference climate exists above
    # K_zz ~ 1.4e6 cm^2 s^-1 (xi_w = 1; 1.8e5 at the per-model geometry):
    # the eddy cooling drives the stratosphere below 50 K, so the K_zz = 1e9
    # of the LHS 1140 b closures cannot be a turbulent heat diffusivity.
    # K_zz is therefore used as an EFFECTIVE TRACER-MIXING coefficient that
    # carries no heat. THE APPROXIMATION AND ITS SIZE: booked as a change
    # over the isothermal T0, the eddy flux would move T_match by -55 K
    # (K_zz = 1e9) to -2 K (1e5) (section 128); in a self-consistent
    # reference at K_zz = 1e5 it moves T_match by +3 K (section 130). Whether
    # turbulent dissipation heating (Hunten 1974, JGR 79, 2533) makes a
    # consistent treatment possible is under review; `on` keeps the
    # implementation for that review and for heat-diffusivity sensitivities.
    ap.add_argument('--eddy-heat-transport', default='off',
                    choices=('on', 'off'),
                    help='eddy heat flux rho c_p K_zz (dT/dz + g/c_p) with'
                         ' the K_zz of --kzz-const/--kzz-power: on'
                         ' solves the climate stratosphere in radiative +'
                         ' molecular + eddy energy balance (needs --climate)'
                         ' and adds the eddy flux to the column energy'
                         ' balance; off (default) keeps clima\'s isothermal'
                         ' stratosphere and molecular conduction only, K_zz'
                         ' a tracer-mixing coefficient')
    ap.add_argument('--workdir', default=None,
                    help='where the mechanism and flux files are written'
                         ' (default <run_dir>/photochem_work)')
    return ap.parse_args(argv)


def main(observe_state=None, exact_pair_iteration=None, *, args=None, resolved_input_check=None):
    """Run the adapter, optionally validating resolved inputs before chemistry."""
    args = parse_adapter_args() if args is None else args

    if args.wind_dilution is not None and (not np.isfinite(args.wind_dilution)
                                         or not 0.0 < args.wind_dilution <= 1.0):
        sch.refuse('--wind-dilution must be finite and in (0, 1]')
    if args.wind_face_optical_depth and not getattr(args,'_trial_fingerprint',None):
        sch.refuse('An attenuated lower boundary requires the closure trial and its evaluated wind')
    if args.p_match <= 0.0:
        sch.refuse('--p-match must be positive')
    # The model top is the matching level: above it the wind alone
    # describes the gas.
    if args.toa is not None or args.p_top_bar is not None:
        sch.refuse('--toa/--p-top-bar: the model top is the matching level '
                   '(its top face at --p-match %.3e bar); a top above it is '
                   'the overlap the matching surface removes. Remove '
                   'the option' % args.p_match)
    if args.trial_flux_H2 is not None and args.trial_flux_H == 0.0:
        sch.refuse('--trial-flux-H2 without an elemental --trial-flux-H')
    if args.climate == (args.tp_file is not None):
        sch.refuse('state exactly one of --tp-file (a prescribed column) and'
                   ' --climate (a solved one)')
    wdir = args.workdir or os.path.join(args.run_dir, 'photochem_work')
    os.makedirs(wdir, exist_ok=True)
    flux_file = os.path.join(wdir, 'flux_photochem.txt')
    face = (read_wind_face_optical_depth(args.wind_face_optical_depth)
            if args.wind_face_optical_depth else None)
    if args.face_geometry == 'wind' and args.zenith is not None:
        sch.refuse('--zenith with --face-geometry wind: the convention sets'
                   ' Photochem\'s zenith angle')
    if face is not None and args.wind_dilution is not None and \
            abs(args.wind_dilution - face['dilution']) > 1e-9:
        sch.refuse('--wind-dilution %.6g differs from the face file\'s %.6g'
                   % (args.wind_dilution, face['dilution']))
    xi_wind = face['dilution'] if face is not None else args.wind_dilution
    geometry = face_geometry(args.face_geometry, xi_wind,
                             48.0 if args.zenith is None else args.zenith,
                             CLIMATE_ZENITH_ANGLES)
    FACE_GEOMETRY.clear()
    FACE_GEOMETRY.update(geometry)
    args.zenith = geometry['photochem_zenith_deg']
    climate_flux_file = flux_file
    face_note = ''
    FACE_RADIATION.clear()
    wl, F0, dilution = stellar_flux_at_planet(args)
    if face is None:
        write_flux_table(flux_file, wl, F0)
        if args.climate and args.conducted_heat_flux != 0.0:
            FACE_RADIATION.update(face=None, geometry=geometry, wl=wl, F0=F0, climate=None)
    else:
        means = {}
        for model in ('photochem','climate'):
            mu = geometry[model+'_mu']
            flux = wfr.transmitted_energy_flux(face,wl,F0,mu)
            means[model] = np.average(flux, axis=0, weights=np.asarray(mu)*geometry[model+'_beam'])
        climate_flux_file = os.path.join(wdir, 'flux_climate.txt')
        write_flux_table(flux_file,wl,means['photochem'])
        write_flux_table(climate_flux_file,wl,means['climate'])
        t_pc, t_cl = [np.divide(means[m], F0, out=np.ones_like(F0), where=F0>0)
                      for m in ('photochem','climate')]
        FACE_RADIATION.update(face=face, geometry=geometry, wl=wl, F0=F0, climate=None)
        face_note = wind_face_attenuation_note(wl, F0, t_pc, t_cl, geometry,
                                               face)
        print('  ' + face_note, flush=True)
    mech, thermo, data_dir = mechanism_files(args, wdir)
    abundances = parse_abundances(args.abundances)

    column, climate = None, None
    EDDY_HEAT.clear()
    if args.eddy_heat_transport == 'on':
        if not args.climate and args.conducted_heat_flux != 0.0:
            sch.refuse('--eddy-heat-transport on needs the reference column'
                       ' solved with the same eddy heat flux (--climate);'
                       ' a prescribed --tp-file column is not a solution of'
                       ' it. State --eddy-heat-transport off with --tp-file')
        if args.climate:
            if sch.eddy_diffusion_coefficient(np.array([1.0]), args) is None:
                sch.refuse('--eddy-heat-transport on needs the eddy'
                           ' coefficient: state --kzz-const, or --kzz-power'
                           ' with --kzz-ref')
            EDDY_HEAT['kzz'] = (
                lambda p_bar: sch.eddy_diffusion_coefficient(
                    np.asarray(p_bar, dtype=float), args))
            EDDY_HEAT['radius_cm'] = (
                lambda p_bar, T, m_g: sch.hydrostatic_radius(
                    p_bar, T, m_g/sch.MAMU, args.mp, args.r_ref, args.p_ref)
                * sch.RJ)
    if args.climate:
        # The climate column must reach above the matching level, where the
        # chemistry grid ends; by default it reaches 1e-2 dyn/cm^2 (1e-8
        # bar), and only its part below the match is used.
        p_top_dyn = (args.climate_p_top if args.climate_p_top
                     else CLIMATE_P_TOP_DYN)
        climate = rcc.solve_radiative_convective_column(
            wdir, climate_flux_file, args.mp*sch.MJ, args.r_ref*sch.RJ,
            abundances,
            args.climate_p_deep, p_top_dyn=p_top_dyn,
            surface_albedo=args.surface_albedo,
            nlayers=args.climate_layers,
            t_deep_guess=args.climate_t_deep_guess,
            t_trop_guess=args.climate_t_trop_guess,
            zenith_u=geometry['climate_zenith_u'],
            photon_scale_factor=geometry['climate_photon_scale'],
            eddy_kzz=EDDY_HEAT.get('kzz'),
            radius_cm=EDDY_HEAT.get('radius_cm'),
            p_anchor_dyn=args.p_match*sch.BAR)
        st = climate.get('stratosphere')
        if st is not None:
            EDDY_HEAT['radiative_flux'] = rcc.net_flux_function(
                st['P_edges'], st['F_edges'])
            EDDY_HEAT['levels_dyn'] = np.asarray(st['P_dyn'], dtype=float)
        if FACE_RADIATION:
            FACE_RADIATION['climate'] = climate
        print('  ' + rcc.summary(climate))
        sys.stdout.flush()
        column = (climate['P_dyn'], climate['T'], None)

    conducted = args.conducted_heat_flux != 0.0 or face is not None
    if conducted:
        # The reference column the conducted heat is added to, on levels
        # fine enough below the match for the chemistry to see the response.
        if column is None:
            P0, T0c, K0 = read_tp_file(args.tp_file, args.p_unit)
        else:
            P0, T0c, K0 = column
        column = column_with_inserted_levels(P0, T0c, K0, args.p_match)

    if resolved_input_check is not None:
        resolved_input_check(args, mech, thermo, data_dir, column, climate)

    pc, reached, truncation, toa, imposed, r_top_imposed = \
        photochemical_steady_state(args, wdir, flux_file, mech, thermo,
                                   data_dir, abundances, column=column)

    if observe_state is not None:
        observe_state('initial', pc, args, mech, thermo, None, None)

    def thermal_solution(atmosphere):
        if face is not None:
            if exact_pair_iteration is not None:
                return exact_pair_iteration(atmosphere, args, column, p_floor)
            from lower_column.chemical_state import runtime as live_runtime
            from lower_column.column_thermal_equilibrium import run_coupled_column
            import conducted_heat_column_balance as thermal_column
            runtime = live_runtime(atmosphere, args, mech, thermo, data_dir, flux_file, climate)
            args._strict_thermal_required = True
            return run_coupled_column(atmosphere, args, column, p_floor,
                thermal_column.LTEBandEmission(), adapter=sys.modules[__name__], runtime=runtime)
        return atmosphere, conducted_heat_iteration(atmosphere, args, column, p_floor)

    column_heat = None
    if conducted:
        p_floor = climate['P_trop_bar'] if climate is not None else None
        pc, column_heat = thermal_solution(pc)

    # The hydrogen carrier split of the escape boundary condition, made
    # self-consistent: the split is decided on the composition the
    # imposition sees, and photochemistry dissociates H2 as it runs, so the
    # converged top can carry more atomic H than the boundary condition put
    # the flux on.  Where the two shares differ by more than
    # CARRIER_SHARE_TOL the measured split is re-imposed and the chemistry
    # re-solved (under the conducted heat, the whole column iteration).
    carrier_rounds = 0
    if 'H_atomic_share' in imposed:
        for _ in range(CARRIER_ROUNDS):
            f_now = hydrogen_carrier_split(pc, species_element_counts(pc))
            used = LAST_IMPOSITION['H_atomic_share_used']
            if abs(f_now - used) <= CARRIER_SHARE_TOL:
                break
            carrier_rounds += 1
            # The converged share falls as the share put on atomic H rises
            # (MEASURED at deep He/H 30 on the GJ 699 spectrum: 0 -> 0.098,
            # 0.098 -> 0.025, 0.025 -> 0.079, 0.079 -> 0.039, slope about
            # -0.75), so substituting the converged share alternates about
            # the fixed point; once a split is imposed the next one is the
            # mean of the imposed and the converged share (slope about
            # +0.13 there).
            CARRIER_SHARE_STATED['H'] = (f_now if used == 0.0
                                         else 0.5*(used + f_now))
            print('  carrier round %d: the converged top carries %.4e of its'
                  ' hydrogen nuclei as atomic H, the boundary condition %.4e;'
                  ' the split %.4e is imposed and the chemistry re-solved'
                  % (carrier_rounds, f_now, used, CARRIER_SHARE_STATED['H']),
                  flush=True)
            if conducted:
                if face is not None:
                    # This carrier split changes the physical upper boundary.
                    # Recreate the reference column so its actual native BCs
                    # receive the new split before the matched thermal solve.
                    from lower_column.neutral_ion_forcing import release_forcing
                    release_forcing(pc)
                    pc, reached, truncation, toa, imposed, r_top_imposed = \
                        photochemical_steady_state(args, wdir, flux_file, mech, thermo,
                                                   data_dir, abundances, column=column)
                pc, column_heat = thermal_solution(pc)
            else:
                ref = column if column is not None else \
                    read_tp_file(args.tp_file, args.p_unit)
                _, Pc, Tc, Kc = reference_column_on_chemistry_grid(pc, args,
                                                                   ref)
                chemistry_on_new_temperature(
                    pc, args, species_element_counts(pc), Pc, Tc, Kc,
                    chemistry_temperature_profile(args, ref))

    sol = pc.return_atmosphere()
    counts = species_element_counts(pc)
    measured, r_top = measured_elemental_escape_flux(pc, counts)
    flux_note = ('measured elemental escape at the model top (r_top = '
                 '%.6e cm): H %.6e g/s, He %.6e g/s; imposed H %.6e, He '
                 '%.6e' % (r_top, measured['H'], measured['He'],
                           args.trial_flux_H, args.trial_flux_He))
    print('  ' + flux_note)
    if 'H_atomic_share' in imposed:
        # The guard after the carrier rounds above: if the share the
        # boundary condition carries still differs from the converged top's
        # by more than CARRIER_SHARE_TOL, more than 1% of the hydrogen flux
        # was drained from the wrong carrier and the solution is not the one
        # that was asked for.
        f_final = hydrogen_carrier_split(pc, counts)
        used = LAST_IMPOSITION['H_atomic_share_used']
        print('  atomic-H share of the hydrogen nuclei at the model top: '
              '%.3e at the imposition, %.3e converged'
              % (imposed['H_atomic_share'], f_final))
        if abs(f_final - used) > CARRIER_SHARE_TOL:
            sch.refuse('the converged model top carries %.3f of its hydrogen'
                       ' nuclei as atomic H, but the boundary condition put'
                       ' %.3f of the elemental flux on atomic H after %d'
                       ' carrier rounds'
                       % (f_final, used, carrier_rounds))
        flux_note += ('; atomic-H share of the hydrogen nuclei at the top '
                      '%.3e imposed, %.3e converged'
                      % (imposed['H_atomic_share'], f_final))
        if carrier_rounds:
            flux_note += ('; the measured carrier split was re-imposed in %d'
                          ' round(s), atomic share of the boundary condition'
                          ' %.4e' % (carrier_rounds, used))
    if face is not None and column_heat is not None:
        verify_coupled_escape_flux(pc, counts, imposed,
            (args.trial_flux_H, args.trial_flux_He, args.trial_flux_H2), measured)
    else:
        require_flux_imposed_at_final_top(imposed, r_top)
    if column_heat is not None:
        write_column_heat_record(args, column_heat)
    nparticles = int(pc.dat.np)
    particles = set(list(pc.dat.species_names)[:nparticles])

    p_dyn = np.asarray(sol['pressure'], dtype=float)
    T = np.asarray(sol['temperature'], dtype=float)
    p_bar = p_dyn/sch.BAR

    # Two elemental sums, always: over the gas phase, which is what the wind
    # inherits and what the file's X_<El> columns carry by default, and over
    # every carrier including the condensates.  Their difference IS the cold
    # trap -- the nuclei the condensed phase holds back at each level -- so
    # both are computed and both are reported (design section 5, item 4).
    all_carriers = {sp: np.asarray(y, dtype=float) for sp, y in sol.items()
                    if sp in counts}
    gas_only = {sp: y for sp, y in all_carriers.items()
                if sp not in particles}
    ratios_gas, _ = sch.element_ratios(gas_only, counts)
    ratios_all, _ = sch.element_ratios(all_carriers, counts)
    mixing = all_carriers if args.count_condensates else gas_only
    ratios = ratios_all if args.count_condensates else ratios_gas
    mu = sch.mean_molecular_weight(mixing, counts)

    Kzz = sch.eddy_diffusion_coefficient(p_bar, args)
    if Kzz is None:
        if 'Kzz' in sol:
            Kzz = np.asarray(sol['Kzz'], dtype=float)
        else:
            sch.refuse('the solution carries no K_zz: state --kzz-const, '
                       'or --kzz-power with --kzz-ref')

    n_tot = p_dyn/(sch.KB*T)
    rho = n_tot*mu*sch.MAMU
    r_RJ = sch.hydrostatic_radius(p_bar, T, mu, args.mp, args.r_ref,
                                  args.p_ref)

    cols = {'p': p_bar, 'r': r_RJ, 'T': T, 'n_tot': n_tot, 'rho': rho,
            'Kzz': Kzz,
            'q_H2': np.asarray(sol.get('H2', np.zeros_like(p_bar))),
            'q_H': np.asarray(sol.get('H', np.zeros_like(p_bar)))}
    order = ['p', 'r', 'T', 'n_tot', 'rho', 'Kzz', 'q_H2', 'q_H']
    for el in sch.PROFILE_ELEMENTS:
        if el in ratios:
            cols['X_' + el] = ratios[el]
            order.append('X_' + el)
    cols['F_H'] = np.full_like(p_bar, args.trial_flux_H)
    cols['F_He'] = np.full_like(p_bar, args.trial_flux_He)
    order += ['F_H', 'F_He']
    for sp in sch.DIAGNOSTIC_MOLECULES:
        if sp in sol:
            cols['q_' + sp] = np.asarray(sol[sp], dtype=float)
            order.append('q_' + sp)

    p_deep = args.p_deep if args.p_deep else p_bar.max()
    # The table ends at the matching level, the top face of the chemistry
    # grid, whose state is continued from the top cell centres
    # (level_at_top_face).
    cols = level_at_top_face(sch.sort_deep_to_shallow(cols), args.p_match)
    cols = sch.clip_table(cols, p_deep, args.p_match)
    if column_heat is not None:
        cols = profile_with_column_temperature(cols, column_heat, args)

    fp = dict(
        source_code='photochem',
        mechanism=os.path.basename(mech), mechanism_sha=sch.sha256_file(mech),
        thermo=os.path.basename(thermo), thermo_sha=sch.sha256_file(thermo),
        stellar_flux=os.path.basename(args.stellar_flux),
        stellar_flux_sha=sch.sha256_file(args.stellar_flux),
        dilution=dilution,
        tp_file=(os.path.basename(args.tp_file) if args.tp_file
                 else 'climate'),
        tp_sha=sch.sha256_file(args.tp_file),
        boa_pressure_factor=args.boa_pressure_factor,
        mp_MJ=args.mp, r_ref_RJ=args.r_ref, p_ref_bar=args.p_ref,
        zenith_deg=args.zenith, toa_dyn=toa, t_max=args.t_max,
        kzz_const=args.kzz_const, count_condensates=args.count_condensates,
        abundances=sorted(abundances.items()),
        p_match_bar=args.p_match,
        trial_flux_H=args.trial_flux_H, trial_flux_He=args.trial_flux_He,
        model_top='top face at p_match',
    )
    if args.trial_flux_H2 is not None:
        fp.update(trial_flux_H2=args.trial_flux_H2)
    # Only off the defaults, so that a run without them keeps its
    # solution_id: the face convention and the wind's face file name a
    # different spectrum and a different column heating.
    if args.face_geometry != 'per_model':
        fp.update(face_geometry=args.face_geometry, wind_dilution=xi_wind)
    if face is not None:
        fp.update(wind_face_optical_depth_sha=face['sha'])
    if args.kzz_power is not None:
        # Only when it is in use: a fingerprint entry that is always present
        # would move the solution_id of every constant-K_zz run.
        fp.update(kzz_power=args.kzz_power, kzz_ref=args.kzz_ref,
                  kzz_ref_bar=args.kzz_ref_bar)
    if climate is not None:
        # The climate solve is part of the solution the id names, so its
        # configuration and its two answers enter the fingerprint.
        fp.update(climate_p_deep_bar=args.climate_p_deep,
                  climate_layers=args.climate_layers,
                  surface_albedo=args.surface_albedo,
                  climate_T_deep=climate['T_deep'],
                  climate_P_trop_bar=climate['P_trop_bar'],
                  climate_T_trop=climate['T_trop'])
        if climate.get('stratosphere') is not None:
            # only when on, so that an `off` run keeps its solution_id
            st = climate['stratosphere']
            fp.update(eddy_heat_transport='on',
                      stratosphere_T_anchor=float(st['T'][-1]),
                      stratosphere_T_min=st['T_min'])
    if column_heat is not None:
        # Only with a conducted flux, so that a run without one keeps its
        # solution_id: the flux, the treatment of the bands and the
        # temperature they gave at the match name a different solution.
        fp.update(conducted_heat_flux=args.conducted_heat_flux,
                  column_energy_treatment=args.column_energy_treatment,
                  column_T_match=column_heat['T_match'])
        if args.column_band_transfer != 'thin':
            # only off the default, so a thin solution keeps its id
            fp.update(column_band_transfer=args.column_band_transfer)
    try:
        import photochem
        version = 'photochem %s' % photochem.__version__
    except Exception:
        version = 'photochem (version unknown)'
    if face is not None:
        _strict_heat_gate(args,column_heat)
        proof = column_heat['strict_proof']
        fp.update(trial_fingerprint=args._trial_fingerprint, final_state_sha256=proof['state_hash'],
                  held_sha256=proof['held_hash'],fresh_sha256=proof['fresh_hash'])
    fp['source_version'] = version

    notes = 'F_H and F_He columns are the STATED trial fluxes; the header ' \
            'measured_flux_* are what the solution carries across its own ' \
            'top. ' + flux_note + '. '
    if climate is None:
        notes += 'T(p) prescribed, no climate step. '
    else:
        notes += rcc.summary(climate) + '. '
    notes += cold_trap_note(p_bar, ratios_gas, ratios_all, args.p_match,
                            sol, climate)
    notes += ' ' + truncation
    if column_heat is not None:
        notes += ' ' + column_heat_note(args, column_heat)
    if face is not None or args.face_geometry != 'per_model':
        # The notes line is cut at the 1000 characters the EXHALE reader
        # holds (lower_profile_schema.write_profile), and the schema writes
        # only the header keys it knows: the record of the face radiation
        # goes to its own file beside the profile.
        write_face_radiation_record(args, geometry, xi_wind, face, face_note,
                                    column_heat)
    p_face, _ = top_face_pressure(pc)
    notes += (' Model top: the top face at %.6e bar (%+.2e in ln p from the'
              ' matching level), the state at the match continued from the'
              ' two top cell centres; above the match the wind alone'
              ' describes the gas.' % (p_face/sch.BAR,
                                       np.log(p_face/(args.p_match*sch.BAR))))
    header = dict(
        solution_id=sch.solution_fingerprint(fp),
        source_code='photochem',
        source_version=version + ', photochem_to_lower_profile.py',
        mechanism='%s sha256 %s' % (os.path.basename(mech),
                                    sch.sha256_file(mech)[:16]),
        stellar_flux='%s sha256 %s dilution %.6E'
                     % (os.path.basename(args.stellar_flux),
                        sch.sha256_file(args.stellar_flux)[:16], dilution),
        p_match_bar=args.p_match, p_top_bar=0.0, p_deep_bar=0.0,
        trial_flux_H=args.trial_flux_H, trial_flux_He=args.trial_flux_He,
        measured_flux_H=measured['H'], measured_flux_He=measured['He'],
        iteration=args.iteration, reached_steady_state=bool(reached),
        notes=notes.strip())
    # what the column's stellar spectrum was attenuated by (user-approved
    # key; written with and without a face file)
    if observe_state is not None:
        observe_state('final', pc, args, mech, thermo, header['solution_id'], column_heat)
    header['stellar_flux_attenuation'] = wfr.attenuation_statement(face)
    if steady_state_retries(pc):
        # the passes that reached their steady state only on the single
        # retry from the stalled state (steady_state_with_stall_retry)
        header['steady_state_retry'] = '; '.join(
            'rtol=%.0e at pass %s' % (STALL_RETRY_RTOL, label)
            for label in steady_state_retries(pc))
    if args.trial_flux_H2 is not None:
        _, top_fluxes = pc.gas_fluxes()
        header.update(
            trial_flux_H2=args.trial_flux_H2,
            measured_flux_H2=float(top_fluxes.get('H2', 0.0))*2.0
            * 4.0*np.pi*r_top*r_top*sch.ATOMIC_WEIGHT['H']*sch.MAMU)
        if column_heat is not None and 'recombination' in column_heat:
            header['recombination_heat_flux_cgs'] = \
                column_heat['recombination']['F_chem']
    if column_heat is not None:
        header.update(conducted_heat_flux_cgs=args.conducted_heat_flux,
                      column_energy_treatment=args.column_energy_treatment,
                      column_T_match_K=column_heat['T_match'])
        if args.column_energy_treatment == 'nlte':
            header['nh3_h2_rate_analog'] = args.nh3_h2_rate_analog
        if args.column_band_transfer != 'thin':
            header['column_band_transfer'] = args.column_band_transfer
        else:
            tl = column_heat['thin_layer']
            header['thin_layer_limit_exceeded'] = 'T' if tl['exceeded'] \
                else 'F'
            header['thin_layer_max_absorbed_fraction'] = tl['max_absorbed']
            header['thin_layer_max_absorbed_bin'] = '%s_%s_%.0f-%.0f' % (
                tl['species'], tl['band'].replace(' ', '_'),
                tl['bin_cm'][0], tl['bin_cm'][1])

    deepest = {el: float(v[0]) for el, v in ratios.items()}
    want = {el: abundances[el]/abundances['H'] for el in abundances
            if el != 'H'}
    sch.write_handoff(args, cols, header, order, element_input=want,
               element_measured=deepest)
    if FACE_RADIATION.get('response') is not None:
        # the response of the consumed column to the face flux, for the
        # closure's radiation residual (wind_face_response.py)
        resp = dict(FACE_RADIATION['response'],
                    format_version=wfr.RESPONSE_RECORD_FORMAT,
                    consumed_face_sha256=face['sha'],
                    lower_profile_solution_id=header['solution_id'],
                    stellar_spectrum_sha256=sch.sha256_file(
                        args.stellar_flux),
                    incident_energy_flux=FACE_RADIATION['F0'][
                        FACE_RADIATION['wl'] < WIND_FACE_TAU_LAMBDA_MAX_NM])
        print('wrote %s' % wfr.write_response_record(args.run_dir, resp))

    return column_heat,header['solution_id']


def _strict_heat_gate(args, record):
    if (getattr(args, '_strict_thermal_required', False)
            or isinstance(record, dict) and ('strict_proof' in record
                or record.get('schema') == 'work-guess-v1' or record.get('mode') == 'work')):
        from lower_column.thermal_records import require_publishable_heat
        proof = require_publishable_heat(record)
        confirmation = record.get('outer_confirmation', {})
        if (confirmation.get('independent') is not True or confirmation.get('state_hash') != proof['state_hash']
                or not 0 <= confirmation.get('residual_K', np.inf) <= 1.
                or not 0 <= confirmation.get('shell_power_difference', np.inf) <= .05
                or not abs(confirmation.get('thermal_energy_residual', np.inf)) <= 1e-6):
            from lower_column.thermal_fixed_point import FatalEvaluationError
            raise FatalEvaluationError('Independent strict thermal confirmation is required')


if __name__ == '__main__':
    main()
