#!/usr/bin/env python3
"""Map an EXHALE state (Hydro_ioniz.txt + Ion_species.txt) onto the cell
centers of another grid, so that a state written on an earlier grid can be
loaded (`Load IC? True`) by a run whose grid construction has since changed
(load_IC refuses a state whose centers differ from the run's beyond 1e-10).

Usage:
  map_state_to_grid.py <src_dir> <target_grid_file> <out_dir> [--ic]
                       [--extrapolate-beyond <r/R_p>]
                       [--reservoir <El>/H <value> ...] [--uniform]

<src_dir>          holds Hydro_ioniz.txt and Ion_species.txt (or the *_IC.txt pair)
<target_grid_file> any Hydro_ioniz*.txt written by a run on the target grid;
                   only its first column (r) is read, ghost rows included
<out_dir>          receives Hydro_ioniz.txt and Ion_species.txt (with --ic,
                   Hydro_ioniz_IC.txt and Ion_species_IC.txt)

THE OUTPUT IS AN INITIALIZATION SEED, not a continuation of the source
trajectory: the `# coupling` line of the output says `mode=init t_phys=0
certified=F cert_reason=mapped_seed` whatever the source said (the source line is kept as
`# mapped-from-coupling:` provenance), because a nonconservative
interpolation is neither the certified state nor the physical clock of the
run that wrote it (finding B6 of the review of 2026-09-12). Each existing
`t_phys[s]` metadata record is reset to zero in both output files, and its
source value is kept as `# mapped-from-t_phys[s]`. Existing coupling records
are rewritten as mode=init t_phys=0. A source without either clock record
remains without a clock record; it requires an explicitly supplied zero time
for admission by the marching checker. When both clocks are present, their
values agree. The Fortran writer records zero in the metadata clock for
mode=init and omits the coupling time in that mode. Both records are
recognized by the first token of the comment body, after the `#` and any
white space. The `# grid`
line is taken from the target file, because a state describes the grid it is
written on and `load_IC` refuses a file whose grid field is not the run's
(the line is unchanged when the target is on the same grid). The other
header lines (schema, columns, restart_schema, reservoir, provenance) are
copied: they describe the composition and the origin, which the mapping
preserves unless `--reservoir` is given to change the composition on
purpose, and one `# mapped:` line records the mapping.

WHAT IS CHECKED BEFORE ANYTHING IS WRITTEN (finding B5): both source files
and the target carry finite, positive, strictly increasing radii; the two
source files have the same number of rows and the same radii to 1e-12
relative; the `# columns` lines carry the species the hydrogen-nucleus
count needs; the hydrogen-nucleus density is positive in every source row;
and every PHYSICAL target center (rows 3 to n-2) lies inside the source's
rows, ghost rows included. A violation is refused with exit status 2 and a
message; nothing is written.

THE FIRST PHYSICAL CELLS ARE MAPPED FROM PHYSICAL CELLS. The source's
lower ghost rows are the reservoir: boundary data, not cells of the flow (on
a molecular handoff a gas 150 K colder than cell 1, joined to it across the
base face rather than by a smooth profile), and `load_IC.f90` does not read
them at all. So a target physical center that lies between the base face and
the source's first physical center (the first cell of a refined base
block: 500 -> 1000 cells puts a center at 1.0000491 R_p, below the source's
first center 1.0000967 R_p) is inside the source's first cell and takes
that cell's values (its average over the volume that holds the target
center, a first-order reconstruction there); it is never interpolated
against the reservoir row across the face, which put 536 K into a cell whose
neighbors read 576 K and above. Every other physical target row is
interpolated between the two source rows that bracket it. At the top the
upper ghost rows are the free-outflow continuation of the flow (the
isothermal hydrostatic extrapolation `free_outflow_ghost` writes), not
another gas, so a physical center above the source's last center keeps
being interpolated against them, which is exact for an isothermal
stratification. A mapping onto the source's own centers holds no row and is
unchanged. The `# mapped:` line counts the rows that took cell 1's values.

The target GHOST rows are written from every source row, ghosts included
(the lower ones are not read by `load_IC`, which derives them from the
reservoir; the upper ones seed the free-outflow continuation). A target
ghost row may lie outside the source's range: it is extrapolated linearly in
ln r from the two nearest source rows, and the mapping line says so. That is
the only extrapolation the tool makes unless `--extrapolate-beyond` is given.

`--extrapolate-beyond <r/R_p>` EXTENDS the state above `r` instead of
interpolating it there, so that a solution on a 30 R_p domain can seed a run
whose domain reaches 45 or 60 R_p. Above `r` the state is not the source's;
it is the continuation of the source state at `r`:

    T(r') = T(r)                                   constant temperature
    rho(r') = rho(r) exp[-(phi(r') - phi(r))/(p/rho)(r)]   isothermal
                                                   hydrostatic stratification
    p(r') = p(r) x the same factor                 so p/rho, and with it T,
                                                   is the anchor's
    v(r') = v(r) [rho(r)/rho(r')] [r/r']^2         constant mass flux
    n_s(r')/n_H(r') = n_s(r)/n_H(r)                frozen composition

with phi = -GM/r' the spherical planetary potential and GM taken from the
source state itself, as the gravitational acceleration its own steady
momentum balance carries at the anchor,
`g = -(1/rho) dp/dr - v dv/dr` from one-sided differences of the source's
last interior rows, scaled outward as 1/r'^2. The density rule is the one
`states/Apply_BC.f90 free_outflow_ghost` writes into the outer ghosts, so
the seed and the boundary condition state the same stratification; the
velocity rule is the steady continuity equation, which the density rule does
not imply, so the two together are a seed and not a solution of the steady
equations. The volumetric heating and cooling columns are carried out at
constant rate per unit mass (they are diagnostics: `load_IC` reads r, v, p
and T from this file and the densities from the species file). `r` must lie
inside the source's rows, and rows at or below it are interpolated and
checked exactly as without the option. The `# mapped:` line records the
anchor, the derived GM, and how many rows were filled this way.

`--reservoir <El>/H <value>` MAKES THE STATE A SEED FOR ANOTHER
COMPOSITION. It may be given once per element -- `--reservoir He/H 2.13
--reservoir C/H 2.7780e-4` -- and every element it names is carried
independently. The columns of that element (He I, He II, He III, the
He 2^3S level and HeH+ for helium, the ionization stages El I, El II, El III
for one of the ten metals of `species_table`) are multiplied by
k = value / (the El/H of the source's `# reservoir` line) in every row,
ghosts included; every element the option does not name is left as it is,
so each cell's n_s/n_H is carried exactly as the mapping above carries it
and the ionization split of the element is untouched. The hydrogen-nucleus
count n_H of every row is held: HeH+ holds one hydrogen nucleus, so
multiplying it by k brings (k - 1) n(HeH+) hydrogen nuclei with it, and
those are taken out of the species holding only hydrogen (H I, H II, H2,
H2+, H3+), each multiplied by the one factor
g = 1 - (k - 1) n(HeH+)/(the hydrogen nuclei those species hold). Every row
then carries El/H = k x its source El/H for the element named and its
source El/H for every other, exactly and in whatever order the elements are
named. Left in, the added hydrogen moves each El/H of the row by
-(k - 1) n(HeH+)/n_H, which a state with HeH+/H 2e-6 at cell 1 (the
LHS 1140 b He/H 4e4 states) turns into 1.5e-6 for k = 1.75, past the
tolerance the loader holds He/H to. The `# reservoir` line of both output files then states the new
ratios, and the `# mapped:` line records each rescaling, its factor and the
measured El/H of the base rows and of the column.

`--uniform` (with `--reservoir`) sets the element to the named ratio in EVERY
row instead of multiplying the column by one factor: the factor of a row is
(value n_H - X)/S, S the nuclei of the element the rescaled columns hold and
X those of the element in the other columns, n_H held as above, so that the
row's El/H comes out at the value exactly. This is the seed of a run whose element
does not separate (helium with `He_diffusion` off, which load_IC refuses at
any He/H other than the input's in any row) made from a state that was
solved with separation.

One factor over the whole column is what `load_IC.f90` does with the
element on a restart. For HELIUM with `He_diffusion` on, the He/H of a
solved state is not the reservoir value but a profile of it, pinned to the
reservoir at the base rows (the two inner ghosts and cell 1, where the
diffusion operator holds a Dirichlet He/H) and falling outward. Multiplying
every row by the one factor sets those base rows to the new reservoir
exactly and leaves He/H(r)/He/H(base) -- the shape the diffusion and the
advection balance produced -- unchanged. For a METAL the loader does the
same thing itself, by the same rule and for the same reason: the whole
column is multiplied by (handoff El/H)/(El/H at cell 1), one factor for
every ionization stage (`load_IC.f90`, the "elements the handoff states"
loop). That renormalization is reached only by a file with no metadata
block, because the restart contract compares the `# reservoir` line first
and refuses a state whose El/H is not the run's; carrying the state here is
what lets a run at another reservoir load it at all.

THE PRESSURE IS KEPT, AND THE DENSITY AND THE TEMPERATURE FOLLOW IT. The
loader reads r, v, p and T from the hydrodynamic file and rebuilds the mass
density from the species file, and the run takes the temperature from the
pressure and the particle count, T = p/((n_tot + n_e) k_B)
(`EXHALE_main.f90`, the ordering comment of the RK3 step). Adding nuclei at
fixed pressure therefore lowers the temperature by the factor by which
(n_tot + n_e) rises, and both columns are written that way here so that the
file is one state and not a state whose density and temperature belong to
the composition it no longer carries:

    rho  += sum over the rescaled columns of (k - 1) x (the mass one
            particle of that column carries), the weights `calc_rho` uses:
            3.9715259 per free helium nucleus, 4.9715259 per HeH+, and
            amu_over_m_H x A_El per metal nucleus, A_El the standard atomic
            weight in u (`species_table` melem_A_u, melem_A); plus
            (g - 1) x the mass of the hydrogen-only species (1 per hydrogen
            nucleus)
    T    = T_src x n_src/(n_src + dn),  n_src = p/(k_B T_src) read off the
           source state, dn the particles and electrons the added nuclei
           bring (He I 1, He II 2, He III 3, HeH+ 2; a metal stage El^(k+)
           1 + k) and the hydrogen-only species give up (H I 1, H II 2,
           H2 1, H2+ 2, H3+ 2)

n_src is taken from the source's own p and T, so every species the file
carries is inside it, and k_B is the value the state's `# constants` line
states. The metal mass enters rho under the `eos_metals` policy, which is
on by default and is what every state this code writes today carries.

The rescaling of an element is refused when the source states no reservoir
(an archived state written before the metadata block: `load_IC` rescales
such a file itself, by its own rule), when the source's `# reservoir` line
does not name that element, when the species file carries no column of it,
when the value is not positive and finite, or when the base rows do not come
out at the new El/H within BASE_ROW_RATIO_TOL = 1e-6 relative, or when the
species holding only hydrogen do not hold the hydrogen a HeH+ carry has to
take from them. The base-row test catches a species carrying nuclei of two
elements that the one factor does not move: the oxygen-chemistry carriers
OH, H2O and CO, which this tool does not multiply, hold O and C. The tolerance is the consumer's:
`load_IC.f90` compares the loaded He/H with the input's within its
`heh_dev_tol` = 1e-6, and renormalizes every metal column the handoff states
by one factor formed at the base cell, so a metal arrives at the run's El/H
there whatever the mapper wrote. The factor here is new/old, the ratio of the
two `# reservoir` lines, so a base row that the solved source holds a part in
1e12 away from its own reservoir line (the converged state of a closure
iteration does) comes out the same part in 1e12 away from the new value,
which the loader accepts. The check only has to catch a gross failure, a
shared species that one factor cannot move.

HOW THE VALUES ARE MAPPED. The hydrodynamic columns are interpolated in
ln r: density, pressure and the heating/cooling rates in log10 (values at
or below 1e-290, the writer's zero placeholder, are kept as that
placeholder), the velocity and the temperature linearly. The species are
NOT interpolated as densities: each species is carried as its ratio to the
hydrogen-nucleus density of the cell, n_s / n_H, interpolated linearly in
ln r, and n_H at the new center is the mapped mass density divided by the
mapped mass per hydrogen nucleus (rho / n_H of the source, interpolated). A
ratio that is the same in every source cell (He/H, the element abundances)
is then the same in every mapped cell to round-off, which is what load_IC
checks (He/H to 1e-6), and the mass closure of the state holds to the
interpolation error of a nearly constant quantity. The interpolation is
exact where the two grids coincide and its error scales with the grid
difference, so a state mapped across a 4e-4 relative shift in the centers
(the 2026-09-10 grid change against a 2026-09-05 state) moves by less than
the state's own truncation error. It is not a conservative remap: column-
integrated quantities are not preserved to round-off.
"""
import os, sys
import numpy as np

TINY = 1e-290
NGHOST = 2
# The density column is the mass density in units of the hydrogen atom mass,
# rho/m_H (`# columns rho[mH/cm3]`), with m_H the value the code carries,
# parameters.f90:787.  Needed only by --extrapolate-beyond, which puts the
# pressure and the velocity columns into one momentum balance.
M_H = 1.67353284e-24
# Helium-4 atom mass (g), parameters.f90:795; the ratio is the weight
# `calc_rho` gives He I, He II, He III and the He 2^3S level, and HeH+ takes
# that weight plus one hydrogen atom (utilities.f90 calc_rho).
M_HE = 6.6464790722e-24
M_HE_OVER_M_H = M_HE/M_H
H_NUC = {'HI': 1, 'HII': 1, 'H2': 2, 'H2p': 2, 'H3p': 3, 'HeHp': 1, 'OH': 1, 'H2O': 2}
# The helium nuclei a species carries, and its weight in hydrogen masses.
# He 2^3S is a level of He I and is already inside the He I column, so it is
# rescaled but contributes no nucleus and no mass of its own.
HE_NUC = {'HeI': 1, 'HeII': 1, 'HeIII': 1, 'HeITR': 0, 'HeHp': 1}
HE_MASS = {'HeI': M_HE_OVER_M_H, 'HeII': M_HE_OVER_M_H, 'HeIII': M_HE_OVER_M_H,
           'HeITR': 0.0, 'HeHp': M_HE_OVER_M_H + 1.0}
# What one particle of a helium species contributes to n_tot + n_e: itself
# plus the electrons it has released (He II 1, He III 2, HeH+ 1). That sum
# is the one the temperature is taken against, T = p/((n_tot + n_e) k_B).
HE_PARTICLES = {'HeI': 1.0, 'HeII': 2.0, 'HeIII': 3.0, 'HeITR': 0.0,
                'HeHp': 2.0}
# The ten metal elements of species_table.f90 and their standard atomic
# weights in the unified atomic mass unit u (CIAAW conventional values,
# species_table melem_A_u).  The code's mass unit is the hydrogen ATOM, so a
# weight enters a mass sum as amu_over_m_H x A_El (species_table melem_A);
# the two differ by 0.78 per cent.
AMU = 1.66053906660e-24          # unified atomic mass unit (g), parameters.f90:798
AMU_OVER_M_H = AMU/M_H
MELEM_A_U = {'C': 12.011, 'O': 15.999, 'N': 14.007, 'Mg': 24.305,
             'Si': 28.085, 'Ca': 40.078, 'Na': 22.990, 'K': 39.098,
             'S': 32.06, 'Fe': 55.845}
# The ionization stage a column name states, as the number of electrons the
# species has released: El I is neutral, El II singly ionized, and so on.
ROMAN_STAGE = {'I': 0, 'II': 1, 'III': 2, 'IV': 3, 'V': 4}
# The metal nuclei the oxygen-chemistry carriers hold (species_table bsp rows
# 11-13).  They are NOT rescaled with the ionization stages -- one factor
# cannot set two elements at once -- but they are counted in El/H, so a state
# that carries them is refused by the base-row test rather than mis-scaled.
CARRIER_NUC = {'OH': {'O': 1}, 'H2O': {'O': 1}, 'CO': {'C': 1, 'O': 1}}
# Boltzmann constant, CODATA 2018, the value parameters.f90 carries; the
# state's own '# constants' line is used instead where it states one.
KB = 1.380649e-16
REQUIRED_SPECIES = ('HI', 'HII')
# The species that hold hydrogen nuclei and no nucleus of another element,
# with the mass of one particle in hydrogen masses (species_table bsp_mass:
# one per nucleus) and what it contributes to n_tot + n_e (itself plus the
# electron a molecular ion has released). When a helium carry multiplies
# HeH+, the hydrogen nuclei it brings with it are taken out of these, in
# proportion, so that the hydrogen-nucleus count of the cell is unchanged.
H_ONLY_MASS = {'HI': 1.0, 'HII': 1.0, 'H2': 2.0, 'H2p': 2.0, 'H3p': 3.0}
H_ONLY_PARTICLES = {'HI': 1.0, 'HII': 2.0, 'H2': 1.0, 'H2p': 2.0, 'H3p': 2.0}
# The relative departure of a base row's El/H from the value --reservoir
# names, above which the carry is refused. It is the consumer's tolerance:
# load_IC.f90 heh_dev_tol = 1.0d-6, the bound within which it accepts the
# loaded He/H. A metal needs no tighter bound, because load_IC renormalizes
# every handoff metal column by one factor formed at the base cell (the
# "elements the handoff states" loop). The check catches a gross failure: a
# species holding nuclei of two elements (OH, H2O, CO for O and C) that the
# one factor of the element does not move with it. HeH+ is not one: it is
# multiplied with helium and the hydrogen it holds is taken back out of the
# species holding only hydrogen, so the row's hydrogen count is unchanged.
BASE_ROW_RATIO_TOL = 1.0e-6


def refuse(msg):
    sys.stderr.write('map_state_to_grid: REFUSED: ' + msg + '\n')
    sys.exit(2)


def read(path):
    header, rows = [], []
    with open(path) as f:
        for line in f:
            if line.startswith('#'):
                header.append(line.rstrip('\n'))
            elif line.strip():
                rows.append([float(x) for x in line.split()])
    if not rows:
        refuse(f'{path}: no data rows')
    a = np.array(rows)
    return header, a


def columns_of(header, path):
    cols = [h.split()[2:] for h in header if h.startswith('# columns')]
    if not cols:
        refuse(f'{path}: no "# columns" header line')
    return cols[0]


def check_radii(r, what):
    if r.size < 2*NGHOST + 2:
        refuse(f'{what}: only {r.size} rows; two ghost rows at each end and at least two physical cells are needed')
    if not np.all(np.isfinite(r)) or not np.all(r > 0):
        refuse(f'{what}: the radii must be finite and positive')
    if not np.all(np.diff(r) > 0):
        refuse(f'{what}: the radii must increase strictly')


def interp_log(x_new, x_old, y):
    y = np.asarray(y, dtype=float)
    small = y <= TINY
    if small.all():
        return np.full(x_new.size, y[0])
    ly = np.log10(np.where(small, TINY, y))
    out = 10.0**np.interp(x_new, x_old, ly)
    if small.any():
        out[out <= 10.0*TINY] = y[small][0]
    return out


def map_column(lr_new, lr_old_phys, y_phys, log=False):
    """Interpolate y (given on every source row) onto every target center;
    targets below or above the source range (ghost rows only, checked by the
    caller) are extrapolated linearly (in the transformed variable) from the
    two nearest source rows."""
    if log:
        small = np.asarray(y_phys) <= TINY
        if small.all():
            return np.full(lr_new.size, y_phys[0])
        yt = np.log10(np.where(small, TINY, y_phys))
    else:
        yt = np.asarray(y_phys, dtype=float)
    out = np.interp(lr_new, lr_old_phys, yt)
    lo = lr_new < lr_old_phys[0]
    hi = lr_new > lr_old_phys[-1]
    if lo.any():
        s = (yt[1] - yt[0])/(lr_old_phys[1] - lr_old_phys[0])
        out[lo] = yt[0] + s*(lr_new[lo] - lr_old_phys[0])
    if hi.any():
        s = (yt[-1] - yt[-2])/(lr_old_phys[-1] - lr_old_phys[-2])
        out[hi] = yt[-1] + s*(lr_new[hi] - lr_old_phys[-1])
    if log:
        out = 10.0**out
        if small.any():
            out[out <= 10.0*TINY] = np.asarray(y_phys)[small][0]
    return out


def map_rows(lr_new, lr_old, y, held, first, log=False):
    """One column onto every target row by the rule of the module header
    (THE FIRST PHYSICAL CELLS ARE MAPPED FROM PHYSICAL CELLS): every row as
    map_column writes it, except the target physical rows `held` (a boolean
    mask: their centers lie between the base face and the source's first
    physical center), which take the value of the source's first physical
    row `first`, the cell whose volume holds them.  With no such row (every
    unrefined mapping) the result is map_column's, byte for byte."""
    out = map_column(lr_new, lr_old, y, log=log)
    out[held] = np.asarray(y, dtype=float)[first]
    return out


def gravity_at(r, rho_cgs, p, v, i):
    """The gravitational acceleration the source state carries at its row i,
    from its own steady momentum balance g = -(1/rho) dp/dr - v dv/dr with
    one-sided second-order differences taken INWARD, so that no ghost row --
    which is the source run's outer boundary condition and not its state --
    enters.  A steady solution satisfies this identically; a source that does
    not is refused below by the positivity test.

    r is the file's own radius column, in R_p, so the value returned is
    R_p times the acceleration in cgs; GM built from it as g r^2 divides by
    p/rho in cgs and gives the dimensionless exponent of the stratification,
    which is the only thing it is used for."""
    h1 = r[i] - r[i-1]
    h2 = r[i] - r[i-2]
    def back(y):
        # second-order backward difference on a non-uniform mesh
        return (y[i]*(h1 + h2)/(h1*h2) - y[i-1]*h2/(h1*(h2 - h1))
                + y[i-2]*h1/(h2*(h2 - h1)))
    return -back(p)/rho_cgs[i] - v[i]*back(v)


def hydrostatic_continuation(r_anchor, r, GM, cT2):
    """The isothermal hydrostatic density factor rho(r)/rho(r_anchor) of the
    spherical planetary potential phi = -GM/r, the same expression
    states/Apply_BC.f90 free_outflow_ghost writes into the outer ghosts. The
    radii and GM are in the units gravity_at returns, the isothermal sound
    speed cT2 = p/rho in cgs."""
    return np.exp(-(-GM/r + GM/r_anchor)/cT2)


def reservoir_map(header):
    """The elemental ratios the source state was solved at, from its
    '# reservoir' line ('# reservoir He/H <v> [<El>/H <v> ...]'), as
    {'He/H': v, 'C/H': v, ...}; None when the file carries no such line."""
    for h in header:
        if h.split()[:2] == ['#', 'reservoir']:
            toks = h.split()[2:]
            out = {}
            for i in range(0, len(toks) - 1, 2):
                try:
                    out[toks[i]] = float(toks[i+1])
                except ValueError:
                    pass
            return out
    return None


def reservoir_key_element(key):
    """The element symbol of a '<El>/H' reservoir key, or None when the key
    is not one of the elements this tool can carry."""
    if not key.endswith('/H'):
        return None
    sym = key[:-2]
    return sym if (sym == 'He' or sym in MELEM_A_U) else None


def reservoir_value(val, key):
    """The ratio of a '--reservoir <El>/H <value>' pair."""
    try:
        v = float(val)
    except ValueError:
        refuse(f'--reservoir {key}: "{val}" is not a nucleus ratio')
    if not (v > 0.0) or not np.isfinite(v):
        refuse(f'--reservoir {key} {val}: the ratio must be finite and positive')
    return v


def reservoir_line_at(header, new):
    """The source's '# reservoir' line with the ratios of `new` replaced and
    every other element left as it stands, written with the 17 significant
    digits that round trip a double."""
    for h in header:
        if h.split()[:2] == ['#', 'reservoir']:
            toks = h.split()[2:]
            for i in range(0, len(toks) - 1, 2):
                if toks[i] in new:
                    toks[i+1] = f'{new[toks[i]]:.16E}'
            return '# reservoir ' + ' '.join(toks)
    return ''


def boltzmann_of(header):
    """k_B as the state's '# constants' line states it, or the CODATA value
    when the file carries no such line."""
    for h in header:
        toks = h.split()
        if toks[:2] == ['#', 'constants'] and 'kB[erg/K]' in toks:
            try:
                return float(toks[toks.index('kB[erg/K]') + 1])
            except (ValueError, IndexError):
                return KB
    return KB


def metal_stage_of(name):
    """(element symbol, electrons released) of a metal ionization-stage
    column name such as 'CII', or None when the name is not one. The symbols
    are tried longest first so that 'CaII' is calcium and not carbon."""
    for sym in sorted(MELEM_A_U, key=len, reverse=True):
        if name.startswith(sym) and name[len(sym):] in ROMAN_STAGE:
            return sym, ROMAN_STAGE[name[len(sym):]]
    return None


def element_nuclei_in(name, el):
    """How many nuclei of element `el` one particle of species `name` holds.
    He 2^3S is a level of He I and is not counted again; HeH+ carries one
    helium and one hydrogen nucleus, and the oxygen-chemistry carriers hold
    the O and C nuclei of CARRIER_NUC, exactly as load_IC.f90 counts them."""
    if el == 'He':
        return HE_NUC.get(name, 0)
    stage = metal_stage_of(name)
    if stage is not None and stage[0] == el:
        return 1
    return CARRIER_NUC.get(name, {}).get(el, 0)


def element_stage_columns(el, scols):
    """The indices of the ionization-stage columns of element `el`: the ones
    the rescaling multiplies. A species holding nuclei of two elements at
    once (OH, H2O, CO) is not among them for the metals -- no single factor
    sets two element counts -- and for helium the whole HE_NUC set is taken,
    HeH+ included, the hydrogen it holds being given back by the hydrogen-only
    species (main, the carry of an element)."""
    if el == 'He':
        return [j for j, name in enumerate(scols) if name in HE_NUC]
    return [j for j, name in enumerate(scols)
            if (metal_stage_of(name) or (None,))[0] == el]


def element_mass_weight(name, el):
    """The mass one particle of the column carries, in hydrogen atoms, at the
    weights calc_rho uses."""
    if el == 'He':
        return HE_MASS[name]
    return AMU_OVER_M_H*MELEM_A_U[el]


def element_particle_weight(name, el):
    """What one particle of the column contributes to n_tot + n_e: itself
    plus the electrons it has released."""
    if el == 'He':
        return HE_PARTICLES[name]
    return 1.0 + metal_stage_of(name)[1]


def element_to_h(d, scols, el):
    """The element-to-hydrogen NUCLEUS ratio of every row of a species
    array, counted over every column that holds a nucleus of either."""
    nEl = np.zeros(d.shape[0])
    nH = np.zeros(d.shape[0])
    for j, name in enumerate(scols):
        k = element_nuclei_in(name, el)
        if k:
            nEl += k*d[:, j]
        if name in H_NUC:
            nH += H_NUC[name]*d[:, j]
    return nEl, nH


def shift_text(shift):
    """The center shift for the `# mapped:` line. Between grids of different
    cell counts there is no cell-by-cell shift, and the line says so instead
    of printing nan."""
    if shift is None or not np.isfinite(shift):
        return 'not defined (the target grid has a different cell count)'
    return f'{shift:.2e}'


def rewrite_coupling(header, tgt_path, src_path, shift, n_new, n_ghost_extrap,
                     ext_note='', grid_line='', reservoir_line='',
                     ghost0_shift=None):
    out = []
    for h in header:
        # The comment body's tokens, '#' removed first: '#t_phys[s] v',
        # '#  coupling: ...' and tab-separated records are the same records
        # as their single-space forms. load_IC.f90 (comment_field_is) reads
        # '#coupling:' and '#  coupling:' as the coupling record, so a
        # mapper that matched only '# coupling:' left the source's mode and
        # time in a file whose metadata clock it had reset.
        fields = h[1:].split() if h.startswith('#') else []
        if reservoir_line and h.split()[:2] == ['#', 'reservoir']:
            # The reservoir the state is a state OF. --reservoir has
            # carried the element onto another one, so the line states that
            # one; load_IC compares this field against the run's input and
            # refuses a state whose reservoir is not the run's.
            out.append(reservoir_line)
        elif grid_line and h.startswith('# grid '):
            # The state describes the grid it is WRITTEN on, not the one it
            # came from; load_IC refuses a file whose 'grid' field is not the
            # run's. The line is taken from the target file verbatim, so a
            # target written on the same grid leaves the header unchanged.
            out.append(grid_line)
        elif h.startswith('# rows'):
            out.append(f'# rows {n_new}: 2 ghost cells at each end; physical cells are rows 3 to {n_new-2}')
        elif fields[:1] == ['coupling:']:
            toks = fields[1:]
            # cert_reason= and cert_wind_r= are dropped with certified=: a
            # seed that kept the source's 'certified_in_wind' (or the radius
            # of that claim) beside its own 'certified=F' would state both
            # that it makes no claim and that it was certified.
            kept = [t for t in toks if not (t.startswith('mode=') or t.startswith('t_phys=')
                                            or t.startswith('certified=') or t.startswith('cert_reason=')
                                            or t.startswith('cert_wind_r='))]
            out.append('# coupling: mode=init t_phys=0 certified=F cert_reason=mapped_seed ' + ' '.join(kept))
            out.append('# mapped-from-coupling: ' + ' '.join(toks))
        elif fields[:1] == ['t_phys[s]']:
            # The clock of the state is the coupling line's: a mapped state
            # is a new initial state, so its '# t_phys[s]' line is 0 as well,
            # the value the code writes for every mode=init state (load_IC.f90,
            # the clock of the restart metadata block: t_phys only in
            # mode=phys, else 0).
            # Copied verbatim, a source reached at t > 0 would state two
            # clocks that disagree, and marching_acceptance.py, which
            # march_case.py uses to admit a seed, refuses such a file. The
            # source's clock is kept as provenance.
            out.append('# t_phys[s] ' + f'{0.0:.16E}')
            out.append('# mapped-from-t_phys[s] ' + ' '.join(fields[1:]))
        else:
            out.append(h)
    out.append(f'# mapped: onto the cell centers of {os.path.abspath(tgt_path)} from {os.path.abspath(src_path)} '
               f'by map_state_to_grid.py; largest relative center shift of the physical cells '
               f'{shift_text(shift)}; relative shift of the ghost-0 center '
               f'{shift_text(ghost0_shift)}; '
               f'{n_ghost_extrap} ghost row(s) extrapolated linearly in ln r; an initialization seed, not a continuation'
               + ext_note)
    return out


# ---------------------------------------------------------------------------
# WHICH GENERATION A STATE IS READ FROM (D8, 2026-09-18)
# ---------------------------------------------------------------------------
# A directory that publishes its states carries `state_index.json` beside
# them and one immutable directory for each of them under `states/`.  A
# reader resolves that index ONCE and takes BOTH halves from the one
# generation it names; it never searches for each half on its own, which is
# how a product of one generation came to be mapped beside the seed of
# another.
#
# Where no index governs the directory the pair is read as it stands, and
# both halves must carry the SAME suffix: `Hydro_ioniz.txt` with
# `Ion_species.txt`, or `Hydro_ioniz_IC.txt` with `Ion_species_IC.txt`, never
# one of each.
#
# EXHALE_STATE_GENERATION names an older generation explicitly; the source
# line then says it was named rather than resolved.
INDEX_NAME = 'state_index.json'
PAIR = ('Hydro_ioniz', 'Ion_species')


def resolve_state_source(src):
    """(directory, suffix, what it is) for the state this run is to read."""
    import json
    src = os.path.abspath(src)
    manifest = os.path.join(src, 'manifest.json')
    if os.path.isfile(manifest):
        with open(manifest) as fh:
            m = json.load(fh)
        if not m.get('storage_complete'):
            refuse('%s is not a complete generation: %s'
                   % (src, '; '.join((m.get('storage_checks') or {})
                                     .get('refusals', []))))
        return src, '.txt', ('generation %s, named directly'
                             % m.get('generation_id'))
    owner = None
    for candidate in (src, os.path.dirname(src)):
        if os.path.isfile(os.path.join(candidate, INDEX_NAME)):
            owner = candidate
            break
    if owner is None:
        for name in PAIR:
            if not os.path.isfile(os.path.join(src, name + '.txt')):
                break
        else:
            return src, '.txt', '%s, which publishes no state index' % src
        for name in PAIR:
            if not os.path.isfile(os.path.join(src, name + '_IC.txt')):
                refuse('%s carries neither half of one generation: the '
                       '`%s` of one generation beside the `%s` of another is '
                       'not a state' % (src, PAIR[0], PAIR[1]))
        return src, '_IC.txt', ('%s, which publishes no state index; the '
                                'loaded (`_IC`) pair' % src)
    with open(os.path.join(owner, INDEX_NAME)) as fh:
        index = json.load(fh)
    wanted = os.environ.get('EXHALE_STATE_GENERATION')
    named = wanted is not None
    if not named:
        wanted = index.get('latest_complete')
    if wanted is None:
        refuse('%s has a state index whose latest_complete is null: it has '
               'published no complete state' % owner)
    entry = None
    for g in index.get('generations', []):
        if g.get('generation_id') == wanted:
            entry = g
    if entry is None:
        refuse('%s names no generation %s'
               % (os.path.join(owner, INDEX_NAME), wanted))
    if not entry.get('storage_complete'):
        refuse('generation %s of %s is not complete; a reader may not take a '
               'state from it' % (wanted, owner))
    gdir = os.path.join(owner, entry.get('path') or os.path.join('states',
                                                                 wanted))
    for name in PAIR:
        if not os.path.isfile(os.path.join(gdir, name + '.txt')):
            refuse('generation %s of %s carries no %s.txt'
                   % (wanted, owner, name))
    return gdir, '.txt', ('generation %s, %s of %s'
                  % (wanted, 'NAMED by EXHALE_STATE_GENERATION' if named
                     else 'the latest_complete', os.path.join(owner,
                                                              INDEX_NAME)))


def main():
    argv = sys.argv[1:]
    args, as_ic, r_ext, res_new, uniform = [], False, None, {}, False
    k = 0
    while k < len(argv):
        a = argv[k]
        if a == '--ic':
            as_ic = True
        elif a == '--uniform':
            uniform = True
        elif a == '--reservoir':
            if k + 2 >= len(argv):
                refuse('--reservoir needs an element ratio and a value, '
                       'e.g. --reservoir He/H 2.13')
            key, val = argv[k+1], argv[k+2]
            k += 2
            if reservoir_key_element(key) is None:
                refuse(f'--reservoir {key}: the ratio must be written <El>/H with '
                       'El helium or one of the ten metals of species_table '
                       '(' + ' '.join(MELEM_A_U) + ')')
            if key in res_new:
                refuse(f'--reservoir {key}: given twice')
            res_new[key] = reservoir_value(val, key)
        elif a.startswith('--extrapolate-beyond'):
            val = a.split('=', 1)[1] if '=' in a else (argv[k+1] if k+1 < len(argv) else '')
            if '=' not in a:
                k += 1
            try:
                r_ext = float(val)
            except ValueError:
                refuse('--extrapolate-beyond needs a radius in R_p')
        elif a.startswith('--'):
            sys.exit(__doc__)
        else:
            args.append(a)
        k += 1
    if uniform and not res_new:
        refuse('--uniform sets the ratio a --reservoir names; give --reservoir <El>/H <value>')
    if len(args) != 3:
        sys.exit(__doc__)
    src, tgt, out = args

    src, src_suffix, src_note = resolve_state_source(src)
    print('source: %s' % src_note)

    def src_file(n):
        return os.path.join(src, n + src_suffix)

    # ---- read and validate ----
    hdr_t, t = read(tgt)
    r_new = t[:, 0]
    check_radii(r_new, f'target {tgt}')
    hdr_h, a = read(src_file('Hydro_ioniz'))
    hdr_s, c = read(src_file('Ion_species'))
    r_h, r_s = a[:, 0], c[:, 0]
    check_radii(r_h, f'source {src_file("Hydro_ioniz")}')
    check_radii(r_s, f'source {src_file("Ion_species")}')
    if r_h.size != r_s.size:
        refuse(f'the two source files have {r_h.size} and {r_s.size} rows')
    if np.max(np.abs(r_h - r_s)/r_h) > 1e-12:
        refuse('the two source files do not carry the same radii (largest relative difference '
               f'{np.max(np.abs(r_h - r_s)/r_h):.2e}); they are not one state')
    cols = columns_of(hdr_h, src_file('Hydro_ioniz'))
    scols = columns_of(hdr_s, src_file('Ion_species'))
    if cols[0] != 'r[Rp]' or scols[0] != 'r[Rp]':
        refuse('the first column of both source files must be r[Rp]')
    for name in REQUIRED_SPECIES:
        if name not in scols:
            refuse(f'the species file carries no {name} column')
    if len(cols) != a.shape[1] or len(scols) != c.shape[1]:
        refuse('a source file has a different number of columns from its "# columns" line')
    nH_old = np.zeros(c.shape[0])
    for j, name in enumerate(scols):
        if name in H_NUC:
            nH_old += H_NUC[name]*c[:, j]
    if not np.all(nH_old > 0):
        refuse('the hydrogen-nucleus density is not positive in every source row')
    # support: every source row, ghosts included
    ph_old = slice(0, r_h.size)
    ph_new = slice(NGHOST, r_new.size - NGHOST)
    lr_old = np.log(r_h)
    lr_new = np.log(r_new)
    if r_ext is None:
        if r_new[ph_new][0] < r_h[0]*(1 - 1e-12) or r_new[ph_new][-1] > r_h[-1]*(1 + 1e-12):
            refuse(f'the target physical cells span {r_new[ph_new][0]:.6f} to {r_new[ph_new][-1]:.6f} but the source '
                   f'rows only {r_h[0]:.6f} to {r_h[-1]:.6f}: no physical extension is implemented')
    else:
        if not (r_h[0]*(1 + 1e-12) < r_ext <= r_h[-1]*(1 + 1e-12)):
            refuse(f'--extrapolate-beyond {r_ext:.6f} is not inside the source rows '
                   f'{r_h[0]:.6f} to {r_h[-1]:.6f}: the anchor of the continuation must be a state the source carries')
        inside = r_new[ph_new][r_new[ph_new] <= r_ext*(1 + 1e-12)]
        if inside.size and inside[0] < r_h[0]*(1 - 1e-12):
            refuse(f'the target physical cells begin at {inside[0]:.6f} but the source rows only at {r_h[0]:.6f}: '
                   f'--extrapolate-beyond extends the state outward, never inward')
    n_ghost_extrap = int(np.sum(lr_new < lr_old[0]) + np.sum(lr_new > lr_old[-1]))
    if r_new.size == r_h.size:
        shift = float(np.max(np.abs(r_new[ph_new] - r_h[ph_new])/r_new[ph_new]))
        # The ghost-0 row (j = 0, the face-adjacent lower ghost) is the
        # source's own row only where its center is the source's; load_IC
        # reads this shift before it trusts the ghost-0 composition
        # ("Restart composition: loaded").
        ghost0_shift = float(abs(r_new[NGHOST - 1] - r_h[NGHOST - 1])/r_new[NGHOST - 1])
    else:
        shift = float('nan')
        ghost0_shift = float('nan')

    # The target physical rows whose centers lie below the source's first
    # physical center, i.e. between the base face and that center (the rule
    # of the module header): they take the first physical cell's values.
    held = np.zeros(r_new.size, dtype=bool)
    held[NGHOST:r_new.size - NGHOST] = r_new[NGHOST:r_new.size - NGHOST] < r_h[NGHOST]
    n_held = int(np.sum(held))

    # ---- hydro ----
    b = np.empty((r_new.size, a.shape[1])); b[:, 0] = r_new
    for j in range(1, a.shape[1]):
        lin = cols[j].startswith('v[') or cols[j].startswith('T[')
        b[:, j] = map_rows(lr_new, lr_old, a[ph_old, j], held, NGHOST,
                           log=not lin)
    rho_new = b[:, 1]
    # ---- species as ratios to the hydrogen nuclei ----
    mu_old = a[ph_old, 1]/nH_old[ph_old]
    nH_new = rho_new/map_rows(lr_new, lr_old, mu_old, held, NGHOST)
    d = np.empty((r_new.size, c.shape[1])); d[:, 0] = r_new
    for j in range(1, c.shape[1]):
        col = c[ph_old, j]
        if (col <= TINY).all():
            d[:, j] = col[0]
        else:
            d[:, j] = map_rows(lr_new, lr_old, col/nH_old[ph_old], held,
                               NGHOST)*nH_new

    # ---- the state above the anchor, when the target reaches past the source --
    ext_note = ''
    if r_ext is not None:
        ext = r_new > r_ext*(1 + 1e-12)
        n_ghost_extrap = int(np.sum(lr_new < lr_old[0]) + np.sum((lr_new > lr_old[-1]) & ~ext))
        def col_index(pred, what):
            hit = [j for j in range(len(cols)) if pred(cols[j])]
            if len(hit) != 1:
                refuse(f'the source names {len(hit)} columns that are the {what}: '
                       f'--extrapolate-beyond cannot be applied to it')
            return hit[0]
        j_rho = col_index(lambda c: c.startswith('rho'), 'mass density')
        j_v = col_index(lambda c: c.startswith('v['), 'velocity')
        j_p = col_index(lambda c: c.startswith('p['), 'pressure')
        j_T = col_index(lambda c: c.startswith('T['), 'temperature')
        lr_a = np.array([np.log(r_ext)])

        def at_anchor(y, log=True):
            return float(map_column(lr_a, lr_old, y, log=log)[0])
        rho_a = at_anchor(a[ph_old, j_rho])
        p_a = at_anchor(a[ph_old, j_p])
        v_a = at_anchor(a[ph_old, j_v], log=False)
        T_a = at_anchor(a[ph_old, j_T], log=False)
        # The gravity of the source's own steady momentum balance, at its last
        # row at or below the anchor; the two rows below it must be interior.
        ia = int(np.searchsorted(r_h, r_ext*(1 + 1e-12)) - 1)
        if ia < 2:
            refuse('--extrapolate-beyond: the anchor is within two rows of the '
                   'bottom of the source, so its gravity cannot be measured')
        gR = gravity_at(r_h, a[:, j_rho]*M_H, a[:, j_p], a[:, j_v], ia)
        if not (gR > 0.0):
            refuse(f'--extrapolate-beyond: the source carries an outward net force at r = {r_h[ia]:.4f} '
                   f'(g = {gR:.3e} in R_p units), so it states no stratification to continue')
        GMr = gR*r_h[ia]**2
        cT2_a = p_a/(rho_a*M_H)
        fac = hydrostatic_continuation(r_ext, r_new[ext], GMr, cT2_a)
        b[ext, j_rho] = rho_a*fac
        b[ext, j_p] = p_a*fac
        b[ext, j_T] = T_a
        b[ext, j_v] = v_a/fac*(r_ext/r_new[ext])**2
        for j in range(1, a.shape[1]):
            if j not in (j_rho, j_v, j_p, j_T):
                b[ext, j] = at_anchor(a[ph_old, j])*fac
        mu_a = at_anchor(a[ph_old, j_rho]/nH_old[ph_old], log=False)
        nH_ext = b[ext, j_rho]/mu_a
        for j in range(1, c.shape[1]):
            col = c[ph_old, j]
            if not (col <= TINY).all():
                d[ext, j] = at_anchor(col/nH_old[ph_old], log=False)*nH_ext
        ext_note = (f'; {int(np.sum(ext))} row(s) above r = {r_ext:.6f} R_p are NOT the source state but its '
                    f'continuation: constant T, isothermal hydrostatic rho and p under GM/R_p = {GMr:.6e} '
                    f'(cm/s)^2 R_p measured from the source momentum balance at r = {r_h[ia]:.6f}, '
                    f'constant mass flux v, frozen composition')

    # ---- the elements carried onto another reservoir -----------------------
    res_note, res_h, res_s = '', '', ''
    if res_new:
        res_file_h = reservoir_map(hdr_h)
        res_file_s = reservoir_map(hdr_s)
        if res_file_h is None or res_file_s is None:
            refuse('--reservoir: the source states no "# reservoir" line, so the '
                   'composition it was solved at is not recorded and no factor can be formed '
                   '(an archived state written before the metadata block: load_IC rescales '
                   'such a file itself)')
        # The mass density the state would be written with: the nuclei the
        # rescaling adds, at the weights calc_rho gives them.
        rho_cols = [j for j in range(len(cols)) if cols[j].startswith('rho')]
        if len(rho_cols) != 1:
            refuse(f'--reservoir: the source names {len(rho_cols)} columns that are the '
                   'mass density, so the added mass cannot be put back into it')
        j_T_r = [j for j in range(len(cols)) if cols[j].startswith('T[')]
        j_p_r = [j for j in range(len(cols)) if cols[j].startswith('p[')]
        if len(j_T_r) != 1 or len(j_p_r) != 1:
            refuse('--reservoir: the source does not name exactly one pressure and one '
                   'temperature column, so the state it becomes cannot be written')
        kb = boltzmann_of(hdr_h)
        # The particle count the pressure and the temperature of the source
        # stand for, read off the state itself so that every species the file
        # carries, metals included, is in it.
        T_src = b[:, j_T_r[0]].copy()
        if not np.all(T_src > 0.0):
            refuse('--reservoir: the source temperature is not positive in every row')
        n_src = b[:, j_p_r[0]]/(kb*T_src)
        d_rho = np.zeros(r_new.size)
        d_part = np.zeros(r_new.size)
        carried = {}
        for key, val in res_new.items():
            el = reservoir_key_element(key)
            if key not in res_file_h or key not in res_file_s:
                refuse(f'--reservoir {key}: the source "# reservoir" line does not name '
                       f'{key}, so the ratio the state was solved at is not recorded and '
                       'no factor can be formed')
            old = res_file_h[key]
            if not (old > 0.0):
                refuse(f'--reservoir {key}: the source reservoir is {old:.6E}, not positive')
            if abs(res_file_s[key] - old) > 1e-12*old:
                refuse(f'--reservoir {key}: the two source files state different reservoirs '
                       f'({old:.16E} and {res_file_s[key]:.16E}); they are not one state')
            el_cols = element_stage_columns(el, scols)
            if not el_cols:
                refuse(f'--reservoir {key}: the species file carries no {el} column')
            # The rescaled columns hold S nuclei of the element and Hs
            # hydrogen nuclei (HeH+ holds one of each; the metal stages hold
            # none), the other columns X nuclei of the element and nH0
            # hydrogen nuclei in all.
            nEl0, nH0 = element_to_h(d, scols, el)
            S = sum(element_nuclei_in(scols[j], el)*d[:, j] for j in el_cols)
            Hs = sum(H_NUC.get(scols[j], 0)*d[:, j] for j in el_cols)
            if uniform:
                # The factor of each row that puts its El/H at the value,
                # the hydrogen-nucleus count of the row held (below):
                # (f S + X)/nH0 = value.
                if not np.all(S > 0.0):
                    refuse(f'--uniform {key}: a row cannot reach the value by its {el} columns')
                fac = (val*nH0 - (nEl0 - S))/S
                if not np.all(fac > 0.0):
                    refuse(f'--uniform {key}: the other {el} carriers already exceed '
                           f'the value in some row')
            else:
                fac = val/old
            for j in el_cols:
                d_rho += element_mass_weight(scols[j], el)*d[:, j]*(fac - 1.0)
                d_part += element_particle_weight(scols[j], el)*d[:, j]*(fac - 1.0)
                d[:, j] *= fac
            # THE HYDROGEN-NUCLEUS COUNT OF EVERY ROW IS HELD. Multiplying
            # HeH+ by the helium factor brings (fac - 1) Hs hydrogen nuclei
            # with it; left in, they raise n_H of the row by that much and
            # move every El/H of the row, He/H itself and each metal the call
            # does not touch, by -(fac - 1) Hs/n_H (MEASURED on the LHS 1140 b
            # He/H 3.997e4 state: HeH+/H 2.02e-6 at cell 1, so a carry to
            # 6.99e4 put C/H 1.52e-6 and to 1e5 3.04e-6 off the value asked
            # for). The added hydrogen is a bookkeeping artifact of the one
            # factor, not hydrogen the new composition holds, so it is taken
            # out of the species that hold only hydrogen, in proportion to
            # their hydrogen nuclei, which keeps their ionization and
            # molecular split. Every row then has El/H = fac x its source El/H
            # exactly for the element carried and its source El/H for every
            # other, whatever the order the elements are carried in.
            if np.any(Hs > 0.0):
                h_cols = [j for j, name in enumerate(scols) if name in H_ONLY_MASS]
                P = sum(H_NUC[scols[j]]*d[:, j] for j in h_cols) if h_cols else 0.0*nH0
                dH = (fac - 1.0)*Hs
                g = 1.0 - dH/np.where(P > 0.0, P, 1.0)
                if not np.all((P > 0.0) | (dH == 0.0)) or not np.all(g > 0.0):
                    refuse(f'--reservoir {key}: the {el} species holding hydrogen nuclei '
                           'cannot be multiplied by the factor while the hydrogen-nucleus '
                           'count of the row is held: the species holding hydrogen alone '
                           'do not carry the hydrogen it would take')
                for j in h_cols:
                    name = scols[j]
                    d_rho += H_ONLY_MASS[name]*d[:, j]*(g - 1.0)
                    d_part += H_ONLY_PARTICLES[name]*d[:, j]*(g - 1.0)
                    d[:, j] *= g
            carried[key] = (el, old, val, fac)
        b[:, rho_cols[0]] = b[:, rho_cols[0]] + d_rho
        # The pressure is held and the temperature follows the particle count,
        # which is the relation the run itself carries; writing it here leaves
        # the file one state rather than a state whose T column belongs to the
        # composition it no longer has.
        if not np.all(n_src + d_part > 0.0):
            refuse('--reservoir: the rescaled particle count is not positive in every row')
        b[:, j_T_r[0]] = T_src*n_src/(n_src + d_part)
        # The base rows come out at the new ratio within BASE_ROW_RATIO_TOL,
        # or the state carries a species holding nuclei of two elements at
        # once and one factor cannot set both counts. For helium the base
        # rows are the two inner ghosts and cell 1, where the element-
        # diffusion operator holds its Dirichlet He/H; for a metal it is
        # cell 1, the row load_IC.f90 forms its own renormalization factor at.
        notes = []
        for key, (el, old, val, fac) in carried.items():
            nEl, nH = element_to_h(d, scols, el)
            q = nEl/np.where(nH > 0.0, nH, 1.0)
            if el == 'He':
                base, where = q[:NGHOST + 1], 'base rows'
            else:
                base, where = q[NGHOST:NGHOST + 1], 'first physical cell'
            dev = float(np.max(np.abs(base - val)))/val
            if dev > BASE_ROW_RATIO_TOL:
                refuse(f'--reservoir {key}: the {where} come out at {key} {base.min():.6E} '
                       f'to {base.max():.6E} instead of {val:.6E} (relative departure '
                       f'{dev:.2E}, above the tolerance {BASE_ROW_RATIO_TOL:.0E}, which is '
                       'heh_dev_tol of load_IC.f90, the bound within which the run accepts '
                       'the loaded He/H). A state carrying a species with nuclei of two metal '
                       'elements, or of a metal and hydrogen, is the case in point: OH and H2O '
                       'hold oxygen and CO oxygen and carbon, and they are not multiplied with '
                       'the ionization stages, so multiplying the stages alone does not move the '
                       'element count by the factor asked for')
            phys = q[NGHOST:r_new.size - NGHOST]
            if uniform:
                notes.append(f'the {el} was set to {key} {val:.6E} in every row (--uniform: '
                             f'a factor of each row, {np.min(fac):.6E} to {np.max(fac):.6E}; '
                             f'initialization choice for a run whose {el} does not separate), '
                             f'{key} of the physical cells {phys.min():.6E} to {phys.max():.6E}')
            else:
                notes.append(f'the {el} was carried from the reservoir {key} {old:.6E} to '
                             f'{val:.6E} by one factor {fac:.16E} in every row (initialization '
                             f'choice: the column keeps its shape and its base rows take the new '
                             f'reservoir), {key} of the physical cells {phys.min():.6E} to '
                             f'{phys.max():.6E}, {where} {base.max():.6E}')
        res_note = ('; ' + '; '.join(notes)
                    + f'; the pressure is unchanged and the temperature follows the particle '
                      f'count, T {T_src[NGHOST]:.6E} -> {b[NGHOST, j_T_r[0]]:.6E} K at the '
                      f'first physical cell')
        res_h = reservoir_line_at(hdr_h, res_new)
        res_s = reservoir_line_at(hdr_s, res_new)

    held_note = ''
    if n_held:
        held_note = (f'; {n_held} physical row(s) between the base face and the first '
                     f'physical center of the source take that cell\'s values (physical '
                     f'cells are mapped from physical cells, never against the reservoir '
                     f'ghost rows)')

    tgt_grid_line = ''
    for h in hdr_t:
        if h.startswith('# grid '):
            tgt_grid_line = h

    # A mapped grid or changed reservoir is a new state. A sidecar from an
    # earlier state in the destination would be an invalid exact restart.
    stale_conserved = os.path.join(
        out, 'conserved_state_IC.txt' if as_ic else 'conserved_state.txt')
    if os.path.lexists(stale_conserved):
        refuse(f'{stale_conserved} already exists: mapping cannot retain an exact '
               'checkpoint for a changed state; choose a fresh output directory')
    os.makedirs(out, exist_ok=True)
    for n, hdr, arr, p, res in (('Hydro_ioniz', hdr_h, b, src_file('Hydro_ioniz'), res_h),
                                ('Ion_species', hdr_s, d, src_file('Ion_species'), res_s)):
        hdr = rewrite_coupling(hdr, tgt, p, shift, r_new.size, n_ghost_extrap,
                               held_note + ext_note + res_note, tgt_grid_line, res,
                               ghost0_shift=ghost0_shift)
        dst = os.path.join(out, n + ('_IC' if as_ic else '') + '.txt')
        with open(dst, 'w') as f:
            f.write('\n'.join(hdr) + '\n')
            for row in arr:
                f.write(' '.join(f'{x:24.16E}' for x in row) + '\n')
        print('wrote', dst, arr.shape)


if __name__ == '__main__':
    main()
