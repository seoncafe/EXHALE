#!/usr/bin/env python3
"""Elemental-flux closure between the photochemical lower atmosphere and the
EXHALE escape wind.

The wind route defaults to physical marching with a K=3 profile-band check.
The explicitly selected jfnk route retains the stationary solver. A stationary
certificate is a diagnostic of a marching state, not its acceptance.

The physics.  The two models are joined at the microbar match, and the
handoff is one-way in each direction: the chemistry is told an elemental
flux through its upper boundary, and the wind, given the resulting profile
as its base state, carries an elemental flux of its own.  The solution is
the fixed point at which those agree,

    Phi_El = F_El(Phi_El),      El = H, He,

with

    F_He(r_f) = 4 pi r_f^2 ( rho_f v_f X_upwind + J_f )   [g/s]
    F_H (r_f) = 4 pi r_f^2 ( rho_f v_f (1 - X)   - J_f )  [g/s]

measured face by face by `write_element_flux_profile`
(`binary_element_diffusion.f90`) and reduced to one median and one relative
spread per element over a radial window (design section 3.4).  Nothing in a
Picard iteration of two independent solves keeps them from chasing each
other, so the update is under-relaxed,

    Phi^(k+1) = Phi^(k) + omega ( F^(k) - Phi^(k) ),

with `omega = 0.5` halved (floor 0.125) on any iteration whose residual
failed to fall.  The convergence test reads the *undamped* residual
`eps = |F - Phi| / |F|`, so a small `omega` cannot buy a false
convergence.  Both H and He are iterated here; design section 6.1 held He at
zero, and that is superseded.

Which window supplies the number is a physical question, not a detail.  The
overlap window -- from the first face at which the face mass flux of the
state is constant up to the profile top -- is what the closure is defined
on, but on LHS 1140 b it is only ~0.01 R_p thick.  [The spreads once
quoted here for it (60%-700%, 4.7e9 g/s at 1.010 R_p against 2.9e7 g/s in
the far field, and 7% for the steady window) were measured when
element_flux_profile.txt carried the face mean of the cell-centred rho and
v, which carries the collocated odd-even velocity mode of the base.  The
file now carries the Riemann face mass flux, and on a stationary state that
flux is constant to 1e-8 through the whole column (MEASURED 2026-09-24 on
the certified LHS 1140 b kzz1e9 states).  On the energy-coupled He/H 2.09
lower-profile reference the overlap window is 1.00058-1.01892 R_p, 82
faces, with spreads 3.8e-9 (H) and 3.1e-9 (He) (MEASURED 2026-10-04,
update log stage 3 section 84).]  This driver
on its explicitly selected stationary route reads the overlap window first and falls back on the steady one
when the overlap is unmeasurable or its spread exceeds the tolerance,
recording in the iteration log which window supplied the number and why.
The substitution is never silent.  Section 6.2's honesty rule stands: a
residual smaller than the spread of the window it was measured on is not a
converged closure, and is reported UNRESOLVED rather than converged.

Energy coupling (configuration key `energy_coupling`, default false).  The
wind conducts heat into the column through its base face, and on a cold
column that heat changes the matching-level temperature the wind is built
on (update log stage 3, section 75: about 1e-3 percent-angstrom of He 10830
EW per kelvin of it).  With the key on, the closure carries a third
variable, the conductive flux F_cond [erg cm^-2 s^-1] the column is solved
under (`photochem_to_lower_profile.py --conducted-heat-flux`): each wind
solve writes the flux it conducts into the lower atmosphere
(`base_conductive_flux_cgs` of EXHALE_resolved.out, positive into the
column), and the next iteration's column takes the damped value

    F^(k+1) = F^(k) + omega_E ( F_meas^(k) - F^(k) ),

omega_E = `energy_coupling_omega` (default 0.5).  The history gains the
columns F_cond_trial, F_cond_meas and T_match (the profile's temperature at
the match), and convergence then also requires
|T_match(k) - T_match(k-1)| < `T_match_tol` [K] (default 6 K: the numerical
EW target 0.0058 percent-angstrom over the measured sensitivity, section
75) and the undamped conducted-flux residual
|F_cond_meas - F_cond_trial| / |F_cond_meas| <= `tol`, the tolerance of the
elemental fluxes (`conducted_flux_residual`): the flux the column was
solved under must be the flux the wind returns, which the T_match test
alone does not measure.  The first trial F_cond is
`--fcond0`, or, when that is not given, the `base_conductive_flux_cgs` of
the seed's run directory.  With the key off nothing here changes: no flux is
passed, the history keeps its fifteen columns.

Species fluxes of hydrogen
(md/AN_overlap_structural_design_20261008.md).  The matching surface is the
wind's base face and the chemistry column's top face; where the wind
transports H2 against a handoff partition it writes the H2 flux through that
face (`base_face_H2_flux_cgs` of EXHALE_resolved.out, the advective inflow of
the ghost partition plus the eddy and molecular flux against it).  The
closure carries a fourth variable, Phi_H2 [g/s of the hydrogen nuclei H2
carries through the surface], handed to the chemistry as
`--trial-flux-H2`, so that its top takes the H2 flux and the atomic H flux
(Phi_H - Phi_H2, an inflow where negative) separately, with the damped
update of the other variables and the residual
eps_H2 = |F_H2,meas - Phi_H2|/max(|F_H2,meas|, |F_H,meas|) held to `tol`.
The scale is the H2 flux itself: through the open base face H2 rises and
atomic H sinks with fluxes up to 250 times the net hydrogen flux (LHS 1140 b,
He/H 1e4: 1.27e6 against 6.5e3 g/s, 2026-10-28), so a residual on the net
flux could not reach `tol`; the net flux is the scale only where it is the
larger.  The first
Phi_H2 is `--phi0-H2`, or Phi_H (all hydrogen on H2) when not given.  A
wind that writes no H2 face flux leaves Phi_H2 = Phi_H.  The history gains
the columns trial_F_H2 meas_F_H2 eps_H2.

The overlap window: with the chemistry column's top at the matching level
(the adapter's convention) the profile reaches no radius above the wind's
base, the overlap window is empty by construction, and the flux is taken
from the steady window r >= r_esc, where the elemental flux of a stationary
state is the flux through the surface.

Usage
-----
    python3 element_flux_closure.py <case_dir> --phi0-H <g/s> [--phi0-He <g/s>]
        [--phi0-H2 <g/s>] [--omega 0.5] [--tol 0.05] [--kmax 8]
        [--seed <dir>] [--config <file>] [--fcond0 <erg/cm2/s>] [--resume]
        [--dry-run]

`--dry-run <case_dir>` exercises only the reading and measurement path
against an existing EXHALE run directory; nothing is executed.
`--print-config-template` writes a commented configuration to stdout.

The configuration holds the fixed part of both command lines -- the planet
constants, the SED, the mechanism, the executable -- so that none of it is
spelled out inside this file.  Only the iteration-dependent options
(`--trial-flux-H`, `--trial-flux-He`, `--iteration`) are supplied here.
Its `python` key is optional: left out, the chemistry runs in the
interpreter this driver is running under, which is expected to be the one
Photochem is installed into (`README_photochem.md`).  Set it to reproduce a
result made on some other build, and the narrative records which of the two
supplied the interpreter.
"""

import argparse
import math
import json
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lower_profile_schema as sch                       # noqa: E402

# --------------------------------------------------------------------------
# The interpreter that runs the chemistry
# --------------------------------------------------------------------------

# Photochem is a compiled extension with a dependency set of its own, so the
# chemistry step is run as a separate process.  By default it is run by the
# interpreter running this driver, which is the one Photochem is installed
# into (README_photochem.md).  A configuration that names "python"
# explicitly still wins, which is what keeps every stored closure.json --
# each of which carries an absolute interpreter path -- reproducing on the
# interpreter it was run on.


# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------

CONFIG_TEMPLATE = r"""{
  "comment": "Fixed part of both command lines for one planet. Everything the closure does not vary between iterations lives here (design section 6.4).",

  "python_comment": "Optional. Omitted, the chemistry runs in the interpreter this driver runs under, which is expected to be the one Photochem is installed into (README_photochem.md). Name an interpreter here only to reproduce a result made on a different Photochem build, and say in the comment which one.",
  "path_comment": "Paths are used as given. <EXHALE> below stands for the absolute path of this repository; substitute it.",
  "adapter": "<EXHALE>/src/utils/photochem_to_lower_profile.py",
  "adapter_run_dir": ".",
  "adapter_args": [
    "--mp", "0.0176220",
    "--r-ref", "0.157692",
    "--p-match", "1.0e-6",
    "--climate",
    "--climate-p-deep", "20.0",
    "--boa-pressure-factor", "1.0",
    "--stellar-flux", "<EXHALE>/LHS1140b/sed/lhs1140_sed_gj1132_at_b.txt",
    "--flux-at-planet",
    "--atoms", "H,He,N,O,C",
    "--abundances", "He=2.09",
    "--kzz-const", "1.0e9"
  ],
  "p_top_bar": null,

  "wind_route": "march",
  "march_driver": "<EXHALE>/LHS1140b/tools/march_case.py",
  "march_chunk_steps": 50001,
  "march_snapshot_interval": 10000,
  "march_diagnostic_interval": 1000,
  "exhale_bin": "<EXHALE>/EXHALE.x",
  "input_template": "<EXHALE>/LHS1140b/archive_20260830/exhale/flux_closure/input_template.inp",
  "omp_num_threads": 12,
  "resid_tol": "1.0e-4",

  "input_keys_comment": "Optional. Whole input.inp lines added to every iteration's input, overriding the line already there and the driver's own defaults. This is how a rung is solved by a route other than the coupled JFNK below, e.g. [\"Well balanced: True\", \"Restart intent: stationary\", \"Solver: Newton\"] for the partitioned stationary route.",
  "input_drop_comment": "Optional. Replaces the keys dropped from the template (by default du_th, Solver and IC mode); name only what this route must not inherit.",
  "input_keys": [],

  "exhale_env_comment": "The empty exhale_env and 12 threads shown here are march defaults. On wind_route jfnk, omit exhale_env to retain the PTC defaults; an explicit empty object disables them. The jfnk no-step evaluate input needs the reviewed binary that permits evaluate without Solver Newton.",
  "exhale_env": {},

  "energy_coupling_comment": "Optional, default false. True passes the wind's conductive base flux (EXHALE_resolved.out base_conductive_flux_cgs, damped by energy_coupling_omega) to the chemistry as --conducted-heat-flux, records F_cond and T_match, and requires |T_match(k) - T_match(k-1)| < T_match_tol [K] for convergence (6 K: update log stage 3 section 75). Needs an EXHALE that writes the flux and Conduction on.",
  "energy_coupling": false,
  "energy_coupling_omega": 0.5,
  "T_match_tol": 6.0
}
"""

CONFIG_DEFAULTS = {
    'wind_route': 'march',
    'march_driver': os.path.abspath(os.path.join(os.path.dirname(__file__),
                                                '../../LHS1140b/tools/march_case.py')),
    'march_checker': None,
    'march_chunk_steps': 50001,
    'march_cfl': 0.15,
    'march_snapshot_interval': 10000,
    'march_diagnostic_interval': 1000,
    'march_lock': '/tmp/k07_stage3_exhale_lart4.lock',
    'march_command_timeout': 30*86400,
    'python': sys.executable,
    'adapter': os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            'photochem_to_lower_profile.py'),
    'adapter_run_dir': '.',
    'adapter_args': [],
    'p_top_bar': None,
    'exhale_bin': None,
    'input_template': None,
    'omp_num_threads': 4,
    'exhale_env': {'EXHALE_PTC': '1', 'EXHALE_PTC_JFNK': '1',
                   'EXHALE_PTC_DTAU0': '1.0'},
    'profile_name': 'lower_atmosphere_profile.dat',
    'resid_tol': '1.0e-4',
    'python_named_by_config': False,
    # Whole input.inp lines this rung adds to every iteration, and the keys
    # it drops from the template.  Empty and None leave the route below
    # exactly as it was.
    'input_keys': [],
    'input_drop': None,
    # The energy coupling (module docstring); off leaves every command line
    # and record as it was.
    'energy_coupling': False,
    'energy_coupling_omega': 0.5,
    # 6 K: the numerical EW target 0.0058 percent-angstrom over the measured
    # 1.0e-3 percent-angstrom per kelvin (update log stage 3, section 75).
    'T_match_tol': 6.0,
}


def read_configuration(path):
    """The fixed part of both command lines.  JSON; a YAML file is accepted
    when PyYAML happens to be importable, which is not a new dependency."""
    with open(path) as fh:
        text = fh.read()
    try:
        cfg = json.loads(text)
    except ValueError:
        try:
            import yaml
        except ImportError:
            raise SystemExit(
                'config %s is not JSON and PyYAML is not available' % path)
        cfg = yaml.safe_load(text)
    if not isinstance(cfg, dict):
        raise SystemExit('config %s must be a mapping' % path)
    merged = dict(CONFIG_DEFAULTS)
    merged.update({k: v for k, v in cfg.items()
                   if not k.endswith('comment')})
    # Whether the interpreter was named here or defaulted is said in the
    # narrative: the interpreter decides which installed Photochem (and so
    # which chemistry) the adapter runs.
    merged['python_named_by_config'] = 'python' in cfg
    if merged['wind_route']=='march' and 'omp_num_threads' not in cfg:
        merged['omp_num_threads']=12
    if merged['wind_route'] not in ('march', 'jfnk'):
        raise SystemExit('wind_route must be march or jfnk')
    # The cap of stationary outer passes is the input key "JFNK max
    # iterations"; the binary refuses the environment variable
    # EXHALE_OUTER_PASSES.  A rung that wants another
    # cap states the key in input_keys.
    if ('EXHALE_OUTER_PASSES' in (merged.get('exhale_env') or {})
            or 'EXHALE_OUTER_PASSES' in os.environ):
        raise SystemExit('EXHALE_OUTER_PASSES (in exhale_env or in the '
                         'environment) was replaced by the input key "JFNK '
                         'max iterations"; put "JFNK max iterations: <n>" in '
                         'input_keys and unset the variable')
    for key in ('march_chunk_steps','march_snapshot_interval','march_diagnostic_interval'):
        value=merged[key]
        if isinstance(value,bool) or not isinstance(value,int) or value < (2 if key=='march_chunk_steps' else 0):
            raise SystemExit(key+' has an invalid integer value')
    for key in ('march_cfl','march_command_timeout'):
        if isinstance(merged[key],bool):raise SystemExit(key+' must be positive and finite')
        try:value=float(merged[key])
        except (TypeError,ValueError) as exc:raise SystemExit(key+' must be positive and finite') from exc
        if not math.isfinite(value) or value<=0:raise SystemExit(key+' must be positive and finite')
        merged[key]=value
    if merged['wind_route']=='march':
        threads=merged['omp_num_threads']
        if isinstance(threads,bool) or not isinstance(threads,int) or not 1<=threads<=12:
            raise SystemExit('march omp_num_threads must be an integer from 1 to 12')
        if merged['march_lock']!='/tmp/k07_stage3_exhale_lart4.lock':
            raise SystemExit('march route requires the common host lock')
        profile=merged['profile_name']
        if (not isinstance(profile,str) or not profile or os.path.isabs(profile)
                or '..' in profile.split('/') or len(profile.split())!=1):
            raise SystemExit('march profile_name must be a relative path inside the phase')
        if not os.path.isfile(merged['march_driver']):
            raise SystemExit('march_driver is absent: '+str(merged['march_driver'])+
                '; supply an explicit reviewed march_driver (required in v1.00) or select wind_route jfnk')
    return merged


# --------------------------------------------------------------------------
# The resolved configuration of one EXHALE run
# --------------------------------------------------------------------------

# Every key the closure reads, and whether its absence is fatal.  The reader
# degrades gracefully: an old EXHALE_resolved.out carries only the E1 key
# set, and the driver must be able to say which keys were missing rather
# than crash on the first lookup.
OVERLAP_KEYS = ('lower_profile_flux_state',
                'lower_profile_flux_r_lo_Rp',
                'lower_profile_flux_r_lo_source',
                'lower_profile_flux_r_hi_Rp',
                'lower_profile_flux_nface',
                'lower_profile_F_H_median', 'lower_profile_F_H_spread',
                'lower_profile_F_He_median', 'lower_profile_F_He_spread',
                'lower_profile_Mdot_median', 'lower_profile_Mdot_spread')

STEADY_KEYS = ('steady_flux_window_r_lo_Rp', 'steady_flux_window_nface',
               'steady_F_H_median', 'steady_F_H_spread',
               'steady_F_He_median', 'steady_F_He_spread',
               'steady_Mdot_median', 'steady_Mdot_spread')

PROVENANCE_KEYS = ('lower_profile_solution_id', 'lower_profile_iteration',
                   'lower_profile_trial_flux_H', 'lower_profile_trial_flux_He',
                   'HeH_number_ratio')


def resolved_configuration_path(run_dir, output_dir='output'):
    """`write_resolved_config` (write_setup_report.f90) writes
    `EXHALE_resolved.out` in the output directory. Older runs wrote it
    at the run-directory root, which remains readable."""
    for p in (os.path.join(run_dir, output_dir, 'EXHALE_resolved.out'),
              os.path.join(run_dir, 'EXHALE_resolved.out')):
        if os.path.isfile(p):
            return p
    return None


def read_resolved_configuration(run_dir, output_dir='output'):
    """`key<whitespace>value`, one per line, `#` comments.  Returns the raw
    string map; the value of a notes key may contain spaces and is kept
    whole."""
    path = resolved_configuration_path(run_dir, output_dir)
    if path is None:
        raise SystemExit('no EXHALE_resolved.out under %s' % run_dir)
    keys = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if not line.strip() or line.lstrip().startswith('#'):
                continue
            parts = line.split(None, 1)
            if not parts:
                continue
            keys[parts[0]] = parts[1].strip() if len(parts) > 1 else ''
    return keys, path


def real_key(keys, name):
    """A real-valued key, or None when the run did not write it."""
    if name not in keys:
        return None
    try:
        return float(keys[name].replace('D', 'E').replace('d', 'e'))
    except ValueError:
        return None


def missing_keys(keys, wanted):
    return [k for k in wanted if k not in keys]


# --------------------------------------------------------------------------
# Reducing the measured face fluxes to one number per element
# --------------------------------------------------------------------------

class FluxMeasurement(object):
    """One element pair (H, He) reduced over one radial window, with the
    spread that says how well-defined it is."""

    def __init__(self, window, F_H, F_He, spread_H, spread_He,
                 Mdot, Mdot_spread, nface, r_lo, reason):
        self.window = window          # 'overlap' | 'steady'
        self.F_H = F_H
        self.F_He = F_He
        self.spread_H = spread_H
        self.spread_He = spread_He
        self.Mdot = Mdot
        self.Mdot_spread = Mdot_spread
        self.nface = nface
        self.r_lo = r_lo
        self.reason = reason          # why this window, in words

    @property
    def spread(self):
        finite = [s for s in (self.spread_H, self.spread_He)
                  if s is not None and np.isfinite(s)]
        return max(finite) if finite else float('nan')

    def describe(self):
        return ('%s window: F_H = %.6E g/s (spread %.3G), '
                'F_He = %.6E g/s (spread %.3G), Mdot = %.6E g/s '
                '(spread %.3G), %s faces from r = %s R_p'
                % (self.window, self.F_H, _or_nan(self.spread_H),
                   self.F_He, _or_nan(self.spread_He),
                   _or_nan(self.Mdot), _or_nan(self.Mdot_spread),
                   self.nface, self.r_lo))


def _or_nan(x):
    return float('nan') if x is None else x


def flux_window_resolved(measurement, tol):
    """Both elemental fluxes need finite values and measured radial spreads."""
    if measurement is None:
        return False
    try:
        if int(measurement.nface) < 1:
            return False
    except (TypeError, ValueError):
        return False
    values = (measurement.F_H, measurement.F_He,
              measurement.spread_H, measurement.spread_He)
    if any(value is None or not np.isfinite(value) for value in values):
        return False
    return (0.0 <= measurement.spread_H <= tol and
            0.0 <= measurement.spread_He <= tol)


def hydrogen_nucleus_flux(keys, prefix):
    """The hydrogen flux the chemistry is handed: the mass flux of hydrogen
    NUCLEI `<prefix>_F_Hnuc_*` (2026-10-10, update log stage 3 section 134).
    `<prefix>_F_H_*` is the mass flux of component 1 of the binary split, the
    hydrogen carriers together with the trace metals (0.44% of it on
    LHS 1140 b), which the adapter divided by m_H as if it were hydrogen.  An
    older EXHALE writes no F_Hnuc; its F_H is then used and the reason says
    so.  Returns (median, spread, note)."""
    med = real_key(keys, prefix + '_F_Hnuc_median')
    if med is not None:
        return med, real_key(keys, prefix + '_F_Hnuc_spread'), \
            'hydrogen-nucleus flux'
    return real_key(keys, prefix + '_F_H_median'), \
        real_key(keys, prefix + '_F_H_spread'), \
        'component-1 mass flux (an EXHALE without F_Hnuc: metals included)'


def overlap_flux_window(keys):
    """The window the closure is defined on: from the first face at which
    the face mass flux of the state is constant up to the profile top
    (design section 3.4).  Returns None when the run did not measure it,
    together with the state it reported."""
    state = keys.get('lower_profile_flux_state', 'unmeasured')
    if state != 'measured':
        return None, state
    F_H, sH, hnote = hydrogen_nucleus_flux(keys, 'lower_profile')
    F_He = real_key(keys, 'lower_profile_F_He_median')
    if F_H is None or F_He is None:
        return None, 'unmeasured'
    m = FluxMeasurement(
        'overlap', F_H, F_He,
        sH,
        real_key(keys, 'lower_profile_F_He_spread'),
        real_key(keys, 'lower_profile_Mdot_median'),
        real_key(keys, 'lower_profile_Mdot_spread'),
        keys.get('lower_profile_flux_nface', '?'),
        keys.get('lower_profile_flux_r_lo_Rp', '?'),
        'measured over the overlap window (r_lo source %s; H: %s)'
        % (keys.get('lower_profile_flux_r_lo_source', '?'), hnote))
    return m, state


def steady_flux_window(keys):
    """The far-field window, r >= r_esc, where the wind is steady and the
    mass flux is flat.  It is not where the two models match, so a number
    taken here is an extrapolation of the closure variable to the match and
    the log must say so."""
    F_H, sH, hnote = hydrogen_nucleus_flux(keys, 'steady')
    F_He = real_key(keys, 'steady_F_He_median')
    if F_H is None or F_He is None:
        return None
    return FluxMeasurement(
        'steady', F_H, F_He,
        sH,
        real_key(keys, 'steady_F_He_spread'),
        real_key(keys, 'steady_Mdot_median'),
        real_key(keys, 'steady_Mdot_spread'),
        keys.get('steady_flux_window_nface', '?'),
        keys.get('steady_flux_window_r_lo_Rp', '?'),
        'steady far-field window (r >= r_esc; H: %s)' % hnote)


def select_flux_window(keys, tol):
    """Overlap first; the steady window only when the overlap cannot supply
    the number, and never silently.  Returns (measurement, note, missing)."""
    missing = missing_keys(keys, OVERLAP_KEYS + STEADY_KEYS)
    overlap, state = overlap_flux_window(keys)
    if flux_window_resolved(overlap, tol):
        return overlap, overlap.reason, missing

    if overlap is None and state == 'window_empty':
        why = ('the profile reaches no radius above the wind\'s base (its'
               ' top is the matching level), so there is no overlap window')
    elif overlap is None:
        why = ('the overlap window is not measurable on this run '
               '(lower_profile_flux_state = %s)' % state)
    else:
        why = ('the overlap window has no finite, sufficiently flat H and He'
               ' flux measurements on at least one face (spread H %.3G,'
               ' He %.3G; tol %.3G)'
               % (_or_nan(overlap.spread_H), _or_nan(overlap.spread_He), tol))

    steady = steady_flux_window(keys)
    if not flux_window_resolved(steady, tol):
        return None, why + '; the steady window is also unresolved', missing
    steady.reason = why + '; the number comes from the ' + steady.reason
    return steady, steady.reason, missing


# --------------------------------------------------------------------------
# The residual and the damped Picard update
# --------------------------------------------------------------------------

def elemental_flux_residual(measured, trial):
    """The undamped residual of design section 6.1,

        eps = |F_measured - Phi_trial| / |F_measured|,

    normalized on the MEASURED flux and not on the larger of the two: the
    wind's own statement of what it removes is the physical quantity, and a
    trial flux far above it must show as a large residual rather than
    saturate at 1.  Only both fluxes vanishing is exact agreement; a zero
    measured flux against a nonzero trial is a residual with no scale, and is
    reported as such rather than as a number."""
    if measured is None:
        return float('nan')
    if measured == 0.0:
        return 0.0 if trial == 0.0 else float('inf')
    if not np.isfinite(measured):
        return float('nan')
    return abs(measured - trial)/abs(measured)


def damped_picard_flux_update(trial, measured, omega):
    """Phi^(k+1) = Phi^(k) + omega ( F^(k) - Phi^(k) )."""
    return trial + omega*(measured - trial)


def relaxation_after(omega, eps, eps_prev, floor=0.125):
    """omega is halved on any iteration whose residual failed to fall below
    the previous one (design section 6.1); it never rises again and never
    goes below the floor."""
    if eps_prev is not None and np.isfinite(eps) and np.isfinite(eps_prev) \
            and eps >= eps_prev:
        return max(floor, 0.5*omega)
    return omega


# --------------------------------------------------------------------------
# The two solves
# --------------------------------------------------------------------------

def tail_of(path, nlines=40):
    try:
        with open(path, errors='replace') as fh:
            lines = fh.read().splitlines()
    except OSError as exc:
        return '(could not read %s: %s)' % (path, exc)
    return '\n'.join(lines[-nlines:])


def wind_dayside_dilution(cfg, log):
    """xi_w of the wind this closure runs: the rule of
    `dayside_dilution` (parameters.f90) applied to the template's
    `2D approximate method:` (Rate/4 -> 0.25, Rate/2 -> 0.5, anything else
    -> 1).  Every wind run also writes the value it used
    (EXHALE_resolved.out `dayside_dilution`); check_wind_dilution compares
    the two so that the copies of the rule cannot drift apart unseen."""
    appx = ''
    with open(cfg['input_template']) as fh:
        for line in fh:
            if line.split(':')[0].strip() == '2D approximate method':
                appx = line.split(':', 1)[1].strip()
    if 'Rate/4' in appx:
        return 0.25
    if 'Rate/2' in appx:
        return 0.5
    return 1.0


def check_wind_dilution(cfg, run_dir, log):
    """Refuse a wind run whose dayside dilution differs from the one the
    chemistry was handed (wind_dayside_dilution)."""
    try:
        keys, path = read_resolved_configuration(run_dir)
    except SystemExit:
        return
    if 'dayside_dilution' not in keys:
        log('  geometry: %s carries no dayside_dilution (an older EXHALE)'
            % path)
        return
    xi_run = float(keys['dayside_dilution'])
    xi_cfg = wind_dayside_dilution(cfg, log)
    if abs(xi_run - xi_cfg) > 1e-12:
        raise ClosureStop('the wind ran with dayside_dilution %.6g but the'
                          ' chemistry was given %.6g (%s)'
                          % (xi_run, xi_cfg, path))


def solve_photochemical_lower_profile(cfg, iter_dir, k, phi_H, phi_He, log,
                                      fcond=None, phi_H2=None):
    """The chemistry: the adapter, run with cwd = the iteration directory,
    writes `lower_atmosphere_profile.dat` and `base.inp` there.  A nonzero
    exit is a refusal or a non-steady chemistry solution, and neither has an
    elemental flux to hand over (design section 4.2)."""
    cmd = [cfg['python'], cfg['adapter'], cfg['adapter_run_dir']]
    cmd += [str(a) for a in cfg['adapter_args']]
    # ONE GEOMETRY FOR EVERY FLUX CROSSING THE FACE: the column
    # models take the stellar energy the wind's own
    # input states, unless the configuration names a geometry itself.
    if '--face-geometry' not in cmd:
        cmd += ['--face-geometry', 'wind',
                '--wind-dilution', repr(wind_dayside_dilution(cfg, log))]
    cmd += ['--trial-flux-H', repr(float(phi_H)),
            '--trial-flux-He', repr(float(phi_He)),
            '--iteration', str(k)]
    if cfg.get('p_top_bar') is not None:
        cmd += ['--p-top-bar', repr(float(cfg['p_top_bar']))]
    if fcond is not None:
        cmd += ['--conducted-heat-flux', repr(float(fcond))]
    if phi_H2 is not None:
        cmd += ['--trial-flux-H2', repr(float(phi_H2))]

    log('  chemistry: ' + ' '.join(cmd))
    logpath = os.path.join(iter_dir, 'adapter.log')
    with open(logpath, 'w') as fh:
        rc = subprocess.call(cmd, cwd=iter_dir, stdout=fh,
                             stderr=subprocess.STDOUT)
    if rc != 0:
        log('  chemistry FAILED rc=%d; tail of %s:' % (rc, logpath))
        log(tail_of(logpath))
        raise ClosureStop('the chemistry step exited %d (refusal or a'
                          ' non-steady solution); see %s' % (rc, logpath))

    profile = os.path.join(iter_dir, cfg['profile_name'])
    if not os.path.isfile(profile):
        log(tail_of(logpath))
        raise ClosureStop('the chemistry step exited 0 but wrote no %s'
                          % profile)
    log('  chemistry ok: ' + profile)
    return profile


# `Valve eps` is dropped and not written: the lower boundary is the
# characteristic face condition, and `input_read` stops on the retired key,
# so a template that still carries it would fail at startup.
INPUT_DROP = ('du_th', 'Solver', 'IC mode', 'Valve eps')

# Exit statuses with which EXHALE has written a complete state (see the
# wind solve below): 0, 2 (not certified, a flag), 3 (stationary solve failed).
WRITTEN_STATE_STATUSES = (0, 2, 3)


def state_written_in_full(logpath):
    """Exit 2 is also what a gfortran runtime error leaves: the binary's
    status 2 is told apart by the certification's closing line."""
    return '(certification) the state was written in full' in tail_of(
        logpath, 10**7)

# The solver configuration of
# `LHS1140b/archive_20260830/exhale/finish_case.sh`: load the seed, PLM, the
# residual tolerance, marching keys removed.
#
# `resid_tol` defaults to 1.0e-4 and not the 1.0e-3 that script uses, and
# the reason is measured rather than cautionary.  The closure compares an
# elemental flux against its own radial spread, so the wind has to be flat
# to better than the tolerance before any residual is meaningful.  On the
# LHS 1140 b profile run, the same solution converged at 1.0e-3 leaves the
# steady window's mass flux spread at 7.4 per cent (F_H 7.1, F_He 7.9),
# above the 5 per cent closure tolerance; continuing the same solution to
# 1.0e-4 brings that spread to 0.50 per cent (F_H 0.47, F_He 0.57) and moves
# the mass-loss rate by 6 per cent, log10 Mdot 7.47 -> 7.50.  The 7 per cent
# was under-convergence, not a floor of the discretization.
#
# It is a configuration key and not a constant because the residual a given
# composition can reach is a property of that solution, not of the closure.
# On the helium-rich end of the LHS 1140 b reservoir ladder the JFNK line
# search stalls on the base contact mode at ||R|| = 1.1e-4 and returns its
# best iterate (info = 2) instead of converging, while the steady window it
# is measured on stays flat to well under the closure tolerance.  Raising
# the target for those runs records the looser number; it does not loosen
# the acceptance test, which is the window spread and is checked separately.
INPUT_JFNK = (('Load IC?', 'True'),
              ('Reconstruction scheme:', 'PLM'),
              ('Do only PP:', 'False'))


def input_line_as_update(line):
    """One whole `input.inp` line as the (key, value) pair the writer takes.

    `Well balanced: True` -> `('Well balanced:', 'True')`, and a key that
    carries no colon (`Load IC? True`) splits at its first blank.
    """
    text = line.strip()
    if ':' in text:
        key, value = text.split(':', 1)
        return key.strip() + ':', value.strip()
    word = text.split(None, 1)
    return word[0], (word[1].strip() if len(word) > 1 else '')


# "Restart composition: blended|loaded" belongs to the closure, not to the
# template or to the configuration: loaded is written for a stationary
# iteration k >= 1, seeded from iteration k-1 of the same case, and for no
# other run (EXHALE_main.f90 step 2b; the default is blended).
RESTART_COMPOSITION_LABEL = 'Restart composition'


def states_restart_composition(line):
    """Does this input line state "Restart composition" as input_read.f90
    reads it (lbl_match: the label at the start of the left-adjusted line,
    followed by ':', '?', '=', a blank, a tab, or nothing)?"""
    t = line.lstrip()
    k = RESTART_COMPOSITION_LABEL
    return t.startswith(k) and (len(t) == len(k) or t[len(k)] in ':?= \t')


def without_restart_composition(path, updates):
    """Remove every "Restart composition" line of `path` and return
    `updates` without such an entry."""
    with open(path) as fh:
        lines = fh.read().splitlines()
    kept = [line for line in lines if not states_restart_composition(line)]
    if len(kept) != len(lines):
        with open(path, 'w') as fh:
            fh.write('\n'.join(kept) + '\n')
    return tuple(u for u in updates
                 if not states_restart_composition('%s %s' % u))


def write_input_keys(path, updates, drop=(), append_missing=True):
    """Rewrite `input.inp` keys in place, dropping the marching keys."""
    with open(path) as fh:
        lines = fh.read().splitlines()
    seen = set()
    out = []
    for line in lines:
        stripped = line.strip()
        if any(stripped.startswith(d + ' ') or stripped.startswith(d + ':')
               or stripped.startswith(d + ' [') for d in drop):
            continue
        replaced = False
        for key, val in updates:
            if stripped.startswith(key):
                out.append('%s %s' % (key, val))
                seen.add(key)
                replaced = True
                break
        if not replaced:
            out.append(line)
    if append_missing:
        for key, val in updates:
            if key not in seen:
                out.append('%s %s' % (key, val))
    with open(path, 'w') as fh:
        fh.write('\n'.join(out) + '\n')


def wind_solve_info(text):
    """The verdict of the wind solve, whichever route wrote it.

    The partitioned stationary route states its own outcome once, at the end
    (`the stationary solve returned info = 0`), while each of its outer
    passes writes a `done info=` line of its own, so reading the last
    `done info=` would report the last hydrodynamic pass and not the solve.
    The coupled JFNK route writes only the `done info=` line.
    """
    stationary = re.findall(r'stationary solve returned info\s*=\s*(-?\d+)',
                            text)
    if stationary:
        return int(stationary[-1])
    done = re.findall(r'done info=(-?\d+)', text)
    return int(done[-1]) if done else None


# R0, the matching level and the metadata number format live in ONE place,
# src/utils/profile_match_level.py, because LHS1140b/models/run_case.sh needs
# the same R0 for the same reason: `load_IC` compares the `grid` field as text
# and refuses a state whose R0 is not the run's.
from profile_match_level import (RJ_CM, profile_values_at_match, meta_num,
                                 grid_R0_cm, write_target_grid_header,
                                 profile_match_ratios, reservoir_moves)

# WHICH GENERATION A STATE IS READ FROM lives in ONE place too,
# src/utils/map_state_to_grid.py, because the mapper is the tool that reads a
# state pair and must not take one half from one generation and the other
# from another.  This driver hands it a directory, so it resolves the same
# way before it does.
from map_state_to_grid import resolve_state_source


# THE ONE RULE THAT SAYS HOW A SOLVE ENDED, AND WHAT IS DONE ABOUT IT.
# `LHS1140b/models/run_case.sh` carries it in one block at its head and
# defines nothing else when RUN_CASE_POLICY_ONLY is set, so the two drivers
# of this code that solve a wind and may restart it -- the catalog runner and
# this closure -- read one classification and take the continuation for one
# ending.  RUN_CASE_POLICY names the file where it is not in its usual place.
# LHS1140b/models/ is outside the git remote, so a checkout that does not
# carry it gets NO continuation at all and says so: an unclassified
# continuation is the defect this replaces, and the safe direction is not to
# take one.
RUN_CASE_POLICY = os.environ.get(
    'RUN_CASE_POLICY',
    os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__)))), 'LHS1140b', 'models', 'run_case.sh'))

_POLICY_CLASSIFY = '''
. "$1" >/dev/null 2>&1
classify_ending "$2" "$3"
printf "%s\\n%s\\n" "$ENDING_CLASS" "$ENDING_REASON"
if continuation_addresses "$ENDING_CLASS"; then echo yes; else echo no; fi
'''

_POLICY_KEEP = '''
. "$1" >/dev/null 2>&1
cd "$2" || exit 1
keep_solve "$3"
'''


def run_case_policy(script, args, env, log):
    """One call into the policy block, with its output as lines.

    None when the block is not reachable, which the caller treats as "no
    continuation": the classification is what authorizes one.
    """
    if not os.path.isfile(RUN_CASE_POLICY):
        log('  wind: the ending was not classified: no %s' % RUN_CASE_POLICY)
        return None
    e = dict(env)
    e['RUN_CASE_POLICY_ONLY'] = '1'
    try:
        out = subprocess.check_output(
            ['bash', '-c', script, '_', RUN_CASE_POLICY] + list(args),
            env=e, stderr=subprocess.STDOUT)
    except (subprocess.CalledProcessError, OSError) as exc:
        log('  wind: the ending was not classified (%s)' % exc)
        return None
    return out.decode('utf-8', 'replace').splitlines()


def classify_solve_ending(runlog, out_dir, env, log):
    """(ending class, reason, whether the continuation addresses it)."""
    lines = run_case_policy(_POLICY_CLASSIFY, [runlog, out_dir], env, log)
    if not lines or len(lines) < 3:
        return ('unclassified',
                'the run_case.sh policy block did not answer, so no'
                ' continuation is authorized', False)
    return (lines[0], lines[1], lines[-1].strip() == 'yes')


def keep_solve_generation(iter_dir, ending, log):
    """Move the solve now in `iter_dir` into its own `solve_<n>/` with its
    one-line ENDING, as the catalog runner does, and return that directory."""
    lines = run_case_policy(_POLICY_KEEP, [iter_dir, ending],
                            dict(os.environ), log)
    kept = lines[-1].strip() if lines else ''
    return os.path.join(iter_dir, kept) if kept else iter_dir


def copy_solved_state_to_ic(source_output, target_output):
    """Carry a solved state, unchanged, into the next run as its restart.

    The pair goes to the `_IC` names, and the exact code-unit state
    `conserved_state.txt` written beside it goes to `conserved_state_IC.txt`,
    so the next run starts from the bits this one ended on.  A state without
    that file is refused when the target still holds an older one, which
    would belong to another state.
    """
    exact_source = os.path.join(source_output, 'conserved_state.txt')
    exact_target = os.path.join(target_output, 'conserved_state_IC.txt')
    if not os.path.isfile(exact_source) and os.path.lexists(exact_target):
        raise ClosureStop('the selected solve has no conserved_state.txt, but '
                          'the target retains conserved_state_IC.txt')
    for name in ('Hydro_ioniz.txt', 'Ion_species.txt'):
        shutil.copyfile(os.path.join(source_output, name), os.path.join(
            target_output, name.replace('.txt', '_IC.txt')))
    if os.path.isfile(exact_source):
        shutil.copyfile(exact_source, exact_target)


def marching_flux_window(keys, tol):
    """Resolved H-nucleus and He fluxes on the requested r >= 2 R_p window.

    The production report uses r_esc as its lower cutoff. Do not silently
    substitute another cutoff or component-1 (metals included) for H nuclei.
    """
    lower = real_key(keys, 'steady_flux_window_r_lo_Rp')
    if lower is None or not np.isfinite(lower) or abs(lower-2.0) > 16*np.finfo(float).eps:
        return None, 'march closure requires the measured window r >= 2 R_p (Escape radius 2)', []
    required = ('steady_F_Hnuc_median', 'steady_F_Hnuc_spread')
    missing = missing_keys(keys, required)
    if missing:
        return None, 'march closure needs hydrogen-nucleus fluxes, not component-1 mass', missing
    measurement = steady_flux_window(keys)
    if not flux_window_resolved(measurement, tol):
        return None, 'march far-field H and He flux window is UNRESOLVED', []
    if int(measurement.nface) < 2:
        return None, 'march far-field window needs at least two faces for a radial spread', []
    measurement.reason = ('marching-accepted state; measured on r >= 2 R_p; '
                          'far-field flux extrapolated to the matching surface; '
                          'finite H-nucleus/He fluxes and radial spreads checked')
    return measurement, measurement.reason, []


def march_environment(cfg, log):
    """A physical trajectory must not inherit a stationary/diagnostic override."""
    env = {k: v for k, v in os.environ.items() if not k.startswith('EXHALE_')}
    ignored = sorted(k for k in cfg.get('exhale_env', {}) if k.startswith('EXHALE_'))
    if ignored:
        log('  march: stationary EXHALE overrides not used: '+', '.join(ignored))
    env.update(OMP_NUM_THREADS=str(cfg['omp_num_threads']),
               MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    return env


def march_command(command, env, path, timeout):
    """Bound our child and descendants, including detached EXHALE sessions.

    On timeout stop the controller before enumerating its descendants.
    Signals use recorded PID start times, never a process name or another
    worker's process group. Linux /proc is already required by the driver.
    """
    import signal
    def processes():
        result={}
        for name in os.listdir('/proc'):
            if not name.isdigit():continue
            try:
                with open('/proc/'+name+'/stat') as fh:
                    fields=fh.read().rsplit(')',1)[1].split()
                result[int(name)]=(int(fields[1]),fields[19],fields[0])
            except (OSError,ValueError,IndexError):continue
        return result
    def signal_owned(pid,started,sig):
        current=processes().get(pid)
        if current and current[1]==started and current[2]!='Z':
            try:os.kill(pid,sig)
            except ProcessLookupError:pass
    with open(path,'x') as fh:
        child=subprocess.Popen(command,env=env,stdout=fh,stderr=subprocess.STDOUT,start_new_session=True)
        try:return child.wait(timeout=timeout)
        except subprocess.TimeoutExpired as exc:
            try:os.kill(child.pid,signal.SIGSTOP)
            except ProcessLookupError:pass
            table=processes();owned={child.pid}
            while True:
                more={pid for pid,value in table.items() if value[0] in owned}
                if more<=owned:break
                owned|=more
            identities={pid:table[pid][1] for pid in owned if pid in table}
            for pid,started in identities.items():signal_owned(pid,started,signal.SIGTERM)
            # A stopped Python controller must run to receive its TERM.
            if child.pid in identities:signal_owned(child.pid,identities[child.pid],signal.SIGCONT)
            deadline=time.monotonic()+10
            while time.monotonic()<deadline:
                table=processes()
                if not any(pid in table and table[pid][1]==stamp and table[pid][2]!='Z'
                           for pid,stamp in identities.items()):break
                time.sleep(.05)
            for pid,started in identities.items():signal_owned(pid,started,signal.SIGKILL)
            child.wait(timeout=10)
            raise ClosureStop('march command timed out; owned controller/descendants stopped; see '+path) from exc


def marching_state_digest(path):
    import hashlib
    h=hashlib.sha256()
    with open(path,'rb') as fh:
        for block in iter(lambda:fh.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()


def accepted_march_chunk_log(wind):
    """The compressed EXHALE log of the chunk that wrote an ACCEPTED state.

    march_case.py writes status ACCEPTED (finish) right after chunk k is
    COMMITTED; case_state.txt then names last_snapshot = snapshots/c<k>
    with chunks_committed = k, and the chunk's standard output is kept as
    chunks/c<k>.log.gz.  No later chunk runs in an ACCEPTED phase, so this
    is the log of the run that wrote the accepted state.  Raises ValueError
    when the record does not say this.
    """
    state={}
    with open(os.path.join(wind,'case_state.txt')) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):continue
            key,separator,value=line.rstrip('\n').partition(' ')
            if not separator or key in state:
                raise ValueError('malformed or duplicate case_state field: '+key)
            state[key]=value
    if state.get('status')!='ACCEPTED':raise ValueError('the march phase is not ACCEPTED')
    # march_case.py names chunk k 'c%04d' % k (four digits or more) and
    # records chunks_committed as the plain decimal k.
    committed=state.get('chunks_committed','')
    if not re.fullmatch(r'[1-9][0-9]*',committed):
        raise ValueError('case_state names no committed chunk')
    k=int(committed)
    snapshot=state.get('last_snapshot','')
    if (os.path.basename(snapshot)!='c%04d'%k
            or os.path.realpath(os.path.dirname(snapshot))!=os.path.realpath(os.path.join(wind,'snapshots'))):
        raise ValueError('last_snapshot does not name the last committed chunk')
    return os.path.join(wind,'chunks','c%04d.log.gz'%k)


def accepted_march_log_bytes(wind):
    """The uncompressed bytes of accepted_march_chunk_log(wind)."""
    import gzip
    import zlib
    path=accepted_march_chunk_log(wind)
    try:
        with gzip.open(path,'rb') as fh:return fh.read()
    except (OSError,EOFError,zlib.error) as exc:
        raise ValueError('unreadable accepted chunk log '+path+': '+str(exc)) from exc


def marching_acceptance_manifest(iter_dir,cfg):
    """Freeze the accepted history, consumed files, and verification policy."""
    paths={os.path.abspath(__file__),os.path.abspath(sch.__file__),os.path.abspath(cfg['exhale_bin']),
           os.path.abspath(cfg['march_driver']),
           os.path.abspath(cfg.get('march_checker') or os.path.join(
               os.path.dirname(cfg['march_driver']),'marching_acceptance.py'))}
    reader=os.path.abspath(os.path.join(os.path.dirname(cfg.get('march_checker') or
        os.path.join(os.path.dirname(cfg['march_driver']),'marching_acceptance.py')),
        '../../examples/exhale_io.py'))
    if os.path.isfile(reader):paths.add(reader)
    for directory in ('march_seed','march_run','output'):
        for here,dirs,files in os.walk(os.path.join(iter_dir,directory)):
            for leaf in files:
                path=os.path.join(here,leaf)
                if os.path.isfile(path): paths.add(os.path.abspath(path))
    for leaf in ('input.inp','marching_acceptance.txt','march_route_manifest.txt',
                 'march_iteration_trial.json',
                 cfg['profile_name'],'base.inp','metals.inp','wind_face_radiation.txt',
                 'conducted_heat_column.txt'):
        path=os.path.join(iter_dir,leaf)
        if os.path.isfile(path):paths.add(os.path.abspath(path))
    # Written to a temporary file of a new, unique name (created exclusively
    # by mkstemp, never a name an earlier call may have linked to the
    # manifest) and linked to the manifest's name only when complete: the
    # name appears with its full contents or not at all, and an existing
    # manifest is never replaced or written through (os.link refuses). The
    # temporary name is removed in every case; one left by an interruption
    # is never opened again.
    import tempfile
    manifest=os.path.join(iter_dir,'march_acceptance_manifest.txt')
    descriptor,temporary=tempfile.mkstemp(prefix='.march_acceptance_manifest.',suffix='.tmp',dir=iter_dir)
    try:
        os.fchmod(descriptor,0o644)
        with os.fdopen(descriptor,'w') as fh:
            fh.write('# EXHALE_MARCHING_ACCEPTANCE 1 K=3\n')
            for path in sorted(paths):fh.write(marching_state_digest(path)+' '+path+'\n')
            fh.flush()
            os.fsync(fh.fileno())
        os.link(temporary,manifest)
    finally:
        os.remove(temporary)
    return manifest


def verify_marching_acceptance(iter_dir,cfg):
    """A stationary closure history cannot become a marching result on resume."""
    manifest=os.path.join(iter_dir,'march_acceptance_manifest.txt')
    try:
        with open(manifest) as fh:lines=fh.read().splitlines()
        if not lines or lines[0]!='# EXHALE_MARCHING_ACCEPTANCE 1 K=3':
            raise ValueError('missing marching acceptance policy')
        paths=set()
        for line in lines[1:]:
            fields=line.split(None,1)
            if len(fields)!=2:raise ValueError('malformed manifest')
            checksum,path=fields
            if path in paths or not re.fullmatch('[0-9a-f]{64}',checksum):
                raise ValueError('duplicate or malformed manifest entry')
            paths.add(path)
            if marching_state_digest(path)!=checksum:
                raise ValueError('changed acceptance input: '+path)
        required=[os.path.abspath(cfg['exhale_bin']),os.path.abspath(cfg['march_driver']),
                  os.path.abspath(__file__)]
        required += [os.path.abspath(os.path.join(iter_dir,'output',s+'.txt'))
                     for s in ('Hydro_ioniz','Ion_species','conserved_state')]
        required += [os.path.abspath(os.path.join(iter_dir,p)) for p in (
            'marching_acceptance.txt','input.inp','output/EXHALE_resolved.out',
            'march_iteration_trial.json','march_route_manifest.txt')]
        checker=cfg.get('march_checker') or os.path.join(os.path.dirname(cfg['march_driver']),
                                                       'marching_acceptance.py')
        required.append(os.path.abspath(checker))
        if not set(required)<=paths:raise ValueError('incomplete acceptance manifest')
        for directory in ('march_seed','march_run','output'):
            for here,dirs,files in os.walk(os.path.join(iter_dir,directory)):
                for leaf in files:
                    path=os.path.join(here,leaf)
                    if os.path.isfile(path) and os.path.abspath(path) not in paths:
                        raise ValueError('unrecorded file in accepted state: '+path)
    except (OSError,ValueError) as exc:
        raise ClosureStop('saved wind has no unchanged marching acceptance: '+str(exc)) from exc


def remaining_marching_case_budget_totals(ledger):
    """The tools worker's shared ledger; refuse malformed/overspent totals."""
    wall=crossings=0.0
    if os.path.isfile(ledger):
        with open(ledger) as fh:
            for line in fh:
                if not line.strip() or line.startswith('#'):continue
                fields=dict(x.split('=',1) for x in line.split() if '=' in x)
                try:
                    dw=float(fields['wall_charged'])
                    dc=0.0
                    if fields.get('tau') not in (None,'none'):
                        tau=float(fields['tau']);start=float(fields['t_start']);end=float(fields['t_end'])
                        if not all(np.isfinite(x) for x in (tau,start,end)) or tau<=0 or end<start:
                            raise ValueError('invalid physical interval')
                        dc=(end-start)/tau
                    if not np.isfinite(dw) or dw<0:raise ValueError('invalid wall charge')
                except (KeyError,ValueError) as exc:
                    raise ClosureStop('invalid shared marching ledger: '+ledger) from exc
                wall+=dw;crossings+=dc
    return wall,crossings


def remaining_marching_case_budget(case_dir):
    wall,crossings=remaining_marching_case_budget_totals(os.path.join(case_dir,'budget_ledger.txt'))
    if wall>=10*86400 or 8-crossings<3:
        raise ClosureStop('case budget cannot provide a new K=3 window')
    return 10*86400-wall,8-crossings


def charge_marching_preparation(ledger,phase,seconds):
    """Charge column/seed/controller work to the driver's existing ledger."""
    import fcntl
    lock=open(ledger+'.lock','a')
    try:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if not os.path.isfile(ledger):raise ClosureStop('march setup did not establish the shared ledger')
        with open(ledger,'a') as fh:
            fh.write('phase=closure_%s chunk=0 wall_charged=%.9f t_start=0 t_end=0 tau=none\n'
                     %(phase,seconds))
            fh.flush();os.fsync(fh.fileno())
    except BlockingIOError as exc:
        raise ClosureStop('another controller holds the shared case ledger') from exc
    finally:lock.close()


def marching_trial_record(iter_dir, trial, verify=False):
    """Persist the exact column trial before preparation; compare it on resume."""
    required={'k','Phi_H','Phi_He','F_cond','Phi_H2','omega','energy_coupling'}
    if (set(trial)!=required or isinstance(trial['k'],bool) or not isinstance(trial['k'],int)
            or trial['k']<0 or not isinstance(trial['energy_coupling'],bool)):
        raise ClosureStop('invalid marching iteration trial fields')
    for key in ('Phi_H','Phi_He','omega','F_cond','Phi_H2'):
        value=trial[key]
        if value is None and key in ('F_cond','Phi_H2'):continue
        if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value):
            raise ClosureStop('nonfinite or invalid marching trial '+key)
    path=os.path.join(iter_dir,'march_iteration_trial.json')
    text=json.dumps(trial,sort_keys=True,allow_nan=False,indent=2)+'\n'
    if verify:
        try:
            def unique(pairs):
                values=dict(pairs)
                if len(values)!=len(pairs):raise ValueError('duplicate trial field')
                return values
            with open(path) as fh:saved=json.load(fh,object_pairs_hook=unique)
            if json.dumps(saved,sort_keys=True,allow_nan=False,indent=2)+'\n'!=text:
                raise ValueError('recomputed trial differs')
        except (OSError,ValueError) as exc:
            raise ClosureStop('marching iteration trial does not match: '+str(exc)) from exc
    else:
        import tempfile
        fd,tmp=tempfile.mkstemp(prefix='.march_trial.',dir=iter_dir,text=True)
        try:
            with os.fdopen(fd,'w') as fh:
                fh.write(text);fh.flush();os.fsync(fh.fileno())
            os.link(tmp,path)  # exclusive publication; never replace a trial
        finally:
            os.unlink(tmp)
    return path


def marching_profile_matches_input(cfg, path):
    """The column profile and the profile named by the wind must be the same."""
    name=cfg['profile_name']
    if (not isinstance(name,str) or not name or os.path.isabs(name)
            or '..' in name.split('/') or len(name.split())!=1):
        raise ClosureStop('march profile_name must be a relative path inside the phase')
    with open(path) as fh:
        names=[line.split(':',1)[1].split('#',1)[0].strip() for line in fh
               if line.lstrip().startswith('Lower atmosphere profile:')]
    if names!=[cfg['profile_name']]:
        raise ClosureStop('march input Lower atmosphere profile must equal profile_name: '+
                          repr(names)+' vs '+repr(cfg['profile_name']))


def marching_route_files(cfg, iter_dir):
    """Immutable problem and code files; the driver's evolving journal is separate."""
    driver=os.path.abspath(cfg['march_driver'])
    checker=os.path.abspath(cfg.get('march_checker') or os.path.join(os.path.dirname(driver),'marching_acceptance.py'))
    paths={driver,checker,os.path.abspath(cfg['exhale_bin']),os.path.abspath(__file__),os.path.abspath(sch.__file__)}
    reader=os.path.abspath(os.path.join(os.path.dirname(checker),'../../examples/exhale_io.py'))
    if os.path.isfile(reader):paths.add(reader)
    for leaf in ('input.inp',cfg['profile_name'],'march_iteration_trial.json'):
        path=os.path.abspath(os.path.join(iter_dir,leaf))
        if not os.path.isfile(path):raise ClosureStop('march route required file is absent: '+path)
        paths.add(path)
    for leaf in ('base.inp','metals.inp','wind_face_radiation.txt','conducted_heat_column.txt'):
        path=os.path.abspath(os.path.join(iter_dir,leaf))
        if os.path.isfile(path):paths.add(path)
    return {path:marching_state_digest(path) for path in paths}


def marching_route_manifest(cfg,iter_dir,verify=False):
    frozen=marching_route_files(cfg,iter_dir)
    path=os.path.join(iter_dir,'march_route_manifest.txt')
    if verify:
        try:
            with open(path) as fh:lines=fh.read().splitlines()
            if not lines or lines[0]!='# EXHALE_MARCHING_ROUTE 2':raise ValueError('missing route policy')
            saved={}
            for line in lines[1:]:
                h,name=line.split(None,1)
                if name in saved or not re.fullmatch('[0-9a-f]{64}',h):raise ValueError('malformed route manifest')
                saved[name]=h
            if saved!=frozen:raise ValueError('route input or code changed')
        except (OSError,ValueError) as exc:
            raise ClosureStop('march route manifest verification failed: '+str(exc)) from exc
    else:
        with open(path,'x') as fh:
            fh.write('# EXHALE_MARCHING_ROUTE 2\n')
            for name,h in sorted(frozen.items()):fh.write(h+' '+name+'\n')
            fh.flush();os.fsync(fh.fileno())
    return frozen


def march_escape_wind(cfg,iter_dir,out_dir,log,preparation_seconds=0.0,resume=False):
    """Continue an existing physical phase; only the checker's ACCEPTED is a wind."""
    import glob
    started=time.monotonic()
    case_dir=os.path.dirname(os.path.abspath(iter_dir))
    ledger=os.path.join(case_dir,'budget_ledger.txt')
    phase=os.path.basename(os.path.abspath(iter_dir))
    driver=os.path.abspath(cfg['march_driver'])
    checker=os.path.abspath(cfg.get('march_checker') or os.path.join(os.path.dirname(driver),'marching_acceptance.py'))
    binary=os.path.abspath(cfg['exhale_bin'])
    marching_profile_matches_input(cfg,os.path.join(iter_dir,'input.inp'))
    try:frozen=marching_route_manifest(cfg,iter_dir,verify=resume)
    except OSError as exc:raise ClosureStop('march route required file is absent: '+str(exc)) from exc
    prepared=os.path.join(iter_dir,'march_seed');wind=os.path.join(iter_dir,'march_run')
    env=march_environment(cfg,log)
    def command(label,argv):
        if marching_route_files(cfg,iter_dir)!=frozen:
            raise ClosureStop('march binary/tool/input changed during the phase')
        log('  march '+label+': '+repr(argv))
        path=os.path.join(iter_dir,'march_'+label+'.log')
        ordinal=1
        while os.path.lexists(path):
            ordinal+=1
            path=os.path.join(iter_dir,'march_'+label+'_%04d.log'%ordinal)
        rc=march_command(argv,env,path,cfg['march_command_timeout'])
        if rc!=0:raise ClosureStop('march '+label+' exited '+str(rc)+'; records retained; resume uses driver status')
        if marching_route_files(cfg,iter_dir)!=frozen:
            raise ClosureStop('march binary/tool/input changed during '+label)
        return path
    def status():
        path=command('status',[sys.executable,driver,'status',wind])
        state={}
        with open(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith('#'):continue
                key,separator,value=line.rstrip('\n').partition(' ')
                if not separator or key in state:raise ClosureStop('malformed or duplicate march status field: '+key)
                state[key]=value
        return state
    run=[sys.executable,driver,'run',wind,'--threads',str(cfg['omp_num_threads']),
         '--host-lock',cfg['march_lock']]
    if not resume:
        remaining_marching_case_budget(case_dir)
        os.makedirs(os.path.join(prepared,'output'))
        for leaf in ('input.inp','base.inp','metals.inp',cfg['profile_name'],
                     'conducted_heat_column.txt','wind_face_radiation.txt','target_grid_Hydro_ioniz.txt'):
            source=os.path.join(iter_dir,leaf)
            if os.path.isfile(source):
                target=os.path.join(prepared,leaf)
                os.makedirs(os.path.dirname(target),exist_ok=True)
                shutil.copy2(source,target)
        # A new column is a new source problem. Only its first entry is
        # dimensional; later chunks are exact trajectory restarts.
        for stem in ('Hydro_ioniz','Ion_species'):
            shutil.copy2(os.path.join(out_dir,stem+'_IC.txt'),os.path.join(prepared,'output',stem+'.txt'))
        setup=[sys.executable,driver,'setup',wind,'--seed',prepared,'--binary',binary,
               '--chunk-steps',str(cfg['march_chunk_steps']),'--cfl',str(cfg['march_cfl']),
               '--dimensional-seed','--ledger',ledger,'--case-label',os.path.basename(case_dir),
               '--K','3','--budget-crossings','8','--budget-wall-days','10',
               '--snapshot-interval',str(cfg['march_snapshot_interval']),
               '--diagnostic-interval',str(cfg['march_diagnostic_interval'])]
        for line in cfg.get('input_keys',[]):
            if line.lstrip().startswith('Restart option change:'):
                tokens=line.split(':',1)[1].strip()
                if not tokens:raise ClosureStop('empty explicit Restart option change')
                setup+=['--restart-option-change',tokens]
        command('setup',setup)
        charge_marching_preparation(ledger,phase,preparation_seconds+time.monotonic()-started)
        remaining_marching_case_budget(case_dir)
        command('run',run)
        verification_start=time.monotonic()
        state=status()
    else:
        if not os.path.isfile(os.path.join(wind,'case_manifest.txt')):
            raise ClosureStop('march setup is incomplete; rebuild the column through run_closure')
        state=status()
        # Resume charges verification/status work, never the column a second
        # time. The driver owns the remaining physical-time budget of this
        # EXISTING phase; a fresh K=3 budget is not demanded here.
        charge_marching_preparation(ledger,phase,preparation_seconds+time.monotonic()-started)
        verification_start=time.monotonic()
        verdict=state.get('status')
        if verdict in ('NOT_ACCEPTED','STOPPED','MARCHED'):
            raise ClosureStop('march phase has terminal verdict '+verdict+'; nothing reruns')
        if verdict!='ACCEPTED':
            if verdict not in ('READY','RUNNING'):raise ClosureStop('unknown march status: '+str(verdict))
            allowed=state.get('resumable','')
            if allowed=='yes':pass
            elif (allowed.startswith('no (chunk ') and ' is uncertain ' in allowed and
                  '(run --reconcile-abandoned)' in allowed):
                run+=['--reconcile-abandoned']
            else:raise ClosureStop('march phase is not resumable: '+allowed)
            command('run',run)
            state=status()
    if state.get('status')!='ACCEPTED':raise ClosureStop('march phase is not ACCEPTED')
    snapshot=os.path.realpath(state.get('last_snapshot',''))
    if os.path.commonpath((os.path.realpath(wind),snapshot))!=os.path.realpath(wind) or not os.path.isdir(snapshot):
        raise ClosureStop('last_snapshot is not an admitted directory of this phase')
    with open(os.path.join(wind,'phase_id.txt')) as fh:identity=fh.read().strip()
    prefix=os.path.join(iter_dir,'march_checked')
    cached=os.path.exists(os.path.join(iter_dir,'march_acceptance_manifest.txt'))
    if cached:verify_marching_acceptance(iter_dir,cfg)
    checking=[sys.executable,checker,os.path.join(wind,'snapshots'),
        os.path.join(wind,'output','Hydro_ioniz.txt'),'--K','3','--require-ion',
        '--phase',identity,'--input',os.path.join(wind,'input.inp'),'--out',prefix]
    if cached:checking+=['--no-plot']
    command('checker',checking)
    with open(prefix+'.txt') as fh:report=fh.read()
    if 'VERDICT: ACCEPTED' not in report.splitlines():raise ClosureStop('checker did not write ACCEPTED')
    for leaf in ('Hydro_ioniz.txt','Ion_species.txt'):
        if marching_state_digest(os.path.join(snapshot,leaf))!=marching_state_digest(os.path.join(wind,'output',leaf)):
            raise ClosureStop('accepted final pair differs from last_snapshot')
    source_output=os.path.join(wind,'output')
    for leaf in ('Hydro_ioniz.txt','Ion_species.txt','conserved_state.txt','EXHALE_resolved.out'):
        if not os.path.isfile(os.path.join(source_output,leaf)):raise ClosureStop('accepted march lacks '+leaf)
    def copy_verified(source,target):
        if os.path.exists(target):
            if marching_state_digest(source)!=marching_state_digest(target):
                raise ClosureStop('existing accepted output differs from verified source: '+target)
        else:shutil.copy2(source,target)
    for source in glob.glob(os.path.join(source_output,'*')):
        if os.path.isfile(source) and not source.endswith('_IC.txt'):
            copy_verified(source,os.path.join(out_dir,os.path.basename(source)))
    for leaf in ('EXHALE_resolved.out','element_flux_profile.txt','Cooling_breakdown.txt'):
        source=os.path.join(snapshot,leaf)
        if os.path.isfile(source):copy_verified(source,os.path.join(out_dir,leaf))
    # The log of the chunk that wrote the accepted state (its mass-loss line).
    try:accepted_log=accepted_march_log_bytes(wind).decode(errors='replace')
    except (OSError,ValueError) as exc:
        raise ClosureStop('accepted march has no log of its final chunk: '+str(exc)) from exc
    copy_verified(prefix+'.txt',os.path.join(iter_dir,'marching_acceptance.txt'))
    png=os.path.join(iter_dir,'marching_acceptance.png')
    if os.path.isfile(prefix+'.png') and not os.path.exists(png):shutil.copy2(prefix+'.png',png)
    manifest=os.path.join(iter_dir,'march_acceptance_manifest.txt')
    if os.path.exists(manifest):verify_marching_acceptance(iter_dir,cfg)
    else:marching_acceptance_manifest(iter_dir,cfg)
    # The mass-loss line of the accepted state is the one its own chunk
    # printed; a line of an earlier chunk describes another state.
    hits=re.findall(r'steady-state Mdot\s*=\s*([-\d.EDed+]+)',accepted_log)
    mdot=float(hits[-1].replace('D','E').replace('d','e')) if hits else float('nan')
    charge_marching_preparation(ledger,phase,time.monotonic()-verification_start)
    # A budget applies to the whole case, not a fresh ten days per column.
    wall,_=remaining_marching_case_budget_totals(ledger)
    if wall>10*86400:raise ClosureStop('case active wall limit exceeded during verification')
    log('  wind: marching ACCEPTED; stationary certificates are diagnostics')
    return out_dir,0,mdot


def solve_escape_wind(cfg, iter_dir, seed_output, log, preparation_start=None,
                      continuation=False):
    """The wind: the seed solution becomes the initial condition, the solver
    runs, then a post-processing pass on the solved state.  `output/` must
    exist before EXHALE starts.

    The default route is physical marching to profile acceptance. The explicitly
    selected jfnk route uses `EXHALE_PTC`, which is how
    `archive_20260830/exhale/finish_case.sh` drove it; a configuration that
    states `input_keys` names another one.

    `continuation` is true for an iteration k >= 1 seeded from iteration k-1
    of the same case: its stationary input then states "Restart composition:
    loaded" (the base-cell hydrogen partition of the seed is kept where the
    two ghosts agree; EXHALE_main.f90 step 2b).  Iteration 0, seeded from
    another state, and the march route have the key removed from the
    template and the configuration and run the default, blended.  In this
    version run_closure passes continuation=False for every iteration (see
    the call): the closure writes no such key and removes it everywhere.
    """
    out_dir = os.path.join(iter_dir, 'output')
    os.makedirs(out_dir, exist_ok=True)
    # The seed of an iteration is an initialization state (a new profile and
    # reservoir), restarted from its dimensional pair; an exact code-unit
    # state already in this output belongs to another state.
    for leaf in ('conserved_state.txt', 'conserved_state_IC.txt'):
        if os.path.lexists(os.path.join(out_dir, leaf)):
            raise ClosureStop('the new iteration output already contains %s; '
                              'a previous exact state cannot be combined '
                              'with a new initialization seed' % leaf)

    # WHICH GENERATION THE SEED IS (D8).  Where the seed directory publishes
    # a state index, it is resolved ONCE here and both halves of the seed
    # come from the one generation it names; the mapper is then handed that
    # immutable directory.  A directory with no index is read as it stands,
    # and both halves must carry the same suffix.
    seed_output, seed_suffix, seed_note = resolve_state_source(seed_output)
    log('  seed generation: %s' % seed_note)
    for name in ('Hydro_ioniz', 'Ion_species'):
        src = os.path.join(seed_output, name + seed_suffix)
        if not os.path.isfile(src):
            raise ClosureStop('seed %s has no %s' % (seed_output, src))
    # THE SEED IS CARRIED ONTO THIS ITERATION'S RESERVOIR.  Every iteration's
    # column carries its own elemental ratios at the matching level -- the
    # relaxation moves He/H by 1e-5 to 1e-2 and C/H, N/H and O/H by parts in
    # 1e5 -- and the restart contract refuses a state whose reservoir differs
    # from the run's by more than 1e-6 IN ANY ELEMENT of the `# reservoir`
    # line (load_IC, metadata field "reservoir"; that check comes before the
    # loader's own renormalization of a handoff element, which therefore
    # never sees a file with a metadata block).  So the previous iterate is
    # not reloaded as it stands: src/utils/map_state_to_grid.py carries every
    # element that moved onto the new ratio in one call (an initialization
    # seed, `mode=init certified=F`, the diffused He/H profile's shape kept),
    # on the same cell centers.  A seed with no reservoir line (an archived
    # state) is copied as it is; so is one already at these ratios.
    #
    # AND ONTO THIS ITERATION'S R0.  The `grid` metadata field is compared as
    # TEXT, and its R0 is the profile's radius at the matching level times
    # R_J, so it moves with the profile exactly as the reservoirs do (1.6e-9
    # from one iteration to the next, the cell centers in R_p unchanged). The
    # mapper copies the `# grid` line of its TARGET into the state it writes,
    # so the target is not the seed's own file but a copy of its header with
    # R0 rewritten. A move in R0 alone is reason enough to call the mapper.
    seed_state = os.path.join(seed_output, 'Hydro_ioniz' + seed_suffix)
    profile = os.path.join(iter_dir, cfg['profile_name'])
    prof_vals = profile_values_at_match(profile)
    moved = reservoir_moves(seed_state, profile_match_ratios(profile))
    R0_run = prof_vals['r']*RJ_CM if (prof_vals and 'r' in prof_vals) else None
    R0_seed = grid_R0_cm(seed_state)
    grid_moved = (R0_run is not None and R0_seed is not None
                  and meta_num(R0_run) != meta_num(R0_seed))
    if moved or grid_moved:
        mapper = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              'map_state_to_grid.py')
        target = seed_state
        if R0_run is not None:
            written = os.path.join(iter_dir, 'target_grid_Hydro_ioniz.txt')
            # None when the seed carries no "# grid" line at all (an archived
            # state): nothing is written and the seed's own file is the target,
            # which is what such a state is mapped against anyway.
            if write_target_grid_header(seed_state, written, R0_run):
                target = written
        cmd = [sys.executable, mapper, seed_output, target, out_dir, '--ic']
        for key, (old, new) in moved.items():
            cmd += ['--reservoir', key, '%.17g' % new]
        if moved:
            log('  seed: reservoir %s' % ', '.join(
                '%s %.9g -> %.9g' % (key, old, new)
                for key, (old, new) in moved.items()))
        if grid_moved:
            log('  seed: grid R0[cm] %s -> %s (the profile radius at the '
                'matching level times R_J)'
                % (meta_num(R0_seed), meta_num(R0_run)))
        log('  seed: %s' % ' '.join(cmd))
        with open(os.path.join(iter_dir, 'seed.log'), 'w') as fh:
            rc = subprocess.call(cmd, stdout=fh, stderr=subprocess.STDOUT)
        if rc != 0:
            log(tail_of(os.path.join(iter_dir, 'seed.log')))
            raise ClosureStop('the seed could not be carried onto this '
                              'iteration (%s; mapper exited %d)'
                              % (', '.join(['%s %.9g' % (key, new)
                                            for key, (_, new) in moved.items()]
                                           + (['grid R0 ' + meta_num(R0_run)]
                                              if grid_moved else [])), rc))
    else:
        for name in ('Hydro_ioniz', 'Ion_species'):
            shutil.copyfile(os.path.join(seed_output, name + seed_suffix),
                            os.path.join(out_dir, name + '_IC.txt'))

    inp = os.path.join(iter_dir, 'input.inp')
    shutil.copyfile(cfg['input_template'], inp)
    # The rung's own lines come first, so a configuration that states a
    # different route (`input_keys`) overrides the coupled JFNK defaults
    # rather than being overridden by them.
    route = cfg.get('wind_route','march')
    if route == 'march':
        log('  wind route march: stationary controls are not used; physics keys retained')
        extra = tuple(input_line_as_update(line) for line in cfg['input_keys'])
        extra = without_restart_composition(inp, extra)
        write_input_keys(inp, extra,
                         drop=INPUT_DROP if cfg['input_drop'] is None else tuple(cfg['input_drop']))
        write_input_keys(inp, (
            ('Load IC?','True'), ('Do only PP:','False'),
            ('Run mode:','phys'), ('Restart intent:','trajectory'),
            ('Reconstruction scheme:','WENO3'),
            ('CFL:',str(cfg['march_cfl'])),
            ('Marching snapshot interval:',str(cfg['march_snapshot_interval'])),
            ('Marching diagnostic interval:',str(cfg['march_diagnostic_interval'])),
            ), drop=('Solver','Resid tol','du_th','IC mode','Valve eps','Restart option change'))
        marching_profile_matches_input(cfg,inp)
        return march_escape_wind(cfg,iter_dir,out_dir,log,
            time.monotonic()-preparation_start if preparation_start is not None else 0.0)
    if route != 'jfnk':
        raise ClosureStop('wind_route must be march or jfnk')
    extra = tuple(input_line_as_update(line) for line in cfg['input_keys'])
    drop = INPUT_DROP if cfg['input_drop'] is None else tuple(cfg['input_drop'])
    extra = without_restart_composition(inp, extra)
    restart_composition = (((RESTART_COMPOSITION_LABEL + ':', 'loaded'),)
                           if continuation else ())
    write_input_keys(inp, extra + INPUT_JFNK + (
        ('Resid tol:', str(cfg['resid_tol'])),
        ('Lower atmosphere profile:', cfg['profile_name']),)
        + restart_composition, drop=drop)

    env = dict(os.environ)
    env.update({k: str(v) for k, v in cfg['exhale_env'].items()})
    env['OMP_NUM_THREADS'] = str(cfg['omp_num_threads'])

    runlog = os.path.join(iter_dir, 'run.log')
    log('  wind: solve start %s' % time.strftime('%H:%M:%S'))
    with open(runlog, 'w') as fh:
        rc = subprocess.call([cfg['exhale_bin']], cwd=iter_dir, env=env,
                             stdout=fh, stderr=subprocess.STDOUT)
    info = wind_solve_info(tail_of(runlog, 10**7))
    log('  wind: solve done rc=%d info=%s' % (rc, info))
    check_wind_dilution(cfg, iter_dir, log)
    # THE EXIT STATUSES OF A WRITTEN STATE (certification.f90): 0 certified or no claim; 2 converged, written, NOT
    # certified, a flag under the acceptance by the precision of the
    # observable (md/acceptance_by_observable_precision_20261009.md), not a
    # refusal; 3 the stationary solve failed (info /= 0), state written, which
    # the classification below handles as info /= 0. Any
    # other status is an error of the run.
    if rc not in WRITTEN_STATE_STATUSES:
        log(tail_of(runlog))
        raise ClosureStop('EXHALE exited %d without writing a state; see %s'
                          % (rc, runlog))
    if rc == 2 and not state_written_in_full(runlog):
        log(tail_of(runlog))
        raise ClosureStop('EXHALE exited 2 without the certification\'s '
                          'closing line (a runtime error); see %s' % runlog)
    if rc == 2:
        log('  wind: converged but NOT certified (exit 2): carried as a flag')
    # HOW THE SOLVE ENDED, CLASSIFIED BEFORE ANYTHING IS DECIDED ON IT, BY
    # THE SAME RULE THE CATALOG RUNNER USES.  That rule is written once, in
    # the policy block of LHS1140b/models/run_case.sh, and is SOURCED here
    # (RUN_CASE_POLICY_ONLY=1 defines it and returns) rather than restated in
    # Python: two readings of the same log lines would be two rules, and the
    # one thing item D8 established is that the ending decides the
    # continuation, so the ending cannot be read two ways.
    #
    # THE CONTINUATION IN THE PSEUDO-TIME START addresses ONE ending,
    # `hydrodynamic_refusal` (item L4e): a stationary solve that ends
    # refused from a state already close leaves the pseudo-time at its start
    # value, and the same state restarted at PTC_DTAU0_CONTINUATION reaches
    # its root in a few Newton iterations, while a raw seed at that value
    # fails.  It addresses no other: a composition refusal already has the
    # stationary wind the solve found, and raising the pseudo-time start
    # cannot move the element relaxation (MEASURED in item L34c on
    # molecular_scalar_gj1132_wellmixed/HeH0.083, where the continuation took
    # the gated carrier row from 4.13e-02 back to 7.37e-02); a state that is
    # absent or not finite is not a state to restart from.
    #
    # The first solve is kept whole, as the runner keeps it: `solve_<n>/` with
    # its own `output/`, its log and a one-line `ENDING`.
    ending, reason, addressed = classify_solve_ending(
        runlog, out_dir, env, log)
    log('  wind: the solve ended %s: %s' % (ending, reason))
    if info != 0 and addressed:
        dtau0 = str(cfg.get('dtau0_continuation', '1.0e8'))
        kept = keep_solve_generation(
            iter_dir, '%s at dtau0=%s: %s'
            % (ending, env.get('EXHALE_PTC_DTAU0', '(unset)'), reason), log)
        log('  wind: the pseudo-time continuation addresses this ending; the '
            'written state of %s is reloaded at EXHALE_PTC_DTAU0=%s'
            % (os.path.basename(kept), dtau0))
        os.makedirs(out_dir, exist_ok=True)
        copy_solved_state_to_ic(os.path.join(kept, 'output'), out_dir)
        env2 = dict(env)
        env2['EXHALE_PTC_DTAU0'] = dtau0
        with open(runlog, 'w') as fh:
            rc = subprocess.call([cfg['exhale_bin']], cwd=iter_dir, env=env2,
                                 stdout=fh, stderr=subprocess.STDOUT)
        info = wind_solve_info(tail_of(runlog, 10**7))
        ending, reason, _ = classify_solve_ending(runlog, out_dir, env, log)
        log('  wind: continuation done rc=%d info=%s, ended %s: %s'
            % (rc, info, ending, reason))
        if rc not in WRITTEN_STATE_STATUSES:
            log(tail_of(runlog))
            raise ClosureStop('EXHALE continuation exited %d; see %s'
                              % (rc, runlog))
    elif info != 0:
        log('  wind: the pseudo-time continuation addresses '
            'hydrodynamic_refusal and nothing else, so none is taken')
    # A COMPOSITION REFUSAL CARRIED AS A FLAG (opt-in, configuration key
    # `accept_composition_refusal`).  The ending
    # class is the one rule of run_case.sh: the three hydrodynamic rows are
    # inside their tolerances and only composition rows refuse the state.
    # Under the acceptance by the precision of the observable
    # (md/acceptance_by_observable_precision_20261009.md) the certification is a diagnostic, so such a state is
    # carried with the refusal recorded, and its use for an observable needs
    # the continuation-stability check (A1) of that note, which the caller
    # makes.  Every other failed ending still stops the closure.
    if (info != 0 or rc == 3) and ending == 'composition_refusal' \
            and cfg.get('accept_composition_refusal', False):
        log('  wind: NOT CERTIFIED, composition refusal carried as a flag '
            '(accept_composition_refusal): %s' % reason)
        with open(os.path.join(iter_dir, 'WIND_FLAG'), 'w') as fh:
            fh.write('composition_refusal rc=%d info=%s: %s\n'
                     % (rc, info, reason))
    elif info != 0 or rc == 3:
        log(tail_of(runlog))
        raise ClosureStop('the stationary solve failed (rc=%d, info=%s); '
                          'see %s' % (rc, info, runlog))

    # post-processing pass on the solved state
    copy_solved_state_to_ic(out_dir, out_dir)
    # The advection-corrected profiles are wanted, not another solve. The
    # stationary evaluation measures the saved state as loaded (from its
    # exact code-unit file), takes no step, writes the state with the
    # certificate of that measurement and derives the `_adv` profiles and
    # the mass-loss line from it; its exit status is 2 when the state
    # claimed to be stationary and the measurement refuses it.
    write_input_keys(inp, (('Do only PP:', 'False'),
                           ('Restart intent:', 'stationary evaluate')),drop=('Solver',))
    # The post-processing pass runs WITHOUT the PTC variables, exactly as
    # `finish_case.sh` does (there they are set inline on the JFNK command
    # alone).  With EXHALE_PTC=1 still set the binary re-enters the steady
    # solver and stops before writing the advection-corrected profiles, so
    # `*_adv.txt` and the mass-loss rate never appear.
    pp_env = {k: v for k, v in env.items()
              if not k.startswith('EXHALE_PTC')}
    pplog = os.path.join(iter_dir, 'pp.log')
    with open(pplog, 'w') as fh:
        rc = subprocess.call([cfg['exhale_bin']], cwd=iter_dir, env=pp_env,
                             stdout=fh, stderr=subprocess.STDOUT)
    log('  wind: post-processing pass rc=%d' % rc)
    if rc == 2 and state_written_in_full(pplog):
        log('  wind: the evaluated state is NOT certified (exit 2): carried'
            ' as a flag')
    elif rc == 2:
        rc = -2   # a runtime error: refused below
    if rc not in (0, 2):
        log(tail_of(pplog))
        raise ClosureStop('the post-processing pass exited %d; see %s'
                          % (rc, pplog))
    return out_dir, info, log10_mass_loss_rate(pplog)


def log10_mass_loss_rate(pplog):
    """`Log10 of steady-state Mdot = ... g/s` from the post-processing log."""
    try:
        with open(pplog, errors='replace') as fh:
            text = fh.read()
    except OSError:
        return float('nan')
    hits = re.findall(r'steady-state Mdot\s*=\s*([-\d.EDed+]+)', text)
    if not hits:
        return float('nan')
    try:
        return float(hits[-1].replace('D', 'E').replace('d', 'e'))
    except ValueError:
        return float('nan')


# --------------------------------------------------------------------------
# The iteration record
# --------------------------------------------------------------------------

HISTORY_COLUMNS = ('k trial_F_H trial_F_He meas_F_H meas_F_He eps_H eps_He'
                   ' omega window_used window_spread_H window_spread_He'
                   ' HeH_match log10_Mdot solution_id exhale_info')

ENERGY_HISTORY_COLUMNS = ' F_cond_trial F_cond_meas T_match'

SPLIT_HISTORY_COLUMNS = ' trial_F_H2 meas_F_H2 eps_H2'

HISTORY_HEADER = (
    '# EXHALE elemental-flux closure history\n'
    '# exhale_info is route status: march 0 means profile acceptance, not a stationary root\n'
    '# fluxes [g/s], eps and spreads [-], HeH_match = He/H number ratio at'
    ' the match\n'
    '# window_used: overlap = the match window; steady = the far field,'
    ' substituted with the reason recorded in closure.log\n'
    '# columns: ' + HISTORY_COLUMNS + '\n')


def history_path(case_dir):
    return os.path.join(case_dir, 'closure_history.txt')


def append_history_row(case_dir, row, exact=False):
    path = history_path(case_dir)
    new = not os.path.isfile(path)
    energy = 'F_cond_trial' in row
    split = 'trial_F_H2' in row
    import io
    from contextlib import nullcontext
    buffer=io.StringIO() if exact else None
    with (nullcontext(buffer) if exact else open(path, 'a')) as fh:
        if new:
            header = HISTORY_HEADER
            if energy:
                header = header.replace(
                    HISTORY_COLUMNS, HISTORY_COLUMNS + ENERGY_HISTORY_COLUMNS)\
                    .replace('# window_used', '# F_cond [erg cm^-2 s^-1],'
                             ' positive into the column; T_match [K]\n'
                             '# window_used')
            if split:
                # the split columns follow the energy columns, which hold
                # nan where the energy coupling is off
                header = header.replace(
                    '# columns: ' + HISTORY_COLUMNS
                    + (ENERGY_HISTORY_COLUMNS if energy else ''),
                    '# columns: ' + HISTORY_COLUMNS
                    + ENERGY_HISTORY_COLUMNS + SPLIT_HISTORY_COLUMNS)\
                    .replace('# window_used', '# F_H2 [g/s of the hydrogen'
                             ' nuclei H2 carries through the matching'
                             ' surface], eps_H2 on max(|F_H2|, |F_H|) measured\n'
                             '# window_used')
            fh.write(header)
        if exact:
            numeric=('trial_F_H','trial_F_He','meas_F_H','meas_F_He','eps_H','eps_He','omega')
            fields=[str(row['k'])]+[format(row[key],'.17E') for key in numeric]
            fields += [row['window_used']]+[format(_or_nan(row[key]),'.17E') for key in ('window_spread_H','window_spread_He')]
            fields += [format(row['HeH_match'],'.17E'),format(row['log10_Mdot'],'.17E'),str(row['solution_id']),str(row['exhale_info'])]
            if energy:fields += [format(row[key],'.17E') for key in ('F_cond_trial','F_cond_meas','T_match')]
            elif split:fields += ['nan','nan','nan']
            if split:fields += [format(row[key],'.17E') for key in ('trial_F_H2','meas_F_H2','eps_H2')]
            fh.write(' '.join(fields)+'\n')
        else:
            fh.write('%4d %18.10E %18.10E %18.10E %18.10E %12.5E %12.5E'
                     ' %8.4f %-8s %12.5E %12.5E %14.7E %8.3f %s %s'
                     % (row['k'], row['trial_F_H'], row['trial_F_He'],
                        row['meas_F_H'], row['meas_F_He'],
                        row['eps_H'], row['eps_He'], row['omega'],
                        row['window_used'], _or_nan(row['window_spread_H']),
                        _or_nan(row['window_spread_He']), row['HeH_match'],
                        row['log10_Mdot'], row['solution_id'],
                        row['exhale_info']))
            if energy:
                fh.write(' %14.7E %14.7E %10.4f' % (row['F_cond_trial'],
                                                   row['F_cond_meas'],
                                                   row['T_match']))
            elif split:
                # the split columns sit after the energy columns; without the
                # energy coupling they are written in their place
                fh.write(' %14s %14s %10s' % ('nan', 'nan', 'nan'))
            if split:
                fh.write(' %18.10E %18.10E %12.5E' % (row['trial_F_H2'],
                                                     row['meas_F_H2'],
                                                     row['eps_H2']))
            fh.write('\n')
    if exact:
        import tempfile
        existing=''
        if not new:
            with open(path) as fh:existing=fh.read()
            if existing and not existing.endswith('\n'):raise ClosureStop('incomplete closure history; records retained')
        fd,tmp=tempfile.mkstemp(prefix='.closure_history.',dir=case_dir,text=True)
        try:
            with os.fdopen(fd,'w') as fh:
                fh.write(existing+buffer.getvalue());fh.flush();os.fsync(fh.fileno())
            os.replace(tmp,path)
        finally:
            if os.path.exists(tmp):os.unlink(tmp)



def read_history(case_dir):
    """Completed iterations, for `--resume`.  A row exists only for an
    iteration whose chemistry, wind and measurement all finished."""
    path = history_path(case_dir)
    rows = []
    if not os.path.isfile(path):
        return rows
    with open(path) as fh:
        for line in fh:
            if line.lstrip().startswith('#') or not line.strip():
                continue
            f = line.split()
            if len(f) < 15:
                continue
            rows.append({'k': int(f[0]), 'trial_F_H': float(f[1]),
                         'trial_F_He': float(f[2]), 'meas_F_H': float(f[3]),
                         'meas_F_He': float(f[4]), 'eps_H': float(f[5]),
                         'eps_He': float(f[6]), 'omega': float(f[7]),
                         'window_used': f[8],
                         'window_spread_H': float(f[9]),
                         'window_spread_He': float(f[10]),
                         'HeH_match': float(f[11]),
                         'log10_Mdot': float(f[12]),
                         'solution_id': f[13], 'exhale_info': f[14]})
            if len(f) >= 18 and f[15] != 'nan':
                rows[-1].update(F_cond_trial=float(f[15]),
                                F_cond_meas=float(f[16]),
                                T_match=float(f[17]))
            if len(f) >= 21:
                rows[-1].update(trial_F_H2=float(f[18]),
                                meas_F_H2=float(f[19]),
                                eps_H2=float(f[20]))
    return rows


class ClosureStop(Exception):
    """A condition the closure records and stops on.  Nothing is retried
    silently: every one of these means the next iterate would be built on a
    solution that does not exist."""


def open_narrative(case_dir):
    fh = open(os.path.join(case_dir, 'closure.log'), 'a')

    def log(msg):
        stamp = time.strftime('%Y-%m-%d %H:%M:%S')
        for line in str(msg).splitlines() or ['']:
            fh.write('%s  %s\n' % (stamp, line))
        fh.flush()
        print(msg)
        sys.stdout.flush()
    return log, fh


# --------------------------------------------------------------------------
# The loop
# --------------------------------------------------------------------------

def iteration_directory(case_dir, k):
    return os.path.join(case_dir, 'k%02d' % k)


def measure_iteration(iter_dir, tol, log, wind_route='jfnk'):
    """Read the resolved configuration of a finished wind solution and
    reduce it to one flux per element, saying which window supplied it."""
    keys, path = read_resolved_configuration(iter_dir)
    log('  measurement read from %s' % path)
    lacking = missing_keys(keys, PROVENANCE_KEYS)
    if wind_route == 'march':
        meas, note, lacking_flux = marching_flux_window(keys,tol)
    elif wind_route == 'jfnk':
        meas, note, lacking_flux = select_flux_window(keys,tol)
    else:
        raise ClosureStop('wind_route must be march or jfnk')
    if lacking or lacking_flux:
        log('  keys absent from this EXHALE_resolved.out (an older EXHALE'
            ' writes only the E1 set): ' + ', '.join(lacking + lacking_flux))
    if meas is None:
        window='the r >= 2 R_p flux window is not usable' if wind_route=='march' else 'neither flux window is usable'
        raise ClosureStop(window+': %s. The closure is UNRESOLVED on this configuration.' % note)
    log('  ' + note)
    log('  ' + meas.describe())
    return keys, meas


def conducted_flux_of_run(keys):
    """The heat the wind conducted into the lower atmosphere through its
    base face [erg cm^-2 s^-1, positive into the column], as the run wrote
    it (heat_conducted_into_lower_atmosphere, viscous_conduction.f90); None
    when the run did not measure it."""
    if keys.get('base_conduction_state') != 'measured':
        return None
    return real_key(keys, 'base_conductive_flux_cgs')


def matching_level_temperature(profile):
    vals = profile_values_at_match(profile)
    return float(vals['T']) if vals and 'T' in vals else float('nan')


def conducted_flux_residual(trial, measured):
    """|F_meas - F_trial| / |F_meas| of the conducted base heat flux.

    inf when either value is missing or non-finite, or when the measured
    flux is zero and the trial is not; 0 when both are exactly zero, which
    is a legitimate fixed point (no heat conducted into the column) and
    must be acceptable like any other exact agreement."""
    if trial is None or measured is None or not np.isfinite(trial) or \
            not np.isfinite(measured):
        return float('inf')
    if measured == 0.0:
        return 0.0 if trial == 0.0 else float('inf')
    return abs(measured - trial)/abs(measured)


def hydrogen_in_h2_of_run(keys):
    """The hydrogen nuclei H2 carries through the wind's base face [g/s,
    outward positive]: base_face_H2_flux_cgs [molecules cm^-2 s^-1] times
    two nuclei, the face area 4 pi base_face_radius_cm^2 and the hydrogen
    mass the chemistry turns the number back into nuclei with
    (lower_profile_schema ATOMIC_WEIGHT['H'] MAMU).  None when the run did
    not measure it (no H2 transport against a stated base partition)."""
    if keys.get('base_face_carrier_state') != 'measured':
        return None
    phi = real_key(keys, 'base_face_H2_flux_cgs')
    rf = real_key(keys, 'base_face_radius_cm')
    if phi is None or rf is None:
        return None
    return phi*2.0*4.0*np.pi*rf*rf*sch.ATOMIC_WEIGHT['H']*sch.MAMU


def hydrogen_split_residual(measured_H2, trial_H2, measured_H):
    """|F_H2,meas - Phi_H2| / max(|F_H2,meas|, |F_H,meas|) (module docstring:
    the H2 flux is the scale; the net hydrogen flux where it is larger)."""
    if measured_H2 is None or trial_H2 is None or measured_H is None or \
            not np.isfinite(measured_H2) or not np.isfinite(trial_H2) or \
            not np.isfinite(measured_H):
        return float('inf')
    scale = max(abs(measured_H2), abs(measured_H))
    if scale == 0.0:
        return float('inf')
    return abs(measured_H2 - trial_H2)/scale


def run_closure(case_dir, cfg, phi_H, phi_He, omega, tol, kmax, seed,
                resume, log, fcond=None, phi_H2=None):
    # phi_H2: the hydrogen the chemistry's top is asked to pass on H2 [g/s];
    # None leaves the chemistry its own rule (everything on H2) until a wind
    # solution states the split.
    energy = bool(cfg.get('energy_coupling'))
    omega_E = float(cfg.get('energy_coupling_omega', 0.5))
    T_tol = float(cfg.get('T_match_tol', 6.0))
    T_match_prev = None
    if cfg.get('wind_route','march')=='march' and not resume and os.path.isfile(history_path(case_dir)):
        raise ClosureStop('existing closure history requires --resume')
    history = read_history(case_dir) if resume else []
    k0 = 0
    eps_prev = None
    eps_H = eps_He = float('nan')
    if history:
        last = history[-1]
        if (last['window_used'] not in ('overlap', 'steady') or
                any(not np.isfinite(last[key]) or last[key] < 0.0 or
                    last[key] > tol for key in
                    ('window_spread_H', 'window_spread_He')) or
                any(not np.isfinite(last[key]) for key in
                    ('trial_F_H', 'trial_F_He', 'meas_F_H', 'meas_F_He',
                     'eps_H', 'eps_He'))):
            raise ClosureStop('the last history row has no resolved H and He'
                              ' flux measurement at the requested tolerance')
        saved_dir = iteration_directory(case_dir, last['k'])
        if cfg.get('wind_route','march')=='march':
            verify_marching_acceptance(saved_dir,cfg)
        _, saved_meas = measure_iteration(saved_dir, tol, log, cfg.get('wind_route','march'))
        if (saved_meas.window != last['window_used'] or
                not np.isclose(saved_meas.F_H, last['meas_F_H'], rtol=1e-9,
                               atol=0.0) or
                not np.isclose(saved_meas.F_He, last['meas_F_He'], rtol=1e-9,
                               atol=0.0)):
            raise ClosureStop('the last history row does not match the saved'
                              ' wind flux measurement')
        k0 = last['k'] + 1
        omega = relaxation_after(last['omega'],
                                 max(last['eps_H'], last['eps_He']),
                                 (max(history[-2]['eps_H'],
                                      history[-2]['eps_He'])
                                  if len(history) > 1 else None))
        eps_prev = max(last['eps_H'], last['eps_He'])
        phi_H = damped_picard_flux_update(last['trial_F_H'],
                                          last['meas_F_H'], omega)
        phi_He = damped_picard_flux_update(last['trial_F_He'],
                                           last['meas_F_He'], omega)
        if energy:
            if 'F_cond_trial' not in last:
                raise ClosureStop('resume with energy_coupling on, but the'
                                  ' history carries no F_cond columns')
            fcond = damped_picard_flux_update(last['F_cond_trial'],
                                              last['F_cond_meas'], omega_E)
            T_match_prev = last['T_match']
        if 'trial_F_H2' in last and np.isfinite(last['meas_F_H2']):
            phi_H2 = damped_picard_flux_update(last['trial_F_H2'],
                                               last['meas_F_H2'], omega)
        log('resume: %d completed iterations, continuing at k=%d with'
            ' omega=%.4f, Phi_H=%.6E, Phi_He=%.6E'
            % (len(history), k0, omega, phi_H, phi_He)
            + (', F_cond=%.6E' % fcond if energy else ''))
        T_ok = (not energy or (len(history) > 1 and abs(
            last['T_match'] - history[-2]['T_match']) < T_tol and
            conducted_flux_residual(last['F_cond_trial'],
                                    last['F_cond_meas']) <= tol))
        split_ok = ('eps_H2' not in last or last['eps_H2'] <= tol)
        if eps_prev <= tol and T_ok and split_ok:
            log('resume: the last recorded residual %.3G already meets'
                ' tol=%.3G; nothing to do.' % (eps_prev, tol))
            return 0
        eps_H, eps_He = last['eps_H'], last['eps_He']

    # k_max = 8 means eight iterations, k = 0 .. k_max-1 (design section 6.2).
    for k in range(k0, kmax):
        iter_dir = iteration_directory(case_dir, k)
        marching=cfg.get('wind_route','march')=='march'
        trial=dict(k=k,Phi_H=phi_H,Phi_He=phi_He,F_cond=(fcond if energy else None),
                   Phi_H2=phi_H2,omega=omega,energy_coupling=energy)
        resume_marching=False
        if os.path.isdir(iter_dir) and marching:
            resume_marching=os.path.isfile(os.path.join(iter_dir,'march_run','case_manifest.txt'))
            if not resume_marching and os.path.exists(os.path.join(iter_dir,'march_run','journal.txt')):
                raise ClosureStop('march journal exists but setup manifest is missing; records retained')
            if resume_marching or os.path.exists(os.path.join(iter_dir,'march_iteration_trial.json')):
                marching_trial_record(iter_dir,trial,verify=True)
        if os.path.isdir(iter_dir) and not resume_marching:
            stale = iter_dir + '.incomplete.%d' % time.time_ns()
            os.rename(iter_dir, stale)
            log('k=%d: setup not completed; unrecorded preparation was preserved at %s' % (k,stale))
        if not resume_marching:
            os.makedirs(os.path.join(iter_dir,'output'))
            if marching:marching_trial_record(iter_dir,trial)
        log('k=%d: Phi_H = %.6E g/s, Phi_He = %.6E g/s, omega = %.4f'
            % (k, phi_H, phi_He, omega)
            + (', F_cond = %.6E erg/cm2/s, omega_E = %.4f' % (fcond, omega_E)
               if energy else ''))

        if phi_H2 is not None:
            log('  hydrogen split at the matching surface: Phi_H2 = %.6E g/s'
                ' on H2, %.6E g/s on atomic H'
                % (phi_H2, phi_H - phi_H2))
        else:
            log('  hydrogen split at the matching surface: not stated yet,'
                ' the chemistry puts the elemental flux on H2')
        if resume_marching:
            profile=os.path.join(iter_dir,cfg['profile_name'])
            _,info,log10_mdot=march_escape_wind(cfg,iter_dir,os.path.join(iter_dir,'output'),log,resume=True)
        else:
            if marching:remaining_marching_case_budget(case_dir)
            preparation_start=time.monotonic()
            profile = solve_photochemical_lower_profile(
                cfg, iter_dir, k, phi_H, phi_He, log,
                fcond=(fcond if energy else None), phi_H2=phi_H2)
    
            # --seed seeds iteration 0 only. A resumed closure continues from the
            # state of its last completed iteration: the launch scripts pass
            # --seed on every start, and taking it at k0 > 0 restarted every
            # resumed iteration from the iteration-0 seed instead (found
            # 2026-10-29 on He/H 1.2 s = 1.28 k01 and He/H 5 s = 1.4 k03 of the
            # EUV-match scan, md/lowheh_newbinary_failure_20261029.md).
            seed_output = seed if k == 0 and seed else \
                os.path.join(iteration_directory(case_dir, k - 1), 'output')
            if not os.path.isdir(seed_output):
                raise ClosureStop('seed directory %s does not exist'
                                  % seed_output)
            log('  seed: %s' % seed_output)
            _, info, log10_mdot = solve_escape_wind(cfg, iter_dir, seed_output,
                                                    log, preparation_start=preparation_start,
                                                    continuation=False)
            # NOT continuation=(k >= 1) in this version: "Restart composition:
            # loaded" has not been demonstrated on a same-case k01 of v1.10
            # (the only stored v1.10 sequences, written by an older binary,
            # carry a ghost partition 3.5 times off the present ghost, so
            # loaded falls back to the blend there; the standalone hot-Uranus
            # reload with the partition kept failed once with info 2).  The
            # closure therefore writes no such key; the key is available in
            # input.inp of a run made by hand, not through this closure
            # (EXHALE_v1.20/scratch_composition_carryover_20261126,
            # DIAGNOSIS_20261126.txt section 9).

        keys, meas = measure_iteration(iter_dir, tol, log, cfg.get('wind_route','march'))
        eps_H = elemental_flux_residual(meas.F_H, phi_H)
        eps_He = elemental_flux_residual(meas.F_He, phi_He)
        eps = max(eps_H, eps_He)
        log('  residuals (undamped): eps_H = %.4G, eps_He = %.4G' %
            (eps_H, eps_He))

        heh = real_key(keys, 'HeH_number_ratio')
        row_energy = {}
        if energy:
            fmeas = conducted_flux_of_run(keys)
            if fmeas is None:
                raise ClosureStop(
                    'energy_coupling is on, but %s carries no measured'
                    ' base_conductive_flux_cgs (an EXHALE that does not write'
                    ' it, or Conduction off)' % iter_dir)
            T_match = matching_level_temperature(profile)
            dT_match = (abs(T_match - T_match_prev)
                        if T_match_prev is not None else float('inf'))
            log('  energy: F_cond trial %.6E, measured %.6E erg/cm2/s'
                ' (into the column); T_match = %.3f K, change %s'
                % (fcond, fmeas, T_match,
                   '%.3f K' % dT_match if T_match_prev is not None
                   else 'n/a (first iterate)'))
            row_energy = dict(F_cond_trial=fcond, F_cond_meas=fmeas,
                              T_match=T_match)
        # The hydrogen the wind passes through its base face on H2.
        F_H2_meas = hydrogen_in_h2_of_run(keys)
        trial_H2 = phi_H2 if phi_H2 is not None else phi_H
        eps_H2 = 0.0
        if F_H2_meas is not None:
            eps_H2 = hydrogen_split_residual(F_H2_meas, trial_H2, meas.F_H)
            log('  hydrogen split: H2 carries %.6E g/s of the wind\'s base'
                ' face hydrogen flux (atomic H %.6E g/s), trial %.6E;'
                ' eps_H2 = %.4G'
                % (F_H2_meas, meas.F_H - F_H2_meas, trial_H2, eps_H2))
            row_energy.update(trial_F_H2=trial_H2, meas_F_H2=F_H2_meas,
                              eps_H2=eps_H2)
        else:
            log('  hydrogen split: this wind writes no base face H2 flux;'
                ' the chemistry keeps its own rule')
        append_history_row(case_dir, dict({
            'k': k, 'trial_F_H': phi_H, 'trial_F_He': phi_He,
            'meas_F_H': meas.F_H, 'meas_F_He': meas.F_He,
            'eps_H': eps_H, 'eps_He': eps_He, 'omega': omega,
            'window_used': meas.window,
            'window_spread_H': meas.spread_H,
            'window_spread_He': meas.spread_He,
            'HeH_match': heh if heh is not None else float('nan'),
            'log10_Mdot': log10_mdot,
            'solution_id': keys.get('lower_profile_solution_id', 'unknown'),
            'exhale_info': str(info)}, **row_energy), exact=(cfg.get('wind_route','march')=='march'))

        # Section 6.2's honesty rule.  The flux is only defined to within its
        # own radial spread, so a window whose spread exceeds the tolerance
        # cannot decide a residual at that tolerance whatever the residual
        # comes out to be: the closure is unresolved on this configuration
        # and says so, rather than converging on a number it cannot resolve.
        # This is a statement about the WINDOW, not about the iterate, so it
        # is tested every iteration and independently of how far eps is.
        if not flux_window_resolved(meas, tol):
            raise ClosureStop(
                'UNRESOLVED on this configuration: the %s window that'
                ' supplied the flux has a radial spread %.3G above tol %.3G'
                ' (F_H spread %.3G, F_He spread %.3G), so a %.3G residual'
                ' cannot be decided on it. The measured fluxes are'
                ' F_H = %.6E, F_He = %.6E g/s.'
                % (meas.window, meas.spread, tol, _or_nan(meas.spread_H),
                   _or_nan(meas.spread_He), tol, meas.F_H, meas.F_He))

        # The conducted heat flux is a fixed-point variable of the coupled
        # problem exactly as the elemental fluxes are, so its own residual
        # |F_meas - F_trial|/F_meas is held to the same tolerance; the
        # T_match test alone measures the column's response, not whether
        # the flux the column was solved under is the flux the wind returns.
        eps_E = conducted_flux_residual(fcond, fmeas) if energy else 0.0
        T_ok = (not energy) or (dT_match < T_tol and eps_E <= tol)
        if eps_H2 > tol:
            T_ok = False
            log('  the hydrogen split does not meet tol (eps_H2 %.4G against'
                ' %.4G): continuing' % (eps_H2, tol))
        if eps <= tol and not T_ok:
            log('  the elemental fluxes meet tol; the energy coupling does'
                ' not (T_match moved %.3f K against %.3G K, conducted-flux'
                ' residual %.4G against %.4G): continuing'
                % (dT_match, T_tol, eps_E, tol))
        if eps <= tol and T_ok:
            log('CONVERGED at k=%d: max residual %.4G <= tol %.4G'
                % (k, eps, tol)
                + ('; T_match moved %.3f K < %.3G K; conducted-flux residual'
                   ' %.4G <= %.4G' % (dT_match, T_tol, eps_E, tol)
                   if energy else ''))
            log('  elemental fluxes at the match: F_H = %.6E g/s,'
                ' F_He = %.6E g/s; He/H = %s; log10 Mdot = %.3f'
                % (meas.F_H, meas.F_He, heh, log10_mdot))
            return 0

        omega = relaxation_after(omega, eps, eps_prev)
        eps_prev = eps
        phi_H = damped_picard_flux_update(phi_H, meas.F_H, omega)
        phi_He = damped_picard_flux_update(phi_He, meas.F_He, omega)
        if F_H2_meas is not None:
            phi_H2 = damped_picard_flux_update(trial_H2, F_H2_meas, omega)
        if energy:
            fcond = damped_picard_flux_update(fcond, fmeas, omega_E)
            T_match_prev = T_match

    raise ClosureStop(
        'k_max = %d iterations (k = 0 .. %d) exhausted without convergence;'
        ' last residuals eps_H = %.4G, eps_He = %.4G against tol = %.4G.'
        ' The history is %s.'
        % (kmax, kmax - 1, eps_H, eps_He, tol, history_path(case_dir)))


def report_measurement_only(run_dir, tol, output_dir='output'):
    """`--dry-run`: the reading and measurement path against an existing
    EXHALE run directory.  Nothing is executed."""
    keys, path = read_resolved_configuration(run_dir, output_dir)
    print('read %s (%d keys)' % (path, len(keys)))
    lacking = missing_keys(keys, PROVENANCE_KEYS + OVERLAP_KEYS + STEADY_KEYS)
    if lacking:
        print('keys absent from this file (an older EXHALE writes only the'
              ' E1 set):')
        for k in lacking:
            print('   %s' % k)
    else:
        print('every key the closure reads is present.')
    for k in PROVENANCE_KEYS:
        if k in keys:
            print('  %-28s %s' % (k, keys[k]))
    meas, note, _ = select_flux_window(keys, tol)
    print('window selection: ' + note)
    fc = conducted_flux_of_run(keys)
    print('conductive flux into the lower atmosphere: %s'
          % ('%.6E erg/cm2/s' % fc if fc is not None
             else 'not measured by this run'))
    if meas is None:
        print('RESULT: neither window is usable; the closure would report'
              ' UNRESOLVED on this run.')
        return 1
    print('RESULT: ' + meas.describe())
    trial_H = real_key(keys, 'lower_profile_trial_flux_H') or 0.0
    trial_He = real_key(keys, 'lower_profile_trial_flux_He') or 0.0
    print('residuals against the trial fluxes of this run:'
          ' eps_H = %.4G, eps_He = %.4G'
          % (elemental_flux_residual(meas.F_H, trial_H),
             elemental_flux_residual(meas.F_He, trial_He)))
    return 0


def main():
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('case_dir', nargs='?',
                    help='directory the iteration subdirectories and the'
                         ' records are written to; with --dry-run, an'
                         ' existing EXHALE run directory to read')
    ap.add_argument('--phi0-H', type=float, default=None,
                    help='initial trial elemental H flux [g/s]')
    ap.add_argument('--phi0-He', type=float, default=0.0,
                    help='initial trial elemental He flux [g/s] (default 0)')
    ap.add_argument('--phi0-H2', type=float, default=None,
                    help='initial trial hydrogen carried by H2 through the'
                         ' matching surface [g/s of hydrogen nuclei];'
                         ' default: none stated until the first wind'
                         ' solution states it (the chemistry then puts the'
                         ' elemental flux on H2)')
    ap.add_argument('--omega', type=float, default=0.5,
                    help='initial under-relaxation (default 0.5; halved on'
                         ' any iteration whose residual fails to fall,'
                         ' floor 0.125)')
    ap.add_argument('--tol', type=float, default=0.05,
                    help='convergence tolerance on the undamped residual'
                         ' (default 0.05, the measured reproducibility'
                         ' floor of design section 6.2)')
    ap.add_argument('--kmax', type=int, default=8,
                    help='iteration limit (default 8)')
    ap.add_argument('--seed', default=None,
                    help='converged output/ directory seeding iteration 0')
    ap.add_argument('--config', default=None,
                    help='JSON with the fixed part of both command lines')
    ap.add_argument('--fcond0', type=float, default=None,
                    help='with energy_coupling on: the first trial'
                         ' conductive flux into the column [erg cm^-2 s^-1];'
                         ' default is base_conductive_flux_cgs of the seed\'s'
                         ' run directory (the parent of --seed)')
    ap.add_argument('--resume', action='store_true',
                    help='continue from the last completed iteration')
    ap.add_argument('--output-dir', default='output',
                    help='output directory to read with --dry-run')
    ap.add_argument('--dry-run', action='store_true',
                    help='read and measure an existing run directory only')
    ap.add_argument('--print-config-template', action='store_true',
                    help='write a configuration template to stdout and exit')
    a = ap.parse_args()

    if a.print_config_template:
        sys.stdout.write(CONFIG_TEMPLATE)
        return 0
    if not a.case_dir:
        ap.error('case_dir is required')
    if a.dry_run:
        return report_measurement_only(a.case_dir, a.tol, a.output_dir)

    if a.phi0_H is None:
        ap.error('--phi0-H is required')
    if not a.config:
        ap.error('--config is required: the planet constants and both fixed'
                 ' command lines live there, not in this file'
                 ' (--print-config-template writes one)')
    cfg = read_configuration(a.config)
    for key in ('exhale_bin', 'input_template'):
        if not cfg.get(key):
            raise SystemExit('config lacks %s' % key)
        if not os.path.isfile(cfg[key]):
            raise SystemExit('config %s = %s does not exist'
                             % (key, cfg[key]))
    if a.seed and not os.path.isdir(a.seed):
        raise SystemExit('--seed %s does not exist' % a.seed)
    if not a.resume and not a.seed:
        raise SystemExit('--seed is required for iteration 0')

    os.makedirs(a.case_dir, exist_ok=True)
    log, fh = open_narrative(a.case_dir)
    log('=' * 70)
    log('elemental-flux closure in %s' % os.path.abspath(a.case_dir))
    log('Phi_H(0) = %.6E g/s, Phi_He(0) = %.6E g/s, omega = %.3f,'
        ' tol = %.3G, kmax = %d'
        % (a.phi0_H, a.phi0_He, a.omega, a.tol, a.kmax))
    log('config %s; EXHALE %s' % (os.path.abspath(a.config),
                                  cfg['exhale_bin']))
    log('chemistry interpreter %s (%s)'
        % (cfg['python'],
           'named by the config' if cfg['python_named_by_config']
           else "this driver's own interpreter"))
    fcond0 = a.fcond0
    if cfg.get('energy_coupling') and fcond0 is None and not a.resume:
        seed_run = os.path.dirname(os.path.abspath(a.seed))
        try:
            fcond0 = conducted_flux_of_run(
                read_resolved_configuration(seed_run)[0])
        except SystemExit:
            fcond0 = None
        if fcond0 is None:
            raise SystemExit('energy_coupling is on and neither --fcond0 nor'
                             ' a measured base_conductive_flux_cgs in %s'
                             ' gives the first trial flux' % seed_run)
    if cfg.get('energy_coupling'):
        log('energy coupling on: F_cond(0) = %s erg/cm2/s, omega_E = %.3f,'
            ' T_match_tol = %.3G K'
            % (('%.6E' % fcond0) if fcond0 is not None else 'from history',
               float(cfg['energy_coupling_omega']), float(cfg['T_match_tol'])))
    try:
        rc = run_closure(a.case_dir, cfg, a.phi0_H, a.phi0_He, a.omega,
                         a.tol, a.kmax, a.seed, a.resume, log, fcond=fcond0,
                         phi_H2=a.phi0_H2)
    except ClosureStop as exc:
        log('STOPPED: %s' % exc)
        rc = 1
    finally:
        fh.close()
    return rc


if __name__ == '__main__':
    sys.exit(main())
