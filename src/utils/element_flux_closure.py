#!/usr/bin/env python3
"""Elemental-flux closure between the photochemical lower atmosphere and the
EXHALE escape wind.

The wind route defaults to physical marching with a K=3 profile-band check.
A stationary solution is optional. The explicitly selected jfnk route
stops the iteration on a failed stationary solve and retains that solve's
files for inspection. The marching route uses its own profile acceptance
test and treats the stationary certificate as a diagnostic.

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

The stationary route measures the elemental flux in the overlap window
when that window exists and its H and He flux spreads meet tolerance.
A profile ending at the matching face has no such window. The driver then
uses the resolved steady far-field window and records the reason. The
2026-10-04 He/H 2.09 reference extended above the wind base and supplied
82 overlap faces between 1.00058 and 1.01892 R_p (update log stage 3 section 84).
The substitution is never silent.  Section 6.2's honesty rule stands: a
residual smaller than the spread of the window it was measured on is not a
converged closure, and is reported UNRESOLVED rather than converged.

Energy coupling (default equals wind_attenuated_starlight).  The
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

Wind radiation (wind_attenuated_starlight, default true). Iteration k
consumes the optical depth of wind k-1, with the seed's evaluated face at
k=0. A face must name the saved Hydro/Ion state and the lower profile
that source wind consumed. The adapter attenuates the continuum and H2
Lyman-Werner lines and records the fixed response in wind_face_response.npz;
Stellar H I Lyman-series and He I resonance lines remain unattenuated
through the wind in this treatment. The new wind's
face is evaluated on the same column response. The noncanceling weighted
L1 residual eps_rad must meet tol alongside the flux and temperature
conditions. Resume revalidates both source states and recomputes this
residual before returning success. Full face hashes, source pair hashes,
source directories and the response hash are recorded in the history.
True requires energy_coupling true and the solved climate (`--climate` in
adapter_args); read_configuration refuses either omission.
False passes no wind face and retains the unattenuated comparison.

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
(`--trial-flux-H`, `--trial-flux-He`, `--iteration`, and the preceding
`--wind-face-optical-depth` when enabled) are supplied here.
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
import signal
from pathlib import Path
import shutil
import subprocess
import sys
import time
from urllib.parse import quote, unquote

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lower_profile_schema as sch                       # noqa: E402
from wind_face_state import (FACE_LOG_RECORD, accepted_march_log_bytes,
                             canonical_profile_name, consumed_profile_identity, read_face_log_record,
                             verify_march_publication, wind_face_state,
                             verify_wind_face_state, write_face_log_record)
from radiation_response import RESULT_MARKER, REFUSAL_MARKER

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
  "input_template": "<EXHALE>/examples/18_lhs1140b_flux_closure/input_template.inp",
  "omp_num_threads": 12,
  "resid_tol": "1.0e-4",

  "input_keys_comment": "Optional. Whole input.inp lines added to every iteration's input, overriding the line already there and the driver's own defaults. The Spectrum file line gives the template's spectrum as an absolute path (the template names it relative to its own directory, which is not the iteration directory); keep it equal to --stellar-flux. This is how a rung is solved by a route other than the coupled JFNK below, e.g. [\"Well balanced: True\", \"Restart intent: stationary\", \"Solver: Newton\"] for the partitioned stationary route.",
  "input_drop_comment": "Optional. Replaces the keys dropped from the template (by default du_th, Solver and IC mode); name only what this route must not inherit.",
  "input_keys": ["Spectrum file: <EXHALE>/LHS1140b/sed/lhs1140_sed_gj1132_at_b.txt"],

  "exhale_env_comment": "The empty exhale_env and 12 threads shown here are march defaults. On wind_route jfnk, omit exhale_env to retain the PTC defaults; an explicit empty object disables them. The jfnk no-step evaluate input needs the reviewed binary that permits evaluate without Solver Newton.",
  "exhale_env": {},

  "energy_coupling_comment": "Defaults to wind_attenuated_starlight. True passes the wind's conductive base flux (EXHALE_resolved.out base_conductive_flux_cgs, damped by energy_coupling_omega) to the chemistry as --conducted-heat-flux, records F_cond and T_match, and requires |T_match(k) - T_match(k-1)| < T_match_tol [K] for convergence (6 K: update log stage 3 section 75). Needs an EXHALE that writes the flux and Conduction on.",
  "energy_coupling": true,
  "energy_coupling_omega": 0.5,
  "T_match_tol": 6.0,
  "wind_attenuated_starlight_comment": "Default true: use the preceding wind's checked face and require eps_rad <= tol. Needs a face-writing executable and the coupled adapter. False passes no face. Stellar H I Lyman-series and He I resonance lines stay unattenuated through the wind in both cases.",
  "wind_attenuated_starlight": true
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
    # The energy coupling (module docstring) has no fixed default here: a
    # config that omits energy_coupling takes the value of
    # wind_attenuated_starlight (resolve_coupling), so it is on by default.
    # Off leaves every command line and record as it was.
    'energy_coupling_omega': 0.5,
    # 6 K: the numerical EW target 0.0058 percent-angstrom over the measured
    # 1.0e-3 percent-angstrom per kelvin (update log stage 3, section 75).
    'T_match_tol': 6.0,
    # The lower energy balance needs the transmitted radiation and its
    # deposition, as discussed in md/literature_wind_attenuated_xray_heating_20261117.md.
    # User-selected default; False is the unattenuated comparison.
    'wind_attenuated_starlight': True,
}


def resolve_coupling(config):
    attenuation = config.get('wind_attenuated_starlight', CONFIG_DEFAULTS['wind_attenuated_starlight'])
    energy = config.get('energy_coupling', attenuation)
    if type(energy) is not bool or type(attenuation) is not bool:
        raise ValueError('energy_coupling and wind_attenuated_starlight require Boolean values')
    if attenuation and not energy:
        raise ValueError('Wind attenuation requires energy_coupling=true')
    return attenuation,energy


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
    if cfg.get('accept_composition_refusal', False) is not False:
        raise SystemExit('accept_composition_refusal must be false: a failed stationary wind ends the iteration')
    merged = dict(CONFIG_DEFAULTS)
    merged.update({k: v for k, v in cfg.items()
                   if not k.endswith('comment')})
    # Whether the interpreter was named here or defaulted is said in the
    # narrative: the interpreter decides which installed Photochem (and so
    # which chemistry) the adapter runs.
    merged['python_named_by_config'] = 'python' in cfg
    if not isinstance(merged['adapter_args'], list):
        raise SystemExit('adapter_args must be a list')
    try:
        attenuation,energy = resolve_coupling(cfg)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc
    merged.update(wind_attenuated_starlight=attenuation, energy_coupling=energy)
    if attenuation and '--climate' not in merged['adapter_args']:
        raise SystemExit('An attenuated closure requires the solved climate (--climate)')
    if any(str(arg).split('=', 1)[0] == '--wind-face-optical-depth'
           for arg in merged['adapter_args']):
        raise SystemExit('The closure selects --wind-face-optical-depth from its preceding wind; remove it from adapter_args')
    if merged['wind_route']=='march' and 'omp_num_threads' not in cfg:
        merged['omp_num_threads']=12
    if merged['wind_route'] not in ('march', 'jfnk'):
        raise SystemExit('wind_route must be march or jfnk')
    # One spelling rule for the profile path (canonical_profile_name), on
    # both routes and before any wind runs.
    try:canonical_profile_name(merged['profile_name'])
    except ValueError as exc:
        raise SystemExit('profile_name must be a relative path inside the run directory: '
                         +str(exc)) from exc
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
        if not os.path.isfile(merged['march_driver']):
            raise SystemExit('march_driver is absent: '+str(merged['march_driver'])+
                '; supply an explicit reviewed march_driver or select wind_route jfnk')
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
        raise PhysicalClosureStop('the wind ran with dayside_dilution %.6g but the'
                          ' chemistry was given %.6g (%s)'
                          % (xi_run, xi_cfg, path))


def preceding_wind_face(wind_source, profile_name):
    """The seed's face for k=0, or the last completed wind's face thereafter."""
    instruction = ('A valid preceding wind face is required. Produce it by a'
                   ' stationary evaluate of a private copy with the face-writing'
                   ' executable; preserve the matching evaluated Hydro/Ion pair'
                   ' and do not rewrite an old packet.')
    if wind_source is None:
        raise ClosureStop(instruction)
    source = os.path.realpath(wind_source)
    if os.path.basename(source) == 'output':
        source = os.path.dirname(source)
    try:
        # A closure march iteration is a face source only after its
        # publication completed; wind_face_state checks it.
        identity = consumed_profile_identity(source, profile_name)
        return wind_face_state(source, identity, profile_name)
    except (OSError, ValueError) as exc:
        raise PhysicalClosureStop(str(exc) + '. ' + instruction) from exc


def stellar_spectrum_path(cfg, iteration_directory):
    arguments = [str(value) for value in cfg['adapter_args']]
    values = []
    for index, value in enumerate(arguments):
        if value == '--stellar-flux':
            if index+1 == len(arguments):
                raise ClosureStop('--stellar-flux has no filename')
            values.append(arguments[index+1])
        elif value.startswith('--stellar-flux='):
            values.append(value.split('=', 1)[1])
    if len(values) != 1:
        raise ClosureStop('One explicit stellar spectrum is required for radiation coupling')
    return os.path.realpath(os.path.join(iteration_directory, values[0]))


def radiation_command(command, cwd, log, timeout=1800.):
    """Bounded numerical evaluation; terminate its own group on interruption."""
    child = None
    started = None
    previous_handlers = {}

    def interrupted(signum, frame):
        # A signal remains an execution failure (128+signal), never a
        # physical wind nonconvergence that can subdivide the He/H ladder.
        raise SystemExit(128+signum)

    def stop():
        if child is None:
            return
        if isinstance(started, int):
            try:
                with open('/proc/%d/stat' % child.pid) as file:
                    now = int(file.read().rsplit(')', 1)[1].split()[19])
                if now != started:
                    log('  radiation cleanup refused a reused child PID')
                    return
            except (FileNotFoundError, ProcessLookupError):
                pass
        try:
            os.killpg(child.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
        try:
            child.communicate(timeout=30.)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(child.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            child.communicate(timeout=10.)

    try:
        if isinstance(timeout, bool) or not math.isfinite(timeout) or timeout <= 0:
            raise ClosureStop('Radiation timeout must be finite and positive')
        for signum in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
            previous_handlers[signum] = signal.signal(signum, interrupted)
        child = subprocess.Popen(command, cwd=cwd, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, text=True,
                                 start_new_session=True)
        try:
            with open('/proc/%d/stat' % child.pid) as file:
                started = int(file.read().rsplit(')', 1)[1].split()[19])
        except (FileNotFoundError, ProcessLookupError):
            started = 'already_exited'
        log('  radiation child pid %d start %s, command %s' % (child.pid, started, repr(command)))
        try:
            output, _ = child.communicate(timeout=timeout)
        except subprocess.TimeoutExpired as exc:
            raise ExecutionClosureStop('Radiation evaluation timed out') from exc
        if child.returncode != 0:
            log(output)
            lines = output.splitlines()
            if child.returncode == 20 and lines and lines[-1].startswith(REFUSAL_MARKER):
                raise PhysicalClosureStop(lines[-1][len(REFUSAL_MARKER):])
            if child.returncode < 0 or child.returncode >= 128:
                raise ExecutionClosureStop('Radiation evaluation terminated: rc=%d' % child.returncode)
            raise ExecutionClosureStop('Radiation evaluation exited %d'
                              % child.returncode)
        return output
    except OSError as exc:
        stop()
        raise ExecutionClosureStop('Could not run radiation evaluation: ' + str(exc)) from exc
    except BaseException:
        stop()
        raise
    finally:
        for signum, handler in previous_handlers.items():
            signal.signal(signum, handler)


def measure_radiation(cfg, iteration_directory, consumed, log):
    """Measure the produced face on this iteration's fixed column response."""
    produced = preceding_wind_face(iteration_directory, cfg['profile_name'])
    command = [cfg['python'], '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'radiation_response.py'),
               '--adapter-directory', os.path.dirname(os.path.abspath(cfg['adapter'])),
               '--iteration-directory', os.path.abspath(iteration_directory),
               '--consumed-wind', consumed.source_directory,
               '--stellar-flux', stellar_spectrum_path(cfg, iteration_directory),
               '--profile-name', cfg['profile_name']]
    output = radiation_command(command, iteration_directory, log)
    messages = [line[len(RESULT_MARKER):] for line in output.splitlines() if line.startswith(RESULT_MARKER)]
    if len(messages) != 1:
        raise ClosureStop('Radiation evaluation returned no unique result')
    try:
        answer = json.loads(messages[0])
        radiation_history_fields(answer,measurement=True)
        expected = dict(consumed_face_sha256=consumed.face_sha256,
                        produced_face_sha256=produced.face_sha256,
                        consumed_wind_sha256=consumed.pair_sha256,
                        produced_wind_sha256=produced.pair_sha256,
                        consumed_wind=consumed.source_directory,
                        produced_wind=produced.source_directory)
        if any(answer.get(key) != value for key, value in expected.items()):
            raise ValueError('The child compared another source wind')
        responses = answer['by_response']
        if not isinstance(responses, dict) or not responses or any(
                isinstance(value, bool) or not isinstance(value, (float, int))
                or not math.isfinite(value) or not 0 <= value <= 2.+1e-14
                for value in responses.values()) or max(responses.values()) != answer['eps_rad']:
            raise ValueError('Invalid radiation residuals')
        if set(answer['active']) != set(responses) or any(type(value) is not bool for value in answer['active'].values()):
            raise ValueError('Invalid radiation active-response record')
        verify_wind_face_state(consumed)
        verify_wind_face_state(produced)
        import hashlib
        response = os.path.join(iteration_directory, 'wind_face_response.npz')
        with open(response, 'rb') as file:
            if hashlib.sha256(file.read()).hexdigest() != answer['response_sha256']:
                raise ValueError('The fixed radiation response changed after evaluation')
    except (OSError, KeyError, TypeError, ValueError) as exc:
        raise ClosureStop('Invalid radiation evaluation: '+str(exc)) from exc
    log('  radiation: eps_rad = %.8E; consumed face %s from %s; produced face %s from %s'
        % (answer['eps_rad'], consumed.face_sha256, consumed.source_directory,
           produced.face_sha256, produced.source_directory))
    for name, value in sorted(responses.items()):
        log('    radiation response %s: %.8E active=%s' % (name, value, answer['active'][name]))
    return {name:answer[name] for name in RADIATION_RESPONSE_COLUMNS.split()}


def column_command(cfg, iter_dir, k, phi_H, phi_He, log, fcond, phi_H2, wind_source):
    cmd = [cfg['python'], cfg['adapter'], cfg['adapter_run_dir']]
    cmd += [str(a) for a in cfg['adapter_args']]
    radiation = cfg.get('wind_attenuated_starlight', CONFIG_DEFAULTS['wind_attenuated_starlight'])
    if not isinstance(radiation, bool):
        raise ClosureStop('wind_attenuated_starlight must be true or false')
    if any(str(arg).split('=', 1)[0] == '--wind-face-optical-depth'
           for arg in cfg['adapter_args']):
        raise ClosureStop('The closure owns the preceding wind-face argument')
    face_state = None
    if radiation:
        names = []
        for i, arg in enumerate(cmd):
            if arg == '--profile-name' and i+1 < len(cmd):
                names.append(cmd[i+1])
            elif arg.startswith('--profile-name='):
                names.append(arg.partition('=')[2])
        try:
            same = [canonical_profile_name(name) for name in names] == \
                [canonical_profile_name(cfg['profile_name'])]*len(names)
        except ValueError as exc:
            raise PhysicalClosureStop(str(exc)) from exc
        if names and not same:
            raise PhysicalClosureStop('Wind and adapter must use the same profile name')
        if not names:
            cmd.extend(['--profile-name',cfg['profile_name']])
        face_state = preceding_wind_face(wind_source, cfg['profile_name'])
        cmd += ['--wind-face-optical-depth', face_state.face_path]
        log('  radiation consumed: source wind %s; face sha256 %s'
            % (face_state.source_directory, face_state.face_sha256))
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

    return cmd,face_state


def thermal_command(operation,cfg,iter_dir,face_state,cmd):
    root = Path(iter_dir).resolve().parent/'thermal_restarts'
    if operation == 'solve':
        root = Path(cfg['_thermal_trial'])
    adapter = Path(cmd[1]).resolve()
    if adapter.parent != Path(__file__).resolve().parent or adapter.name not in (
            'photochem_to_lower_profile.py','photochem_parallel.py'):
        raise PhysicalClosureStop('Attenuated chemistry must use the installed v1.30 adapter')
    if Path(iter_dir,cmd[2]).resolve()!=Path(iter_dir).resolve():
        raise PhysicalClosureStop('Coupled closure products must be staged inside their iteration')
    return [cfg['python'],'-B',str(adapter.with_name('closure_column.py')),operation,
            str(root),face_state.pair_sha256,str(Path(cfg['exhale_bin']).resolve()),*cmd[2:]]


def thermal_environment():
    return dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')


def trial_identity(cfg, directory, k, phi_h, phi_he, fcond, h2, wind, log):
    cmd,face = column_command(cfg,directory,k,phi_h,phi_he,log,fcond,h2,wind)
    argv=thermal_command('identity',cfg,directory,face,cmd)
    import tempfile
    with tempfile.TemporaryFile(mode='w+') as fh:
        rc=bounded_command(argv,fh,600.,cwd=directory,env=thermal_environment())
        fh.seek(0)
        output=fh.read()
    thermal_status(rc,output)
    ids=re.findall(r'^THERMAL_TRIAL ([0-9a-f]{64})$',output,re.M)
    if len(ids)!=1:
        raise ExecutionClosureStop('The adapter returned no unique thermal trial identity')
    return ids[0]


def completion_gate(cfg,iter_dir):
    if not cfg.get('wind_attenuated_starlight', CONFIG_DEFAULTS['wind_attenuated_starlight']):
        return None
    from lower_column.thermal_publication import verify_completion, read_record, file_sha, INPUT_FIELDS
    try:
        trial=cfg['_thermal_trial']
        if read_record(trial/'trial_inputs.txt',INPUT_FIELDS)['wind_executable_sha256'] != file_sha(cfg['exhale_bin']):
            raise ValueError('Wind executable changed since the thermal solve')
        return verify_completion(iter_dir,trial,cfg['profile_name'],cfg.get('_thermal_completion'))
    except (OSError,RuntimeError,ValueError,KeyError) as exc:
        raise PhysicalClosureStop('Incomplete thermal publication: '+str(exc)) from exc


def solve_photochemical_lower_profile(cfg, iter_dir, k, phi_H, phi_He, log,
                                      fcond=None, phi_H2=None, wind_source=None):
    cmd,face_state=column_command(cfg,iter_dir,k,phi_H,phi_He,log,fcond,phi_H2,wind_source)
    log('  chemistry: ' + ' '.join(cmd))
    logpath = os.path.join(iter_dir, 'adapter.log')
    if face_state is not None:
        cmd=thermal_command('solve',cfg,iter_dir,face_state,cmd)
        fingerprint=Path(cfg['_thermal_trial']).name
        case=Path(iter_dir).resolve().parent
        previous = 0
        prior_wall = 0.
        for path in case.glob(Path(iter_dir).name+'*/adapter.log'):
            with path.open(errors='replace') as stream:
                active = False
                for line in stream:
                    if line.startswith('thermal_attempt '):
                        active = line.strip() == 'thermal_attempt '+fingerprint
                        previous += int(active)
                    elif active and line.startswith('adapter wall_seconds '):
                        prior_wall += float(line.split()[2])
                        active = False
        if previous>=2:
            raise BudgetClosureStop('Both thermal invocations have been allocated for '+fingerprint)
        for attempt in range(previous+1,3):
            with open(logpath,'a+') as fh:
                log('  starting thermal attempt %d for %s' % (attempt,fingerprint))
                fh.write('thermal_attempt '+fingerprint+'\n')
                fh.flush()
                position=fh.tell()
                started=time.monotonic()
                rc=bounded_command(cmd,fh,13*3600,cwd=iter_dir,env=thermal_environment())
                fh.seek(position)
                output=fh.read()
            elapsed = time.monotonic()-started
            prior_wall += elapsed
            log('  thermal attempt %d exit %d wall_seconds %.3f cumulative_completed_seconds %.3f: %s'
                % (attempt,rc,elapsed,prior_wall,output.splitlines()[-1:]))
            try:
                thermal_status(rc,output)
            except BudgetClosureStop:
                if attempt==1:
                    continue
                raise
            break
        # A strict solve can span many hours. Recheck physical inputs and the
        # installed numerical runtime in the same fresh interpreter as at admission.
        if trial_identity(cfg,iter_dir,k,phi_H,phi_He,fcond,phi_H2,wind_source,log) != fingerprint:
            raise PhysicalClosureStop('Physical inputs or runtime changed during the thermal solve')
        completion_gate(cfg,iter_dir)
    else:
        with open(logpath, 'w') as fh:
            rc=bounded_command(cmd,fh,13*3600,cwd=iter_dir)
        if rc:
            raise ExecutionClosureStop('Unattenuated adapter exited %d; see %s' % (rc,logpath))
    if face_state is not None:
        try:
            verify_wind_face_state(face_state)
        except (OSError, ValueError) as exc:
            raise ClosureStop(str(exc)) from exc

    profile = os.path.join(iter_dir, cfg['profile_name'])
    if not os.path.isfile(profile):
        log(tail_of(logpath))
        raise ClosureStop('the chemistry step exited 0 but wrote no %s'
                          % profile)
    if face_state is not None:
        with open(profile) as fh:
            attenuation = [line.strip() for line in fh
                           if line.startswith('# stellar_flux_attenuation ')]
        prefix = '# stellar_flux_attenuation wind_face '+face_state.face_sha256
        if len(attenuation) != 1 or not attenuation[0].startswith(prefix+' '):
            raise ClosureStop('The lower profile does not record the consumed wind-face SHA256')
    log('  chemistry ok: ' + profile)
    return profile


# `Valve eps` is dropped and not written: the lower boundary is the
# characteristic face condition, and `input_read` stops on the retired key,
# so a template that still carries it would fail at startup.
INPUT_DROP = ('du_th', 'Solver', 'IC mode', 'Valve eps')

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
# src/utils/profile_match_level.py. The wind's load_IC compares the grid
# field as text and refuses a state whose R0 differs from the run's.
from profile_match_level import (RJ_CM, profile_values_at_match, meta_num,
                                 grid_R0_cm, write_target_grid_header,
                                 profile_match_ratios, reservoir_moves)

# WHICH GENERATION A STATE IS READ FROM lives in ONE place too,
# src/utils/map_state_to_grid.py, because the mapper is the tool that reads a
# state pair and must not take one half from one generation and the other
# from another.  This driver hands it a directory, so it resolves the same
# way before it does.
from map_state_to_grid import resolve_state_source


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
        try:
            child = subprocess.Popen(command, env=env, stdout=fh,
                                     stderr=subprocess.STDOUT, start_new_session=True)
        except OSError as exc:
            raise ExecutionClosureStop('Could not start march command %s: %s' % (command[0], exc)) from exc
        handlers = {}
        def interrupt(signum, frame):
            raise ExecutionClosureStop('March interrupted by signal %d' % signum)
        try:
            for sig in (signal.SIGTERM, signal.SIGHUP, signal.SIGINT):
                handlers[sig] = signal.signal(sig, interrupt)
            return child.wait(timeout=timeout)
        except BaseException as exc:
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
            if isinstance(exc, subprocess.TimeoutExpired):
                raise ExecutionClosureStop('march command timed out; see '+path) from exc
            raise
        finally:
            for sig, handler in handlers.items():
                signal.signal(sig, handler)


def marching_state_digest(path):
    import hashlib
    h=hashlib.sha256()
    with open(path,'rb') as fh:
        for block in iter(lambda:fh.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()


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
                 'march_iteration_trial.json','run.log',FACE_LOG_RECORD,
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
    try:
        paths=set(verify_march_publication(iter_dir))
        required=[os.path.abspath(cfg['exhale_bin']),os.path.abspath(cfg['march_driver']),
                  os.path.abspath(__file__)]
        checker=cfg.get('march_checker') or os.path.join(os.path.dirname(cfg['march_driver']),
                                                       'marching_acceptance.py')
        required.append(os.path.abspath(checker))
        if not set(required)<=paths:raise ValueError('incomplete acceptance manifest')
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
    if 'wind_attenuated_starlight' in trial:
        required.add('wind_attenuated_starlight')
        if type(trial['wind_attenuated_starlight']) is not bool:
            raise ClosureStop('invalid marching radiation switch')
        if trial['wind_attenuated_starlight']:
            required.add('trial_fingerprint')
            if not re.fullmatch('[0-9a-f]{64}',str(trial.get('trial_fingerprint',''))):
                raise PhysicalClosureStop('Invalid thermal trial fingerprint')
            required.update(('consumed_face_sha256', 'consumed_wind', 'consumed_wind_sha256'))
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
    try:
        name=canonical_profile_name(cfg['profile_name'])
        with open(path) as fh:
            names=[canonical_profile_name(line.split(':',1)[1].split('#',1)[0].strip())
                   for line in fh if line.lstrip().startswith('Lower atmosphere profile:')]
    except ValueError as exc:
        raise ClosureStop('march profile_name must be a relative path inside the phase: '
                          +str(exc)) from exc
    if names!=[name]:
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
        completion_gate(cfg,iter_dir)
        available=min(cfg['march_command_timeout'], 10*86400-remaining_marching_case_budget_totals(ledger)[0]-600.)
        if available<=0:raise BudgetClosureStop('March cleanup time exceeds the remaining wind budget')
        rc=march_command(argv,env,path,available)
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
    # The face's validity statement comes from the EXHALE log of the run
    # that wrote it (wind_face_state, THE FACE LOG). Here that run is the
    # accepted chunk; its log is published as run.log, named by the face-log
    # record and bound by the acceptance manifest, which is written last:
    # a consumer reads the iteration only after the manifest exists
    # (wind_face_state.verify_march_publication). The log and every existing destination
    # are checked before anything is copied.
    import hashlib
    try:published=accepted_march_log_bytes(wind)
    except (OSError,ValueError) as exc:
        raise ClosureStop('accepted march has no log of its final chunk: '+str(exc)) from exc
    published_sha=hashlib.sha256(published).hexdigest()
    runlog=os.path.join(iter_dir,'run.log')
    record=os.path.join(iter_dir,FACE_LOG_RECORD)
    if os.path.lexists(runlog) and marching_state_digest(runlog)!=published_sha:
        raise ClosureStop('existing run.log differs from the accepted chunk log')
    if os.path.lexists(record):
        try:
            with open(record,'rb') as fh:named=read_face_log_record(fh.read())
        except (OSError,ValueError) as exc:raise ClosureStop(str(exc)) from exc
        profile_path=os.path.join(iter_dir,cfg['profile_name'])
        if named!=('run.log',published_sha,canonical_profile_name(cfg['profile_name']),
                   marching_state_digest(profile_path)):
            raise ClosureStop('existing '+FACE_LOG_RECORD+' does not name the accepted chunk log')
    copies={}
    for source in sorted(glob.glob(os.path.join(source_output,'*'))):
        if os.path.isfile(source) and not source.endswith('_IC.txt'):
            copies[os.path.join(out_dir,os.path.basename(source))]=source
    for leaf in ('EXHALE_resolved.out','element_flux_profile.txt','Cooling_breakdown.txt'):
        source=os.path.join(snapshot,leaf)
        target=os.path.join(out_dir,leaf)
        if os.path.isfile(source):
            if target in copies and marching_state_digest(copies[target])!=marching_state_digest(source):
                raise ClosureStop('accepted output and snapshot differ: '+leaf)
            copies.setdefault(target,source)
    for target,source in copies.items():
        if os.path.lexists(target) and marching_state_digest(source)!=marching_state_digest(target):
            raise ClosureStop('existing accepted output differs from verified source: '+target)
    for target,source in copies.items():copy_verified(source,target)
    if not os.path.lexists(runlog):
        partial=runlog+'.part'
        with open(partial,'wb') as fh:
            fh.write(published)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(partial,runlog)
    if not os.path.lexists(record):write_face_log_record(iter_dir,'run.log',cfg['profile_name'])
    copy_verified(prefix+'.txt',os.path.join(iter_dir,'marching_acceptance.txt'))
    png=os.path.join(iter_dir,'marching_acceptance.png')
    if os.path.isfile(prefix+'.png') and not os.path.exists(png):shutil.copy2(prefix+'.png',png)
    manifest=os.path.join(iter_dir,'march_acceptance_manifest.txt')
    if os.path.exists(manifest):verify_marching_acceptance(iter_dir,cfg)
    else:marching_acceptance_manifest(iter_dir,cfg)
    # The mass-loss line of the accepted state is the one its own chunk
    # printed; a line of an earlier chunk describes another state.
    mdot=log10_mass_loss_rate(runlog)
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
    template and the configuration and run the default, blended.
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
            rc = bounded_command(cmd,fh,3600.)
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

    wind_deadline=time.monotonic()+25*3600.
    # The face-log record of an earlier attempt names logs this run rewrites.
    face_record = os.path.join(iter_dir, FACE_LOG_RECORD)
    if os.path.lexists(face_record):
        os.remove(face_record)
    runlog = os.path.join(iter_dir, 'run.log')
    log('  wind: solve start %s' % time.strftime('%H:%M:%S'))
    with open(runlog, 'w') as fh:
        completion_gate(cfg,iter_dir)
        rc = bounded_command([cfg['exhale_bin']],fh,min(43200.,wind_deadline-time.monotonic()),cwd=iter_dir,env=env)
    info = wind_solve_info(tail_of(runlog, 10**7))
    log('  wind: solve done rc=%d info=%s' % (rc, info))
    check_wind_dilution(cfg, iter_dir, log)
    # Marching is the default and a stationary solution is optional.
    # Preserve a failed stationary solve in place and end the iteration.
    # A complete exit-2 certification flag can accompany a converged solve.
    if rc not in (0, 2, 3):
        log(tail_of(runlog))
        raise ExecutionClosureStop('EXHALE wind exited %d; see %s' % (rc, runlog))
    if rc == 2 and not state_written_in_full(runlog):
        log(tail_of(runlog))
        raise ExecutionClosureStop('EXHALE exited 2 without the certification closing line; see %s'
                                   % runlog)
    if rc == 3 or (info is not None and info != 0):
        log(tail_of(runlog))
        raise NumericalClosureStop('the stationary solve failed (rc=%d, info=%s); see %s'
                                   % (rc, info, runlog))
    if info is None:
        raise ExecutionClosureStop('Missing stationary solver verdict; see %s' % runlog)
    if rc == 2:
        log('  wind: converged but NOT certified (exit 2): carried as a flag')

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
        completion_gate(cfg,iter_dir)
        rc = bounded_command([cfg['exhale_bin']],fh,min(3600.,wind_deadline-time.monotonic()),cwd=iter_dir,env=pp_env)
    log('  wind: post-processing pass rc=%d' % rc)
    if rc == 2 and state_written_in_full(pplog):
        log('  wind: the evaluated state is NOT certified (exit 2): carried'
            ' as a flag')
    elif rc == 2:
        rc = -2   # a runtime error: refused below
    if rc not in (0, 2):
        log(tail_of(pplog))
        error = PhysicalClosureStop if rc == 7 else ExecutionClosureStop
        raise error('the post-processing pass exited %d; see %s' % (rc, pplog))
    # The pass writes the state and the face last (EXHALE_main.f90, the
    # stationary evaluation); its log, not the solve's run.log, states
    # whether that face is valid (wind_face_state, THE FACE LOG). Every
    # route that returns a wind here has run the pass.
    write_face_log_record(iter_dir, 'pp.log', cfg['profile_name'])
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

RADIATION_HISTORY_COLUMNS = (' eps_rad consumed_face_sha256 produced_face_sha256'
    ' consumed_wind_sha256 produced_wind_sha256 consumed_wind produced_wind response_sha256')


RADIATION_RESPONSE_COLUMNS = RADIATION_HISTORY_COLUMNS
RADIATION_HISTORY_COLUMNS += ' thermal_completion_sha256'


def radiation_history_fields(row, *, measurement=False):
    """Validate complete radiation evidence; return whitespace-safe fields."""
    names = (RADIATION_RESPONSE_COLUMNS if measurement else RADIATION_HISTORY_COLUMNS).split()
    if any(name not in row for name in names):
        raise ClosureStop('Incomplete radiation evidence in closure history')
    value = row['eps_rad']
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (float, int, np.floating)) \
            or not math.isfinite(value) or not 0 <= value <= 2.+1e-14:
        raise ClosureStop('Invalid eps_rad in closure history')
    fields = [format(value, '.17E')]
    for name in names[1:]:
        value = row[name]
        if not isinstance(value, str):
            raise ClosureStop('Invalid radiation history field '+name)
        if name in ('consumed_wind', 'produced_wind'):
            if not os.path.isabs(value) or os.path.realpath(value) != value:
                raise ClosureStop('Radiation wind directory must be canonical: '+value)
            fields.append(quote(value, safe='/'))
        else:
            if not re.fullmatch(r'[0-9a-f]{64}', value):
                raise ClosureStop('Invalid full SHA256 in radiation history: '+name)
            fields.append(value)
    return fields


def radiation_history_converged(row, enabled, tolerance):
    present = any(name in row for name in RADIATION_HISTORY_COLUMNS.split())
    if not enabled:
        if present:
            raise ClosureStop('Cannot resume an attenuated closure with wind radiation disabled')
        return True
    radiation_history_fields(row)
    return row['eps_rad'] <= tolerance


def history_column_names(path):
    with open(path) as file:
        declarations = [line.split(':', 1)[1].split() for line in file
                        if line.startswith('# columns:')]
    if len(declarations) != 1 or len(set(declarations[0])) != len(declarations[0]):
        raise ClosureStop('Closure history needs one unique column declaration: '+path)
    return declarations[0]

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
    radiation = any(name in row for name in RADIATION_HISTORY_COLUMNS.split())
    radiation_fields = radiation_history_fields(row) if radiation else []
    columns = (HISTORY_COLUMNS + (ENERGY_HISTORY_COLUMNS if energy or split else '')
               + (SPLIT_HISTORY_COLUMNS if split else '')
               + (RADIATION_HISTORY_COLUMNS if radiation else ''))
    if not new and history_column_names(path) != columns.split():
        raise ClosureStop('Closure history schema changed within one calculation')
    if not new:
        with open(path, 'rb') as file:
            file.seek(-1, os.SEEK_END)
            if file.read(1) != b'\n':
                raise ClosureStop('Incomplete closure history; records retained')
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
            if radiation:
                header = header.replace('# window_used',
                    '# eps_rad: weighted L1 difference on the consumed column;'
                    ' source paths use percent escaping\n'
                    '# eps_rad acceptance uses --tol (default 0.05); actual invocation tol is in closure.log\n'
                    '# wind SHA256: SHA256 of Hydro SHA256, newline, Ion SHA256, newline\n# window_used')
                header = header.rstrip('\n')+RADIATION_HISTORY_COLUMNS+'\n'
            fh.write(header)
        if exact:
            numeric=('trial_F_H','trial_F_He','meas_F_H','meas_F_He','eps_H','eps_He','omega')
            fields=[str(row['k'])]+[format(row[key],'.17E') for key in numeric]
            fields += [row['window_used']]+[format(_or_nan(row[key]),'.17E') for key in ('window_spread_H','window_spread_He')]
            fields += [format(row['HeH_match'],'.17E'),format(row['log10_Mdot'],'.17E'),str(row['solution_id']),str(row['exhale_info'])]
            if energy:fields += [format(row[key],'.17E') for key in ('F_cond_trial','F_cond_meas','T_match')]
            elif split:fields += ['nan','nan','nan']
            if split:fields += [format(row[key],'.17E') for key in ('trial_F_H2','meas_F_H2','eps_H2')]
            fields += radiation_fields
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
            if radiation:
                fh.write(' '+' '.join(radiation_fields))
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
    columns = history_column_names(path)
    radiation = 'eps_rad' in columns
    energy = any(name in columns for name in ENERGY_HISTORY_COLUMNS.split())
    split = any(name in columns for name in SPLIT_HISTORY_COLUMNS.split())
    expected = (HISTORY_COLUMNS+(ENERGY_HISTORY_COLUMNS if energy or split else '')
                +(SPLIT_HISTORY_COLUMNS if split else '')
                +(RADIATION_HISTORY_COLUMNS if radiation else '')).split()
    if columns != expected:
        raise ClosureStop('Unsupported closure history columns: '+path)
    with open(path) as fh:
        for line_number, line in enumerate(fh, 1):
            if line.lstrip().startswith('#') or not line.strip():
                continue
            f = line.split()
            if len(f) != len(columns) or not line.endswith('\n'):
                raise ClosureStop('Incomplete closure history row at %s:%d' % (path, line_number))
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
            named = dict(zip(columns, f))
            if 'F_cond_trial' in named and named['F_cond_trial'].lower() != 'nan':
                rows[-1].update({key:float(named[key]) for key in ENERGY_HISTORY_COLUMNS.split()})
            if 'trial_F_H2' in named:
                rows[-1].update({key:float(named[key]) for key in SPLIT_HISTORY_COLUMNS.split()})
            if radiation:
                try:
                    values = {key:(float(named[key]) if key == 'eps_rad' else
                                   unquote(named[key]) if key in ('consumed_wind', 'produced_wind')
                                   else named[key]) for key in RADIATION_HISTORY_COLUMNS.split()}
                    radiation_history_fields(values)
                except (KeyError, ValueError) as exc:
                    raise ClosureStop('Invalid radiation history row') from exc
                rows[-1].update(values)
    if [row['k'] for row in rows] != list(range(len(rows))):
        raise ClosureStop('Closure history iterations must start at zero and be consecutive')
    return rows


class ClosureStop(Exception):
    """A condition the closure records and stops on.  Nothing is retried
    silently: every one of these means the next iterate would be built on a
    solution that does not exist."""


class PhysicalClosureStop(ClosureStop):
    """The physical state or its authenticated identity is invalid."""
    status_code = 20
    category = 'physics_or_identity'


class NumericalClosureStop(ClosureStop):
    """The numerical iteration has no confirmed solution."""
    status_code = 21
    category = 'numerical_unconfirmed'


class BudgetClosureStop(ClosureStop):
    """The allocated physical calculation time was exhausted."""
    status_code = 22
    category = 'internal_budget'


class ExecutionClosureStop(ClosureStop):
    """The child failed to execute or returned an invalid status."""
    status_code = 23
    category = 'execution_failure'


def thermal_status(rc,output):
    lines=output.splitlines()
    statuses=[line for line in lines if line.startswith('THERMAL_STATUS ')]
    classes={20:('physics_or_identity',PhysicalClosureStop),21:('numerical_unconfirmed',NumericalClosureStop),
             22:('internal_budget',BudgetClosureStop),23:('execution_failure',ExecutionClosureStop)}
    expected=classes.get(rc,('complete',None) if rc==0 else ('',ExecutionClosureStop))
    if len(statuses)!=1 or statuses[0]!=lines[-1] or not statuses[0].startswith('THERMAL_STATUS '+expected[0]+' '):
        raise ExecutionClosureStop('Invalid terminal adapter status for rc=%d: %s' % (rc,lines[-2:]))
    if rc:
        raise expected[1](statuses[0]+' rc='+str(rc))


def bounded_command(argv,stream,timeout,*,cwd=None,env=None):
    """Keep the owned group under its wall limit and reap it on interruptions."""
    if not np.isfinite(timeout) or timeout<=0:
        raise BudgetClosureStop('Insufficient remaining wall allocation')
    try:
        child = subprocess.Popen(argv, cwd=cwd, env=env, stdout=stream,
                                 stderr=subprocess.STDOUT, start_new_session=True)
    except OSError as exc:
        raise ExecutionClosureStop('Could not start %s: %s' % (argv[0], exc)) from exc
    handlers={}
    def interrupted(signum,frame):
        raise ExecutionClosureStop('Closure interrupted by signal %d' % signum)
    try:
        for sig in (signal.SIGINT,signal.SIGTERM,signal.SIGHUP):
            handlers[sig]=signal.signal(sig,interrupted)
        try:
            return child.wait(timeout=timeout)
        except subprocess.TimeoutExpired as exc:
            raise ExecutionClosureStop('Child exceeded its wall limit: '+str(argv[0])) from exc
    except BaseException:
        try:
            os.killpg(child.pid,signal.SIGTERM)
            try:
                child.wait(timeout=10.)
            except subprocess.TimeoutExpired:
                pass
            os.killpg(child.pid,signal.SIGKILL)
        except ProcessLookupError:
            pass
        child.wait()
        raise
    finally:
        for sig,handler in handlers.items():
            signal.signal(sig,handler)


def open_narrative(case_dir):
    import fcntl
    fh = open(os.path.join(case_dir, 'closure.log'), 'a')
    try:
        fcntl.flock(fh.fileno(),fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError as exc:
        fh.close()
        raise ExecutionClosureStop('Another closure is active for '+str(case_dir)) from exc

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
        log('  keys absent from this EXHALE_resolved.out: ' + ', '.join(lacking + lacking_flux))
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
        return 0.0 if trial_H2 == 0.0 else float('inf')
    return abs(measured_H2 - trial_H2)/scale


def run_closure(case_dir, cfg, phi_H, phi_He, omega, tol, kmax, seed,
                resume, log, fcond=None, phi_H2=None):
    radiation = cfg.get('wind_attenuated_starlight', CONFIG_DEFAULTS['wind_attenuated_starlight'])
    if not isinstance(radiation, bool):
        raise ClosureStop('wind_attenuated_starlight must be true or false')
    log('wind_attenuated_starlight = %s; stellar H I Lyman-series and He I resonance lines remain unattenuated through the wind'
        % str(radiation).lower())
    # phi_H2: the hydrogen the chemistry's top is asked to pass on H2 [g/s];
    # None leaves the chemistry its own rule (everything on H2) until a wind
    # solution states the split.
    try:
        _,energy=resolve_coupling(cfg)
    except ValueError as exc:
        raise PhysicalClosureStop(str(exc)) from exc
    log('  resolved energy_coupling = %s' % energy)
    omega_E = float(cfg.get('energy_coupling_omega', 0.5))
    T_tol = float(cfg.get('T_match_tol', 6.0))
    T_match_prev = None
    if not resume and os.path.isfile(history_path(case_dir)):
        raise ClosureStop('existing closure history requires --resume')
    history = read_history(case_dir) if resume else []
    k0 = 0
    eps_prev = None
    eps_H = eps_He = float('nan')
    if history:
        last = history[-1]
        for recorded in history:
            radiation_history_converged(recorded, radiation, tol)
            if energy != bool(np.isfinite(recorded.get('F_cond_trial',np.nan))):
                raise PhysicalClosureStop('Closure history uses another energy-coupling setting')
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
        if resolved_configuration_path(saved_dir) is None:
            raise PhysicalClosureStop('Missing saved EXHALE_resolved.out in ' + saved_dir)
        saved_keys, saved_meas = measure_iteration(saved_dir, tol, log, cfg.get('wind_route','march'))
        if (saved_keys.get('lower_profile_solution_id') != last['solution_id'] or
                saved_meas.window != last['window_used'] or
                not np.isclose(saved_meas.F_H, last['meas_F_H'], rtol=1e-9,
                               atol=0.0) or
                not np.isclose(saved_meas.F_He, last['meas_F_He'], rtol=1e-9,
                               atol=0.0)):
            raise ClosureStop('the last history row does not match the saved'
                              ' wind flux measurement')
        radiation_row = {}
        if radiation:
            previous_output = (seed or last['consumed_wind']) if last['k'] == 0 else os.path.join(
                iteration_directory(case_dir, last['k']-1), 'output')
            consumed = preceding_wind_face(previous_output, cfg['profile_name'])
            from lower_column import thermal_publication as publication
            # The history records the realized H2 split even if its CLI input was omitted.
            # Recover that distinction from the authenticated canonical trial.
            try:
                completion = Path(saved_dir)/'thermal_completion.txt'
                if publication.file_sha(completion) != last['thermal_completion_sha256']:
                    raise PhysicalClosureStop('The recorded thermal completion changed')
                proof = publication.read_record(completion, publication.PROOF_FIELDS + list(publication.PRODUCTS))
                key = proof['trial_fingerprint']
                if not re.fullmatch('[0-9a-f]{64}', key):
                    raise PhysicalClosureStop('Invalid recorded trial digest')
                inputs = Path(case_dir)/'thermal_restarts'/key/'trial_inputs.txt'
                if publication.file_sha(inputs) != key:
                    raise PhysicalClosureStop('The saved trial inputs changed')
                h2_input = publication.read_record(inputs, publication.INPUT_FIELDS)['trial_flux_H2']
                h2 = None if h2_input == 'absent' else float.fromhex(h2_input)
            except (OSError, ValueError, KeyError) as exc:
                raise PhysicalClosureStop('Unreadable or invalid bound thermal record: ' + str(exc)) from exc
            if h2 is not None and 'trial_F_H2' in last and h2 != last['trial_F_H2']:
                raise PhysicalClosureStop('Saved H2 flux differs from the applied trial')
            fingerprint=trial_identity(cfg,saved_dir,last['k'],last['trial_F_H'],last['trial_F_He'],
                    last['F_cond_trial'],h2,previous_output,log)
            cfg['_thermal_trial']=Path(case_dir).resolve()/'thermal_restarts'/fingerprint
            cfg['_thermal_completion']=last['thermal_completion_sha256']
            radiation_row = measure_radiation(cfg, saved_dir, consumed, log)
            radiation_row['thermal_completion_sha256']=completion_gate(cfg,saved_dir)
            for name in RADIATION_HISTORY_COLUMNS.split():
                if name == 'eps_rad':
                    if not np.isclose(radiation_row[name], last[name], rtol=1e-12, atol=0.):
                        raise ClosureStop('Saved radiation residual does not reproduce from its fixed response')
                elif radiation_row[name] != last[name]:
                    raise ClosureStop('Saved radiation source or response identity changed: '+name)
        radiation_ok = radiation_history_converged(radiation_row if radiation else last,
                                                   radiation, tol)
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
        if eps_prev <= tol and T_ok and split_ok and radiation_ok:
            log('resume: the last recorded residual %.3G already meets'
                ' tol=%.3G; nothing to do.' % (eps_prev, tol))
            return 0
        eps_H, eps_He = last['eps_H'], last['eps_He']

    # k_max = 8 means eight iterations, k = 0 .. k_max-1 (design section 6.2).
    for k in range(k0, kmax):
        iter_dir = iteration_directory(case_dir, k)
        seed_output = seed if k == 0 and seed else \
            os.path.join(iteration_directory(case_dir, k-1), 'output')
        marching=cfg.get('wind_route','march')=='march'
        resume_marching = marching and os.path.isfile(os.path.join(iter_dir, 'march_run', 'case_manifest.txt'))
        # A missing launch input (no seed for iteration 0, or a named seed
        # that does not exist) is an execution failure (class 23); the
        # absent wind of the closure's own previous iteration is damaged
        # evidence of this case (class 20).
        if not resume_marching and k == 0 and not seed:
            # Without --seed the fallback above names a k = -1 iteration.
            raise ExecutionClosureStop('iteration 0 needs a seed wind output directory (--seed)')
        if not resume_marching and not os.path.isdir(seed_output):
            if k == 0:
                raise ExecutionClosureStop('seed directory %s does not exist' % seed_output)
            raise PhysicalClosureStop('the wind output %s of iteration %d does not exist'
                                      % (seed_output, k - 1))
        if resume_marching and radiation:
            try:
                with open(os.path.join(iter_dir, 'march_iteration_trial.json')) as file:
                    recorded_trial = json.load(file)
                seed_output = recorded_trial['consumed_wind']
                if not isinstance(seed_output, str) or not seed_output:
                    raise ValueError('consumed_wind must be a nonempty path')
            except (OSError, ValueError, KeyError, TypeError) as exc:
                raise ClosureStop('Cannot resume coupled march: missing or invalid consumed-wind trial record in '
                                  +iter_dir+': '+str(exc)) from exc
        if energy and fcond is None and k == 0:
            if resume_marching:
                try:
                    stored = json.loads((Path(iter_dir)/'march_iteration_trial.json').read_text())
                    fcond = stored['F_cond']
                except (OSError, KeyError, ValueError) as exc:
                    raise PhysicalClosureStop('Missing initial conductive flux for continued march') from exc
            elif seed and resume:
                fcond = conducted_flux_of_run(read_resolved_configuration(Path(seed).resolve().parent)[0])
        if energy and (isinstance(fcond, bool) or not isinstance(fcond, (int, float)) or not np.isfinite(fcond)):
            raise PhysicalClosureStop('A finite initial conducted heat flux is required')
        consumed = preceding_wind_face(seed_output, cfg['profile_name']) if radiation else None
        trial=dict(k=k,Phi_H=phi_H,Phi_He=phi_He,F_cond=(fcond if energy else None),
                   Phi_H2=phi_H2,omega=omega,energy_coupling=energy,
                   wind_attenuated_starlight=radiation)
        had_staging = os.path.isdir(iter_dir)
        if radiation:
            os.makedirs(iter_dir, exist_ok=True)
            # The staging path does not enter the physical identity.
            fingerprint=trial_identity(cfg,iter_dir,k,phi_H,phi_He,fcond,phi_H2,seed_output,log)
            cfg['_thermal_trial']=Path(case_dir).resolve()/'thermal_restarts'/fingerprint
            cfg.pop('_thermal_completion',None)
            trial.update(trial_fingerprint=fingerprint,consumed_face_sha256=consumed.face_sha256,
                         consumed_wind=consumed.source_directory,
                         consumed_wind_sha256=consumed.pair_sha256)
        resume_marching=False
        if os.path.isdir(iter_dir) and marching:
            resume_marching=os.path.isfile(os.path.join(iter_dir,'march_run','case_manifest.txt'))
            if not resume_marching and os.path.exists(os.path.join(iter_dir,'march_run','journal.txt')):
                raise ClosureStop('march journal exists but setup manifest is missing; records retained')
            if resume_marching or os.path.exists(os.path.join(iter_dir,'march_iteration_trial.json')):
                marching_trial_record(iter_dir,trial,verify=True)
        if had_staging and not resume_marching:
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
            cfg['_thermal_completion']=completion_gate(cfg,iter_dir)
            profile=os.path.join(iter_dir,cfg['profile_name'])
            _,info,log10_mdot=march_escape_wind(cfg,iter_dir,os.path.join(iter_dir,'output'),log,resume=True)
        else:
            if marching:
                remaining, _ = remaining_marching_case_budget(case_dir)
                # Preserve time for wind setup, measurement and cleanup after both adapter attempts.
                if radiation and remaining <= 2*13*3600 + 1800 + 2*600:
                    raise BudgetClosureStop('Insufficient case time for thermal attempts and the wind route')
            preparation_start=time.monotonic()
            profile = solve_photochemical_lower_profile(
                cfg, iter_dir, k, phi_H, phi_He, log,
                fcond=(fcond if energy else None), phi_H2=phi_H2,
                wind_source=(consumed.source_directory if radiation else None))
    
            # --seed seeds iteration 0 only. A resumed closure continues from the
            # state of its last completed iteration: the launch scripts pass
            # --seed on every start, and taking it at k0 > 0 restarted every
            # resumed iteration from the iteration-0 seed instead (found
            # 2026-10-29 on He/H 1.2 s = 1.28 k01 and He/H 5 s = 1.4 k03 of the
            # EUV-match scan, md/lowheh_newbinary_failure_20261029.md).
            cfg['_thermal_completion']=completion_gate(cfg,iter_dir)
            log('  seed: %s' % seed_output)
            _, info, log10_mdot = solve_escape_wind(cfg, iter_dir, seed_output,
                                                    log, preparation_start=preparation_start,
                                                    continuation=(k >= 1))

        keys, meas = measure_iteration(iter_dir, tol, log, cfg.get('wind_route','march'))
        radiation_row = measure_radiation(cfg, iter_dir, consumed, log) if radiation else {}
        if radiation:
            radiation_row['thermal_completion_sha256']=completion_gate(cfg,iter_dir)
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
            'exhale_info': str(info)}, **row_energy, **radiation_row),
            exact=(radiation or cfg.get('wind_route','march')=='march'))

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
        thermal_ok = (not energy) or (dT_match < T_tol and eps_E <= tol)
        T_ok = thermal_ok and eps_H2 <= tol
        radiation_ok = radiation_history_converged(radiation_row, radiation, tol)
        if eps_H2 > tol:
            log('  the hydrogen split does not meet tol (eps_H2 %.4G against'
                ' %.4G): continuing' % (eps_H2, tol))
        if eps <= tol and energy and not thermal_ok:
            temperature_change = ('first iterate, no previous T_match' if T_match_prev is None
                                  else 'T_match moved %.3f K against %.3G K' % (dT_match, T_tol))
            log('  the elemental fluxes meet tol; the energy coupling does'
                ' not (%s, conducted-flux residual %.4G against %.4G): continuing'
                % (temperature_change, eps_E, tol))
        if not radiation_ok:
            log('  radiation input does not meet tol (eps_rad %.8E against %.8E): continuing'
                % (radiation_row['eps_rad'], tol))
        if eps <= tol and T_ok and radiation_ok:
            log('CONVERGED at k=%d: max residual %.4G <= tol %.4G'
                % (k, eps, tol)
                + ('; T_match moved %.3f K < %.3G K; conducted-flux residual'
                   ' %.4G <= %.4G' % (dT_match, T_tol, eps_E, tol)
                   if energy else ''))
            if radiation:
                log('  radiation eps_rad %.8E <= %.8E' % (radiation_row['eps_rad'], tol))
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
        print('keys absent from this file:')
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
    if a.seed and not a.resume and not os.path.isdir(a.seed):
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
        # Both named launch files are checked here, inside the classified
        # stop, so that their absence is logged with a closure class.
        if not os.path.isfile(cfg['exhale_bin']):
            raise ExecutionClosureStop('Wind executable does not exist: ' + cfg['exhale_bin'])
        if not os.path.isfile(cfg['input_template']):
            raise ExecutionClosureStop('Wind input template does not exist: ' + cfg['input_template'])
        rc = run_closure(a.case_dir, cfg, a.phi0_H, a.phi0_He, a.omega,
                         a.tol, a.kmax, a.seed, a.resume, log, fcond=fcond0,
                         phi_H2=a.phi0_H2)
    except ClosureStop as exc:
        if isinstance(exc, (PhysicalClosureStop, NumericalClosureStop, BudgetClosureStop, ExecutionClosureStop)):
            log('Closure classification %d %s' % (exc.status_code, exc.category))
        log('STOPPED: %s' % exc)
        rc = 1
    finally:
        fh.close()
    return rc


if __name__ == '__main__':
    sys.exit(main())
