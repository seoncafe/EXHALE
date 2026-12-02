#!/bin/bash
# setup_photochem.sh -- put a Photochem source tree into the state EXHALE's
# lower-atmosphere profile handoff runs on: upstream v0.9.3 plus the changes
# of src/utils/photochem_exhale.patch (thirteen files changed, one source
# file and one test file added).
#
# Photochem is a third-party code.  At v0.9.3 the Clima and Equilibrate
# sources are part of the Photochem tree (src/clima/, src/equilibrate/), so
# the patch edits them directly and no dependency patch files exist.  What
# EXHALE needs beyond the release:
#   - Equilibrate (src/equilibrate/equilibrate_cea.f90): the elemental
#     mass-balance test of both CEA update paths compares every positive
#     requested element with its own relative tolerance,
#     abs(b_0(i_atom))*mass_tol, instead of one threshold scaled by the most
#     abundant element with elements below 1e-6 exempt; and the intent(out)
#     flag `converged` of ec_UPDATE_ABUNDS_SHORT and ec_UPDATE_ABUNDS_LONG is
#     set .FALSE. on entry, so a failed test never returns a stale .TRUE.
#     from an optimized build.
#   - Equilibrate, what is reported as converged (src/equilibrate/
#     equilibrate_cea.f90): a solve is converged only if the iteration met
#     its convergence tests and (G1) no condensate stage was ended by the
#     rule that counts a stage still holding a negative condensate after 30
#     iterations as converged, (G2) the LU factorization met no exactly zero
#     pivot, and (G3) in the final state no absent condensate whose data
#     cover the temperature passes the solver's own inclusion test (or has a
#     non-finite affinity), no included condensed amount is negative and
#     every amount is finite.  The iteration itself is unchanged.
#   - Equilibrate, the returned state (src/equilibrate/equilibrate.f90): a
#     condensed amount carried over from the previous solution by
#     use_prev_guess and not re-included is returned as zero, and the total
#     quantities are normalized over gas plus included condensates; the gas
#     quantities are those of the iteration, unchanged.
#   - The Equilibrate bindings (bindings/equilibrate/): read-only
#     ChemEquiAnalysis.nonconvergence_reason (why the last solve returned
#     False) and smallest_scaled_pivot (a diagnostic value).
#   - Clima (src/clima/clima_adiabat.f90): make_profile_bg_gas brackets the
#     background partial pressure on [1e-12, 1] x P_surf in log pressure,
#     skipping invalid states, and bisects (the sign test is nested so no
#     undefined residual is read); simple_solver solves for
#     log10(T_surf - T_trop) with MINPACK hybrd at epsfcn = 1e-8, divides the
#     flux and skin-temperature rows by their scales, and rejects a returned
#     point whose normalized residual exceeds 1e-7 or is not finite.  Before
#     a profile is built it refuses a trial with a nonfinite temperature
#     (also a fixed T_trop), with T_surf at or above the upper end of the
#     temperature range of all species' heat-capacity data, or, when T_trop
#     is solved for, with T_trop below its lower end (10-6000 K for the
#     species of the LHS 1140 b column); a nonfinite residual row is a
#     failed evaluation.  A failed evaluation at a trial point restarts
#     hybrd from its last accepted point with the initial trust radius
#     reduced from hybrd1's factor 100 (about 300 dex, in practice the full
#     Newton step) to about
#     0.3, then 0.03, in the log10 unknowns; the radius can grow again.  A
#     start far below the root then no longer stops on a first trial at
#     1e6 K or more.  A solve whose first attempt succeeded and passed the
#     guard keeps its path; the equations and the acceptance test are
#     unchanged on the retained range, but where several admissible roots
#     exist another path can reach another root.  The failure messages name
#     hybrd's info code, the residual and the restarts.
#   - tests/clima/test_python.py: refusal of a nonfinite fixed T_trop, a
#     nonfinite start and a nonfinite residual row.
#   - Clima photoabsorption: retain the logarithmic band mean on tabulated
#     wavelength support and weight it by the covered band fraction, with
#     zero absorption outside that support. The correlated-k treatment is
#     unchanged.
#   - photochem/extensions/gasgiants.py: EvoAtmosphereGasGiant and
#     GasGiantData take equilibrium_mass_tol (default 1e-12, validated), and
#     composition_at_metallicity checks the elemental closure of every
#     level, with or without a condensed phase, on the returned total
#     inventory (gas plus condensed phases) against the level's request, and
#     raises if no attempt closes.
#   - tests/photochem/test_python.py: tests of the tolerance argument, the
#     trace-element closure, the closure in condensing and non-condensing
#     columns, and successive Equilibrate solves with name-property reads in
#     between.
#   - tests/equilibrate/: test_returned_state_guards.py (converged states
#     verified independently, refusals with a reason, the returned state of
#     previous-guess solves, the closure check of gasgiants);
#     test_python.py accepts a refusal with a reason for its 18-element
#     case; test_equilibrate.f90 checks that a non-finite affinity is
#     refused.
#
# Requirements for building and running the result (measured with this
# version on Linux, Python 3.11, NumPy 1.26):
#   - a Fortran compiler accepted by upstream (gfortran >= 14), fypp, ninja;
#   - scikit-build-core (the build backend of pyproject.toml), used with
#     `python -m pip wheel <tree> --no-build-isolation`;
#   - CMake 3.x: CMake 4.x stops in the CVODE 5.7.0 subproject;
#   - with NumPy 1.26, Cython 3.0 (3.0.12 tested): Cython 3.3 generates
#     NumPy 2 C-API calls that NumPy 1.26 headers lack;
#   - photochem_clima_data 0.3.4 importable at run time (`import photochem`
#     imports it for DATA_DIR).  This version rejects mechanism files whose
#     gas thermodynamic polynomials are discontinuous at a join, which the
#     0.3.1 data are.  The upstream CMake build downloads
#     photochem_clima_data_v0.3.4.tar.gz into the tree root and unpacks its
#     data/ there for its own tests; that does not install the Python
#     package, which is installed separately (e.g. from the same tag,
#     https://github.com/Nicholaswogan/photochem_clima_data, v0.3.4).
#
# Usage:  src/utils/setup_photochem.sh [--url <url>] [<dir>]
#           <dir>  default: <EXHALE>/photochem; cloned if absent
#           --url  repository to clone from (default: upstream GitHub)
#
# Idempotent: on an already-patched tree it verifies and exits 0 without
# touching a file.  It refuses, rather than half-applying, a tree that is
# neither upstream v0.9.3, patched with every correction except the
# photoabsorption one, nor fully patched.  A tree in the middle state
# receives only the photoabsorption correction.  A tree patched with an
# earlier version of the other corrections (before the Clima temperature
# start guard) is refused; start from an unmodified upstream tree (the
# refusal names the git commands that restore one in place, discarding its
# local changes, and the move-aside alternative).
# It produces the source only;
# it does not build.
#
# Photochem  https://github.com/Nicholaswogan/photochem
#            Cite, as upstream asks, either Wogan et al. (2023),
#            doi:10.3847/PSJ/aced83, or Wogan et al. (2024),
#            doi:10.3847/2041-8213/ad2616.
set -e

HERE="$(cd "$(dirname "$0")" && pwd)"
EXROOT="$(cd "$HERE/../.." && pwd)"
PATCHFILE="$HERE/photochem_exhale.patch"
URL="https://github.com/Nicholaswogan/photochem.git"
DEST=""
while [ $# -gt 0 ]; do
    case "$1" in
        --url) [ $# -ge 2 ] || { echo "--url needs a value" >&2; exit 2; }
               URL="$2"; shift 2 ;;
        -*)    echo "unknown option $1" >&2; exit 2 ;;
        *)     [ -z "$DEST" ] || { echo "one destination only" >&2; exit 2; }
               DEST="$1"; shift ;;
    esac
done
DEST="${DEST:-$EXROOT/photochem}"

UPSTREAM_TAG="v0.9.3"
UPSTREAM_COMMIT="ba3542cf63fc28f28dc9a0ad3a21d1dd718d9fa7"

say() { echo "[setup_photochem] $*"; }
die() { echo "[setup_photochem] ERROR: $*" >&2; exit 1; }

[ -f "$PATCHFILE" ] || die "no patch at $PATCHFILE"

# --------------------------------------------------------------------------
# 1. the source tree
# --------------------------------------------------------------------------
if [ ! -e "$DEST" ]; then
    say "cloning $URL -> $DEST"
    git clone "$URL" "$DEST" || die "clone failed (network?)"
    git -C "$DEST" checkout --quiet "$UPSTREAM_COMMIT" \
        || die "$UPSTREAM_COMMIT ($UPSTREAM_TAG) is not in $URL"
fi
[ -d "$DEST" ] || die "$DEST exists and is not a directory"
[ -f "$DEST/photochem/extensions/gasgiants.py" ] \
    && [ -f "$DEST/src/equilibrate/equilibrate_cea.f90" ] \
    && [ -f "$DEST/src/clima/clima_adiabat.f90" ] \
    || die "$DEST does not look like a Photochem $UPSTREAM_TAG source tree"

# --------------------------------------------------------------------------
# 2. is it the commit the patch was cut against?
# --------------------------------------------------------------------------
# The tree sits inside EXHALE's working tree, so its history counts only if
# its own top level is this directory.  A tree without a history of its own
# is decided from the files in step 3.
toplevel="$(git -C "$DEST" rev-parse --show-toplevel 2>/dev/null || true)"
own_history=0
if [ -n "$toplevel" ] && [ "$(cd "$toplevel" && pwd -P)" = "$(cd "$DEST" && pwd -P)" ]; then
    own_history=1
    head_commit="$(git -C "$DEST" rev-parse HEAD)"
    if [ "$head_commit" != "$UPSTREAM_COMMIT" ]; then
        die "$DEST is at $head_commit, not $UPSTREAM_COMMIT ($UPSTREAM_TAG).
     The patch is cut against that commit and will not be applied to another.
     git -C $DEST checkout $UPSTREAM_COMMIT"
    fi
    say "$DEST is at $UPSTREAM_COMMIT ($UPSTREAM_TAG)"
else
    say "$DEST carries no git history; deciding from the files themselves"
fi

# --------------------------------------------------------------------------
# 3. apply, or recognize that it is already applied
# --------------------------------------------------------------------------
cd "$DEST"
# `git apply` resolves the patch's paths against the top of the repository it
# finds; stop the search at the parent so a tree without its own history is
# not resolved against EXHALE's.
export GIT_CEILING_DIRECTORIES="$(cd .. && pwd -P)"
# Keep the established EXHALE corrections and the later photoabsorption
# correction distinct so an existing installation can be upgraded. Check
# the whole recognized state before changing any source file.
patch_tmp="$(mktemp -d "${TMPDIR:-/tmp}/exhale-photochem.XXXXXXXX")" \
    || die "cannot create temporary patch directory"
trap '/bin/rm -rf -- "$patch_tmp"' EXIT
for part in core edge; do
    awk -v selected="$part" '
        /^diff --git / {
            edge = ($3 == "a/src/clima/CMakeLists.txt" ||
                    $3 == "a/src/clima/clima_radtran_types_create.f90" ||
                    $3 == "a/src/clima/photoabsorption_band_means.f90")
        }
        (selected == "edge" && edge) || (selected == "core" && !edge) { print }
    ' "$PATCHFILE" > "$patch_tmp/$part.patch"
    [ -s "$patch_tmp/$part.patch" ] || die "missing $part corrections in $PATCHFILE"
done
if git apply --reverse --check --whitespace=nowarn "$PATCHFILE" >/dev/null 2>&1; then
    say "already patched; nothing to do"
elif git apply --check --whitespace=nowarn "$PATCHFILE" >/dev/null 2>&1; then
    git apply --whitespace=nowarn "$PATCHFILE" || die "the patch checked clean but did not apply"
    say "applied $PATCHFILE"
elif git apply --reverse --check --whitespace=nowarn "$patch_tmp/core.patch" >/dev/null 2>&1 \
    && git apply --check --whitespace=nowarn "$patch_tmp/edge.patch" >/dev/null 2>&1; then
    git apply --whitespace=nowarn "$patch_tmp/edge.patch" \
        || die "the photoabsorption correction checked clean but did not apply"
    say "upgraded the existing EXHALE corrections with the photoabsorption correction"
elif [ "$own_history" -eq 1 ]; then
    die "$DEST is not a recognized Photochem $UPSTREAM_TAG state: the complete patch
     and the upgrade of the previous EXHALE corrections both refuse.
     No source file was changed. A tree patched by an earlier version of this
     script (for example before the Clima temperature start guard) can be
     restored to the upstream commit, index and working tree, by
       git -C $DEST reset --hard $UPSTREAM_COMMIT
       git -C $DEST clean -f -d -- bindings photochem src tests
     after which this script applies the complete patch. THIS DISCARDS EVERY
     LOCAL CHANGE to tracked files, staged or not, and every untracked file
     of those source directories. To keep them, move $DEST aside instead and
     run this script again, which clones a fresh tree."
else
    die "$DEST is not a recognized Photochem $UPSTREAM_TAG state: the complete patch
     and the upgrade of the previous EXHALE corrections both refuse.
     No source file was changed. Use an unmodified upstream source tree (move
     $DEST aside and run this script again, which clones it) or restore the
     affected files before retrying."
fi

# --------------------------------------------------------------------------
# 4. verify each correction in the file it lives in
# --------------------------------------------------------------------------
fail=0
need() {   # need <file> <string> <what it is>
    if grep -qF -- "$2" "$1" 2>/dev/null; then
        echo "  ok      $3"
    else
        echo "  MISSING $3   ($1)"; fail=1
    fi
}
needcount() {   # needcount <file> <string> <count> <what it is>
    local n
    n=$(grep -cF -- "$2" "$1" 2>/dev/null || true)
    if [ "${n:-0}" -eq "$3" ]; then
        echo "  ok      $4"
    else
        echo "  MISSING $4   ($1: found ${n:-0}, expected $3)"; fail=1
    fi
}

echo "[setup_photochem] verifying:"
e=src/equilibrate/equilibrate_cea.f90
needcount "$e" "mval_mass_good = abs(b_0(i_atom))*self%mass_tol" 2 \
    "Equilibrate: element-relative mass-balance test in both update paths"
needcount "$e" "mval_mass_good = MAXVAL(b_0)*self%mass_tol" 0 \
    "Equilibrate: no threshold scaled by the most abundant element"
needcount "$e" "! converged is intent(out): undefined on entry whatever the caller" 2 \
    "Equilibrate: convergence flag set on entry of both abundance updates"
need "$e" "self%stage_ended_by_negative_rule = .TRUE." \
    "Equilibrate G1: a stage ended by the negative-condensate rule is recorded"
need "$e" "self%zero_pivot_substituted = .true." \
    "Equilibrate G2: an exactly zero LU pivot is recorded"
need "$e" "call ec_VERIFY_RETURNED_STATE(self, n_spec, n, temp, solid_inclu, dgdnj)" \
    "Equilibrate G3: the final state is tested"
need "$e" "has a non-finite affinity dG/dn/RT" \
    "Equilibrate G3: a non-finite affinity is refused"
need "$e" "call ec_REPORT_CONVERGENCE(self)" \
    "Equilibrate: converged only for a state that passed G1-G3"
need src/clima/clima_radtran_types_create.f90 "call photoabsorption_means(wavl,wv_tmp,xs_tmp,xs%xs_0d,err)" \
    "Clima: photoabsorption restricted to tabulated support"
need src/clima/CMakeLists.txt "photoabsorption_band_means.f90" "Clima: compiled band means"
q=src/equilibrate/equilibrate.f90
need "$q" "molfracs_species_found = self%molfracs_species" \
    "Equilibrate: condensates outside the final included set returned as zero"
need bindings/equilibrate/cython/_equilibrate.pyx "property nonconvergence_reason:" \
    "Equilibrate binding: nonconvergence_reason"
c=src/clima/clima_adiabat.f90
need "$c" "Background-pressure bisection did not converge." \
    "Clima make_profile_bg_gas: bracketing scan and bisection"
need "$c" "      if (previous_valid) then" \
    "Clima make_profile_bg_gas: nested bracket test"
need "$c" "real(dp), parameter :: epsfcn = 1.0e-8_dp" \
    "Clima simple_solver: hybrd at a set difference step"
need "$c" "mv%x(1) = log10(T_guess_ - self%T_trop)" \
    "Clima simple_solver: unknown is the contrast T_surf - T_trop"
need "$c" "fvec_(1) = (ISR*rad_enhancement - OLR + self%surface_heat_flow)/flux_scale" \
    "Clima simple_solver: scaled flux residual"
need "$c" "Temperature solve returned residuals above the normalized tolerance (" \
    "Clima simple_solver: returned point checked"
need "$c" "lies outside the heat-capacity data range of the species." \
    "Clima simple_solver: trials outside the heat-capacity data range refused"
need "$c" "real(dp), parameter :: factor_restart(2) = [0.1_dp, 0.01_dp]" \
    "Clima simple_solver: restart with a reduced step bound after a failed trial"
need "$c" "Nonfinite trial surface temperature" \
    "Clima simple_solver: nonfinite temperatures refused"
need "$c" "Nonfinite residual of the temperature solve" \
    "Clima simple_solver: nonfinite residual rows refused"
need "$c" "Temperature solve returned a nonfinite residual." \
    "Clima simple_solver: returned point finite"
need tests/clima/test_python.py "def test_temperature_solve_refuses_nonfinite_values(" \
    "test present: test_temperature_solve_refuses_nonfinite_values"
g=photochem/extensions/gasgiants.py
need "$g" "equilibrium_mass_tol must be finite and positive" \
    "gasgiants: equilibrium_mass_tol argument, validated"
need "$g" "self.gas.mass_tol = equilibrium_mass_tol" \
    "gasgiants: tolerance set on the equilibrium solver"
need "$g" "closure_rtol = max(1.0e-8, 100.0*gas.mass_tol)" \
    "gasgiants: elemental closure checked after each solve"
needcount "$g" "molfracs_atoms_condensate" 0 \
    "gasgiants: closure checked also where a condensate is present"
t=tests/photochem/test_python.py
for name in test_gas_giant_equilibrium_mass_tolerance_validation \
            test_equilibrate_trace_element_closure \
            test_gas_giant_composition_closure_regimes \
            test_equilibrate_hot_high_pressure_single_solve_closes_elements \
            test_equilibrate_successive_solves_independent_of_name_reads; do
    need "$t" "def $name(" "test present: $name"
done
need tests/equilibrate/test_returned_state_guards.py \
    "def test_condensate_of_the_previous_level_is_not_returned(" \
    "test present: tests/equilibrate/test_returned_state_guards.py"
need tests/equilibrate/test_equilibrate.f90 "subroutine test_nonfinite_affinity_refused()" \
    "test present: test_nonfinite_affinity_refused"
[ $fail -eq 0 ] || die "the tree is not in the expected state (above)"

say "$DEST is the source EXHALE runs on"
say "next: build and install it (requirements in the header of this script)."
say "      This script does not build."
