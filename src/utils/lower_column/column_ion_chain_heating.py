"""Heat, ion sources and neutral tendencies of the photons the wind
transmits into the lower column, with every photon the column itself
emits transferred and re-absorbed (DESIGN rev8 model B: B1-B5, the F3
channels, the B4 acceptance checks).

STRUCTURE
For a given ion state at every node (the B2 solution), the seeds
  q = (nodes) x (every charged species, e-, He 2^3S, 2^1S, 2^1P)
[events cm^-3 s^-1] obey the LINEAR system
  (I - L - sum_c Z_c K_c Y_c) q = s0 ,
solved directly (no photon iteration, no contraction needed):
  s0  seeds of the transmitted stellar photons (B1 photoionization yields);
  Y   photons emitted for each seed: for a charged species the absorbing
      Markov chain of its destruction fractions at the node (the reaction
      event rates of B2 divided by the species' total loss; products of a
      reaction are counted once, through its cation reactant, else its
      charged reactant), the radiative branches giving photons; for a He
      level its competing loss channels (helium_level_rates);
  K   transfer of each photon type over the column: plane-parallel slab
      kernel with E3 differences (slab_photon_transfer formulas, here one
      column of the kernel per emitting node); the 58.4 nm resonance line
      by complete redistribution over a Doppler profile, one kernel per
      frequency point with line + continuum opacity (non-local);
  Z   seeds made by each absorbed photon: photoionization (B1 yields,
      Spencer-Fano degradation of E - I), line absorption (a 2^1P
      re-excitation where absorbed); photodissociation (F3 quantum-yield
      branches) and unassigned absorption make no seeds (Photochem
      tendencies and named energies);
  L   seeds made inside the node: recombination into He levels, level
      transfers (2^1P -> 2^1S branch, q31a, q31b, q_singlets_n3), Penning
      and associative ionization ions, photoionization of the levels by
      the stellar field, electron-impact ionization of 2^3S.
The OUTER iteration carries only what is nonlinear: the ion state (B2 at
the sources q), the Spencer-Fano electron state (n_e of B2), the level
populations entering the opacity (the levels are absorbers of the column
photons) and the diffuse photoionization frequency of the levels.  It
stops when the max-norm change, normalized for each family separately
(each seed type over the nodes, each ion density, n_e, the level
populations, the diffuse level absorption, and the Markov-vs-B2 reaction
event rates), is below tol; else it refuses.

ENERGY (DESIGN rev8 B3 local ledger, 0 K reference, ATcT enthalpies):
every event obeys
  absorbed photon energy = heat + emitted photon energy + recorded
     emission + dH(neutrals) + dH(charged) + named terms + level stock,
and over a node in steady state dH(charged) and the level stock vanish.
Named terms: photodissociation excess (product partition not decided),
unassigned absorption, dropped ionization (photoionisation of an absorber
without a cation in the species table, reported with its photon share),
Penning non-ionizing de-excitation energy, the
Spencer-Fano record closure and record-vs-ATcT reference difference, and
the level energy handed to photoionization events (zero at convergence).
Recorded emission (radiated, not transferred): the H2 electronic
excitation energy of the photoelectrons (band emission not treated) and
the H excited fragments of H2 dissociative excitation.  The H photons
made inside the column (recombination to n >= 2, photoelectron
excitation of H) ARE transferred: Ly-alpha as a CRD line (H I scattering
and continuum absorption), the higher series as the H cascade band; the
deferral of the stellar Ly-alpha through the wind does not concern them.

STATED APPROXIMATIONS
 - He cascade photons (recombination to excited levels, the Spencer-Fano
   excitation of n >= 3 and 2^3P, q_singlets_n3) are transferred as
   photons of the band's largest energy (I - E(2^3S) + 10 kT), photon
   number = cascade energy / that energy: the cascade line spectrum is
   not resolved.  Their absorption makes no seeds (below every ionization
   threshold of the absorbers; the He levels are not absorbers of them).
 - Singlet captures and singlet n >= 3 excitations end in 2^1S and 2^1P
   in the ratio of the case-B recombination cascade of Garcia Munoz 2025
   (also for the singlet n >= 3 excitations of the photoelectrons and
   q_singlets_n3, whose cascade is not resolved separately: stated).
 - The 58.4 nm line: Doppler profile (no Lorentz wings); the photons that
   cross the matching face are split into wind/space with the face file's
   continuum optical depth (the wind's He I line opacity is not in it).
 - H atoms reaching n = 2: 2p leaves as Ly-alpha; 2s (case-B share of
   the recombinations, the record's 2s excitations) by 2s -> 2p mixing
   (protons, electrons: Seaton 1955, its 1e4 K values held below 1e4 K
   as a labeled estimate, with the sensitivity extremes no mixing and
   Pengelly & Seaton 1964 reported; He quenching) to Ly-alpha, or by the two-photon decay
   (Nussbaumer & Schmutz 1984 spectrum, transferred like the He
   continuum); hydrogen_n2.  H(2s) + He -> H(2p) and H(2s) + H2 (0.6 to
   H(2p), 0.4 to H3+ + e-): Ryan et al. 1977 Table I with Glass-Maujean
   1989 (full texts); ADOPTED: the power law extended
   below the measured speeds (its share, part of the adopted value,
   reported) and H3+ + e- for the whole non-radiative fraction (inferred
   by Glass-Maujean, its 0.930 eV thermalized locally), with the
   alternatives 'held at the lowest measured speed' and 'H(1s) + H2 +
   heat'; sensitivity entries are branching values at the same state,
   not reconverged columns.  The He(2^1P) +
   H rate is 0 (user decision) with a gas-kinetic estimate reported (the
   gas-kinetic estimates are geometric sizes, not proven bounds).
 - Level populations enter the opacity with the previous outer iterate.
"""
from collections import Counter
import contextlib
import gc
import math
import multiprocessing as mp
import os
import sys
import threading

import numpy as np
import scipy.linalg
from scipy.special import expn


from . import data_tables as dt
from . import hydrogen_n2 as hn2
from . import helium_level_rates as hl
from . import ion_reactions as ir
from . import photodissociation_branches as pdb
from . import garcia_munoz_network as gmn
from . import norad_helium as nh
from . import photoelectron_yields as b1
from . import reaction_energy as b3
from . import recombination_levels as rl
from . import validity_and_sensitivity as vs

LEVELS = hl.LEVELS
E_LEVEL = hl.E_LEVEL
SMALL = 1.0e-6
C_CMS = 2.99792458e10
M_HE_G = 4.002602*1.66053906660e-24
PI_E2_MC = 0.02654008      # cm^2 Hz (pi e^2 / m_e c)
F_584 = 0.27625            # oscillator strength of 1^1S - 2^1P (NIST ASD)
LAMBDA_584_CM = 58.4334366e-7
HE_CASCADE = 'He_cascade'
H_CASCADE = 'H_cascade'
AMU_G = 1.66053906660e-24
# H 2p: statistically weighted mean of 2p1/2 and 2p3/2 (NIST ASD, 82258.919
# and 82259.158 cm^-1), 82259.078 cm^-1
E_H2P = 82259.078*1.239841984e-4
A_LYA = 6.2649e8           # s^-1, H 2p - 1s (NIST ASD)
# resonance lines transferred by complete redistribution over a Doppler
# profile: absorber (lower level, ground state), upper level made by a
# line absorption (a seed type), wavelength [cm], oscillator strength
# (NIST ASD), absorber mass [g], absorber tables excluded from the
# continuum at the line (the Photochem H table carries Ly-alpha as a
# bin-averaged absorption, which the explicit line replaces)
LINES = {
    'He584': dict(absorber='He', upper='2^1P', lam=LAMBDA_584_CM, f=F_584,
                  mass=M_HE_G, E=E_LEVEL['2^1P'], exclude=()),
    'HLya': dict(absorber='H', upper='H(2p)', lam=121.567e-7, f=0.4164,
                 mass=1.00794*AMU_G, E=E_H2P, exclude=('H',)),
}
SEED_LEVELS = tuple(LEVELS) + ('H(2p)', 'H(2s)')
STOCK_E = dict(E_LEVEL, **{'H(2p)': E_H2P, 'H(2s)': hn2.E_H2S})
# Gates of the strict driver for data that are missing (the adapter's
# excluded-absorber rule: a 1 % gate with
# the bound reported; no invented rates or enthalpies):
#  - He-level partners without an adopted rate: omitted only if the upper
#    bound UNRATED_PARTNER_K_MAX x (sum of their densities) of their loss
#    frequency is below GATE_SHARE of the level's adopted total loss
#    frequency at every layer where the level is populated.
#    UNRATED_PARTNER_K_MAX = 1e-8 cm^3 s^-1: 4.8 times the largest
#    measured row of any level (He(2^1P) + CO2, 2.09e-9, Ukai et al. 1988),
#    3.9 times the largest adopted row (He(2^1S) + C3H4, 2.54e-9, ESTIMATE,
#    penning_trace_partners), and above every classical capture estimate
#    of the penning_missing_partners and penning_oh records (at most
#    3.1e-9 for He(2^1S) + HCN); a larger polarizability raises the
#    capture rate only as alpha^(1/3).
#  - column absorbers whose products cannot be followed (no 0 K enthalpy
#    of the absorber or of a photodissociation product): their opacity
#    stays in the transfer; the energy they absorb from the column's own
#    photons is the named term excluded_absorber_absorption:<absorber> (no
#    products, no seeds); allowed only while that energy is below
#    GATE_SHARE of the column photons' absorbed energy in every layer and
#    in the column.
GATE_SHARE = 1.0e-2
UNRATED_PARTNER_K_MAX = 1.0e-8

# HNC product approximation (adopted choice; HNC is not a
# Photochem species): in these rows of the closed KIDA extraction v2 (its
# HNC section, closed_subset_v2/kida_subset_closed_v2.txt) and in the two
# HNC+ mutual-neutralization estimates, a product HNC is carried as HCN.
# At 0 K this lowers the product enthalpy by dfH0(HNC) - dfH0(HCN)
# = 62.389 kJ/mol = 0.6466 eV (ATcT v1.228) for each event, so the heat the
# ledger gives each such event is larger by that amount than with the HNC
# product.  The driver reports that heat as the separate entry
# 'hnc_as_hcn' (events of each row and their heat); the ledger itself
# executes the rows as carried.
HNC_AS_HCN_REACTIONS = (
    'kida2024:L3662', 'kida2024:L3663', 'kida2024:L3665', 'kida2024:L3668',
    'kida2024:L4842', 'kida2024:L5929', 'kida2024:L7685',
    'estimate_MN:H-,HNC+', 'estimate_MN:HNC+,OH-')


# ------------------------------------------------------------------ channels
# the one validation rule of numeric input (validity_and_sensitivity):
# every caller-supplied value and every callback value is checked with it
# before any zero, threshold or filtering test
nonnegative_real = vs.nonnegative_real


def absorber_nuclei(absorber, species, formulas=None, mechanism=None,
                    omitted=False):
    """Nuclei of a NEUTRAL material absorber, else ValueError.  In the
    species table: charge 0, not the collider M, at least one nucleus.
    Outside the table (e.g. C2H2, C2H4), a name with a charge sign refuses;
    otherwise:
     - omitted channel (no ion, no enthalpy used): the absorber must be a
       gas species of the bound Photochem mechanism
       (data_tables.mechanism_neutral_composition: neutral, composition
       given there), its nuclei that composition;
     - a channel with products (its threshold uses formation enthalpies):
       the absorber must be in the adopted 0 K table
       (data_tables.atct_formulas_0K) with an ATcT formula without a charge
       sign; its nuclei are parsed from the name
       (photodissociation_branches.elements).
    An absorber found in neither refuses (its neutrality cannot be
    established from the driver's data)."""
    sp = species.get(absorber)
    if sp is not None:
        if sp.charge != 0 or absorber == 'M' or not sp.elements:
            raise ValueError('absorber %s is not a neutral material species'
                             % absorber)
        return dict(sp.elements)
    if '+' in absorber or '-' in absorber:
        raise ValueError('absorber %s carries a charge sign' % absorber)
    if omitted:
        mechanism = dt.mechanism_neutral_composition() \
            if mechanism is None else mechanism
        comp = mechanism.get(absorber)
        if comp is None:
            raise ValueError('absorber %s is outside the species table and'
                             ' not a species of the bound Photochem'
                             ' mechanism: its neutrality cannot be'
                             ' established' % absorber)
        return dict(comp)
    formulas = dt.atct_formulas_0K() if formulas is None else formulas
    f = formulas.get(absorber)
    if f is None:
        raise ValueError('absorber %s is outside the species table and not'
                         ' in the adopted 0 K table: its neutrality cannot'
                         ' be established' % absorber)
    core = f.replace('(g)', '').strip()
    if core.endswith('+') or core.endswith('-'):
        raise ValueError('absorber %s is charged in the 0 K table (%s)'
                         % (absorber, f))
    nuclei = pdb.elements(absorber)
    if not nuclei:
        raise ValueError('absorber %s has no nuclei' % absorber)
    return nuclei


def check_primary_channel(absorber, channel, species, formulas=None,
                          mechanism=None):
    """A primary photoionisation channel (ion, neutral fragments) of a
    neutral material absorber (absorber_nuclei) must conserve nuclei and
    charge: the ion a cation (+1) of the species table, every fragment a
    neutral of it, and the nuclei of the absorber equal to those of ion +
    fragments (dissociative channels allowed).  None (the channel omitted)
    is refused where the table has the absorber's parent cation (name +
    '+', same nuclei)."""
    nuclei = absorber_nuclei(absorber, species, formulas, mechanism,
                             omitted=channel is None)
    if channel is None:
        parent = species.get(absorber + '+')
        if parent is not None and parent.charge == 1 and \
                dict(parent.elements) == nuclei:
            raise ValueError('%s: photoionisation omitted although its parent'
                             ' cation %s+ is in the species table'
                             % (absorber, absorber))
        return
    ion, frags = channel
    if ion not in species or species[ion].charge != 1:
        raise ValueError('primary ion %s of %s is not a singly charged'
                         ' cation of the species table' % (ion, absorber))
    got = dict(species[ion].elements)
    for f in frags:
        if f not in species or species[f].charge != 0 or f == 'M':
            raise ValueError('fragment %s of %s is not a neutral of the'
                             ' species table' % (f, absorber))
        for e, n in species[f].elements.items():
            got[e] = got.get(e, 0) + n
    if got != nuclei:
        raise ValueError('primary channel %s -> %s + %s does not conserve'
                         ' nuclei (%r vs %r)' % (absorber, ion, list(frags),
                                                 nuclei, got))


# ------------------------------------------------------------------ kernel
def _E3d(a, d):
    """E3(a) - E3(a + d), elementwise, accurate for small d."""
    a = np.asarray(a, dtype=float)
    d = np.asarray(d, dtype=float)
    a, d = np.broadcast_arrays(a, d)
    out = np.zeros(a.shape)
    big = d > SMALL
    out[big] = expn(3, a[big]) - expn(3, a[big] + d[big])
    s = (~big) & (d > 0.0) & (a > 0.0)
    out[s] = d[s]*expn(2, a[s]) - 0.5*d[s]**2*expn(1, a[s])
    z = (~big) & (d > 0.0) & (a <= 0.0)
    out[z] = d[z] - 0.5*d[z]**2*(-np.log(d[z]) + 1.5 - np.euler_gamma)
    return out


def kernel_column(dtau, j, tau_wind=0.0):
    """Fates of the photons emitted uniformly in layer j: (absorbed
    fraction in each layer, to the wind region, to space, to the bottom);
    the column j of slab_photon_transfer.transfer_matrix."""
    d = np.asarray(dtau, dtype=float)
    n = d.size
    cum = np.concatenate([[0.0], np.cumsum(d)])
    idx = np.arange(n)
    g = np.where(idx > j, cum[idx] - cum[j + 1], cum[j] - cum[np.minimum(
        idx + 1, n)])
    a_top = cum[n] - cum[j + 1]
    a_bot = cum[j]
    dj = d[j]
    if dj <= 0.0:
        P = 0.5*(expn(2, g) - expn(2, g + d))
        P[j] = 0.0
        face = 0.5*float(expn(2, a_top))
        space = 0.5*float(expn(2, a_top + tau_wind))
        bottom = 0.5*float(expn(2, a_bot))
        return P, face - space, space, bottom
    P = (_E3d(g, dj) - _E3d(g + d, dj))/(2.0*dj)
    P[j] = 1.0 - float(_E3d(0.0, dj))/dj
    face = float(_E3d(a_top, dj))/(2.0*dj)
    space = float(_E3d(a_top + tau_wind, dj))/(2.0*dj)
    bottom = float(_E3d(a_bot, dj))/(2.0*dj)
    return P, face - space, space, bottom


# ------------------------------------------------------------------ outcome
class Outcome:
    """What one event (or one seed, summed over its fates) produces at a
    node: local seeds, emitted photons, neutral changes and energies."""
    __slots__ = ('seeds', 'photons', 'neutrals', 'heat', 'absorbed',
                 'recorded', 'named', 'dh_charged', 'stock', 'ionizing',
                 'quenched', 'loss')

    def __init__(self):
        self.seeds = {}
        self.photons = {}       # key -> [photon count, energy eV]
        self.neutrals = {}
        # photons absorbed in the photoionisation channel, by absorber
        # (those of an absorber without a cation in the table included)
        self.ionizing = {}
        # He level quenching events whose products are not carried, by
        # partner (dropped_quench)
        self.quenched = {}
        # gross neutral loss by species [events], the negative parts of
        # the neutral changes of the elementary events (inc); the net
        # change is neutrals, so production = neutrals + loss
        self.loss = {}
        self.heat = 0.0
        self.absorbed = 0.0
        self.recorded = {}
        self.named = {}
        self.dh_charged = 0.0
        self.stock = 0.0

    def add(self, o, f=1.0):
        if f == 0.0:
            return
        for d, src in ((self.seeds, o.seeds), (self.neutrals, o.neutrals),
                       (self.recorded, o.recorded), (self.named, o.named),
                       (self.ionizing, o.ionizing),
                       (self.quenched, o.quenched), (self.loss, o.loss)):
            for k, v in src.items():
                d[k] = d.get(k, 0.0) + f*v
        for k, (c, e) in o.photons.items():
            p = self.photons.setdefault(k, [0.0, 0.0])
            p[0] += f*c
            p[1] += f*e
        self.heat += f*o.heat
        self.absorbed += f*o.absorbed
        self.dh_charged += f*o.dh_charged
        self.stock += f*o.stock

    def photon(self, key, count, energy):
        p = self.photons.setdefault(key, [0.0, 0.0])
        p[0] += count
        p[1] += energy

    def inc(self, d, k, v):
        d[k] = d.get(k, 0.0) + v
        if d is self.neutrals and v < 0.0:
            self.loss[k] = self.loss.get(k, 0.0) - v


# Modules whose state the content hash takes as fixed by their file bytes
# (libraries, and the driver's own modules whose data are bound by the
# pinned-file digests); any other module read by a hashed function is
# followed through the attributes its code names.
_FILE_BOUND_MODULES = ('numpy', 'scipy', 'math', 'functools', 'itertools',
                       'collections', 'os', 'sys', 'hashlib', 'pickle',
                       'dataclasses', 'typing', 'operator', 'builtins')


class _Trace:
    """Traversal state of one content hash: the objects already fed (by
    identity, kept alive so that identities stay unique) and the depth."""

    def __init__(self):
        self.seen = {}
        self.keep = []

    def enter(self, h, obj):
        """True if obj is new (and is now registered); otherwise feeds a
        back reference to its first position (cycles, shared objects)."""
        k = id(obj)
        if k in self.seen:
            h.update(b'ref%d' % self.seen[k])
            return False
        self.seen[k] = len(self.keep)
        self.keep.append(obj)
        return True


def _unreadable(h, what):
    """State the content hash cannot traverse: a random marker, so the key
    never matches (the held outcomes are rebuilt)."""
    h.update(b'unreadable:' + what.encode() + os.urandom(16))


def _feed_module(h, m, names, tr, depth):
    """A module read by a hashed function: its file bytes; for a module not
    in _FILE_BOUND_MODULES also the content of every attribute the
    function's code names (mod.obj.x reads 'obj' and 'x')."""
    import hashlib
    fn = getattr(m, '__file__', None)
    h.update(b'module' + m.__name__.encode())
    if fn and os.path.isfile(fn):
        h.update(hashlib.sha256(open(fn, 'rb').read()).digest())
    else:
        h.update(b'nofile')
    if m.__name__.split('.')[0] in _FILE_BOUND_MODULES:
        return
    for n in sorted(names):
        if n.startswith('__') or not hasattr(m, n):
            continue
        h.update(b'attr' + n.encode())
        feed_digest(h, getattr(m, n), depth + 1, tr)



def feed_callable_digest(h, f, _depth=0, _tr=None):
    """Feed a callable by everything reachable from it, by content (step
    2f, Codex's review of step 2e): functools.partial by its function,
    arguments and keywords; a bound method by its function and its
    instance; a function by module, name, the bytes of its source file (or
    its code object), its defaults, its closure-cell contents and every
    global its code reads -- a callable or object global followed by
    content in turn, a module global by its file bytes and the attributes
    the code names (_feed_module); a callable object by its class, its
    __call__ and its attributes; a builtin by name.  Objects are tracked by
    identity (cycles and shared objects feed a back reference).  State the
    traversal cannot read (a builtin or extension object with hidden
    state, a structure deeper than 60 levels) feeds a random marker: no
    reuse.  Reuse of held outcomes is safe only within what this hash can
    see (see ColumnIonChainHeating, held_outcome_reuse)."""
    import functools
    import hashlib
    import inspect
    import types
    tr = _tr if _tr is not None else _Trace()
    if _depth > 60:
        _unreadable(h, 'depth')
        return
    if not tr.enter(h, f):
        return
    d1 = _depth + 1
    name = adopted_evaluator_name(f)
    if name is not None:
        # an adopted module function: bound by the bytes of the modules
        # it reads, whose data are bound by the reaction-set and pinned-
        # file digests
        feed_adopted_evaluator(h, name)
        return
    if isinstance(f, functools.partial):
        h.update(b'partial')
        feed_digest(h, f.func, d1, tr)
        feed_digest(h, f.args, d1, tr)
        feed_digest(h, f.keywords, d1, tr)
        return
    if isinstance(f, types.MethodType):
        h.update(b'method')
        feed_digest(h, f.__func__, d1, tr)
        feed_digest(h, f.__self__, d1, tr)
        return
    if isinstance(f, types.FunctionType):
        h.update(b'function' + repr((f.__module__, f.__qualname__)).encode())
        try:
            src = inspect.getsourcefile(f)
        except TypeError:
            src = None
        if src and os.path.isfile(src):
            h.update(hashlib.sha256(open(src, 'rb').read()).digest())
        # the code object always (a function defined in a loop or a lambda
        # shares the file with its siblings)
        h.update(f.__code__.co_code)
        feed_digest(h, f.__code__.co_consts, d1, tr)
        feed_digest(h, f.__defaults__, d1, tr)
        feed_digest(h, f.__kwdefaults__, d1, tr)
        for cell in (f.__closure__ or ()):
            try:
                v = cell.cell_contents
            except ValueError:
                h.update(b'empty-cell')
                continue
            feed_digest(h, v, d1, tr)
        names = _code_names(f.__code__)
        g = f.__globals__
        for name in sorted(names):
            if name not in g:
                continue
            v = g[name]
            h.update(b'g' + name.encode())
            if isinstance(v, types.ModuleType):
                _feed_module(h, v, names, tr, d1)
            else:
                feed_digest(h, v, d1, tr)
        return
    if isinstance(f, (types.BuiltinFunctionType, np.ufunc, type)):
        h.update(b'builtin' + repr(f).encode())
        return
    if hasattr(f, '__dict__') or hasattr(f, '__slots__'):
        h.update(b'callable-object' + type(f).__qualname__.encode())
        feed_digest(h, type(f).__call__, d1, tr)
        if hasattr(f, '__dict__'):
            feed_digest(h, vars(f), d1, tr)
        else:
            feed_digest(h, {k: getattr(f, k) for k in f.__slots__
                            if hasattr(f, k)}, d1, tr)
        return
    _unreadable(h, type(f).__name__)


ADOPTED_EVALUATORS = ('column_reaction_set.rate_coefficient',
                      'ion_reactions.coefficient')


def _code_digest(f):
    """sha256 of a function's code object (bytecode, constants, names),
    defaults and keyword defaults."""
    import hashlib
    h = hashlib.sha256()
    c = f.__code__
    h.update(c.co_code)
    h.update(repr((c.co_consts, c.co_names, c.co_varnames)).encode())
    h.update(repr((f.__defaults__, f.__kwdefaults__)).encode())
    return h.hexdigest()


def _bind_adopted_evaluators():
    """The trusted binding of the adopted rate evaluators, captured ONCE at
    the import of this module (step 2g, Codex's review of step 2f): the
    original function objects, the digests of their code objects, the
    import graph of the modules they read (every module reachable through
    module globals from column_reaction_set and ion_reactions inside the
    scratch tree, and ion_kinetics, which ion_reactions imports inside a
    function) with the identity of every module attribute and the code
    digest of every function attribute, the bytes of those modules, and
    the bytes of every data file the evaluators read: shared_rates.txt
    and every source it records (the Fortran rate sources, the provider
    modules, the literature tables and pages, the KIDA extraction, the 0 K
    table, the mechanism)."""
    import hashlib
    import importlib
    import re
    import types
    root = os.path.dirname(os.path.abspath(__file__))
    mods = {}

    def walk(m):
        if m.__name__.rsplit('.', 1)[-1] in mods:
            return
        mods[m.__name__.rsplit('.', 1)[-1]] = m
        for v in vars(m).values():
            if isinstance(v, types.ModuleType):
                fn = getattr(v, '__file__', None)
                if fn and os.path.abspath(fn).startswith(root):
                    walk(v)
    crs = importlib.import_module('.column_reaction_set', __package__)
    walk(crs)
    walk(ir)
    walk(importlib.import_module('.ion_kinetics', __package__))
    funcs = {}
    for name in ADOPTED_EVALUATORS:
        mn, fn = name.rsplit('.', 1)
        f = getattr(mods[mn], fn)
        funcs[name] = dict(obj=f, module=mods[mn], attr=fn,
                           code=_code_digest(f))
    snapshot = {}
    for mn, m in mods.items():
        snapshot[mn] = {}
        for k, v in vars(m).items():
            if k.startswith('__'):
                continue
            snapshot[mn][k] = (id(v), _code_digest(v)
                               if isinstance(v, types.FunctionType) else None)
    files = {}
    for mn, m in sorted(mods.items()):
        files[os.path.abspath(m.__file__)] = hashlib.sha256(
            open(m.__file__, 'rb').read()).hexdigest()
    shared = mods['shared_rates'].OUT
    raw = open(shared, 'rb').read()
    files[shared] = hashlib.sha256(raw).hexdigest()
    for line in raw.decode().splitlines():
        m_ = re.match(r'^# source sha256 ([0-9a-f]{64})  (\S+)$', line)
        if m_:
            path = os.path.normpath(os.path.join(root, m_.group(2)))
            files[path] = hashlib.sha256(open(path, 'rb').read()).hexdigest()
    keep = [mods[mn].__dict__ for mn in mods]      # identities stay valid
    return dict(funcs=funcs, modules=mods, snapshot=snapshot, files=files,
                keep=keep)


_ADOPTED = _bind_adopted_evaluators()


def adopted_binding_intact():
    """True if every module of the adopted evaluators' import graph still
    holds the attribute objects it held at import (no rebinding) and every
    function attribute still has its code (no replaced code object)."""
    import types
    for mn, m in _ADOPTED['modules'].items():
        snap = _ADOPTED['snapshot'][mn]
        cur = {k: v for k, v in vars(m).items() if not k.startswith('__')}
        if set(cur) != set(snap):
            return False
        for k, v in cur.items():
            i, code = snap[k]
            if id(v) != i:
                return False
            if code is not None and (not isinstance(v, types.FunctionType)
                                     or _code_digest(v) != code):
                return False
    return True


def adopted_evaluator_name(f):
    """The name of the adopted rate evaluator f is, or None: f must be the
    ORIGINAL function object captured at import, the module attribute must
    still be that object with its code unchanged, and the whole binding
    must be intact (adopted_binding_intact).  A replacement, even one
    placed in the adopted module attribute, is not adopted."""
    for name, rec in _ADOPTED['funcs'].items():
        if f is rec['obj']:
            if getattr(rec['module'], rec['attr'], None) is not f:
                return None
            if _code_digest(f) != rec['code']:
                return None
            return name if adopted_binding_intact() else None
    return None


def feed_adopted_evaluator(h, name):
    """An adopted evaluator: its name, the code digest captured at import
    and the import-time bytes digests of every module and data file it
    reads (_ADOPTED['files'])."""
    h.update(b'adopted:' + name.encode())
    h.update(_ADOPTED['funcs'][name]['code'].encode())
    for path in sorted(_ADOPTED['files']):
        h.update(path.encode() + _ADOPTED['files'][path].encode())


def _code_names(code):
    """Every global and attribute name a code object and its nested code
    objects (comprehensions, inner functions) can read."""
    import types
    out = set(code.co_names)
    for c in code.co_consts:
        if isinstance(c, types.CodeType):
            out |= _code_names(c)
    return out


def feed_digest(h, obj, _depth=0, _tr=None):
    """Feed the complete content of obj into the hash h: type tags, dict
    keys and values (sorted by the repr of the key), sequences in order,
    numpy arrays by dtype, shape and bytes, floats exactly (repr), objects
    by their attributes, callables by everything reachable from them
    (feed_callable_digest).  Objects are tracked by identity within one
    hash (cycles, shared objects: back references).  Two objects feed the
    same bytes only if their contents are equal; what cannot be traversed
    by content (or lies deeper than 60 levels) feeds a random marker, so
    the key never matches."""
    tr = _tr if _tr is not None else _Trace()
    if _depth > 60:
        _unreadable(h, 'depth')
        return
    d1 = _depth + 1
    if isinstance(obj, (float, np.floating)):
        h.update(b'f' + repr(float(obj)).encode())
    elif isinstance(obj, (bool, np.bool_, int, np.integer, str, bytes,
                          type(None))):
        h.update(b's' + type(obj).__name__.encode() + repr(obj).encode())
    elif callable(obj) and not isinstance(obj, type):
        feed_callable_digest(h, obj, _depth, tr)
    elif not tr.enter(h, obj):
        return
    elif isinstance(obj, dict):
        h.update(b'{%d' % len(obj))
        for k in sorted(obj, key=repr):
            feed_digest(h, k, d1, tr)
            feed_digest(h, obj[k], d1, tr)
        h.update(b'}')
    elif isinstance(obj, (list, tuple)):
        h.update(b'(%s%d' % (type(obj).__name__.encode(), len(obj)))
        for v in obj:
            feed_digest(h, v, d1, tr)
        h.update(b')')
    elif isinstance(obj, (set, frozenset)):
        h.update(b'set')
        feed_digest(h, tuple(sorted(obj, key=repr)), d1, tr)
    elif isinstance(obj, np.ndarray):
        a = np.ascontiguousarray(obj)
        h.update(b'A' + a.dtype.str.encode() + repr(a.shape).encode())
        if a.dtype == object:
            for v in a.ravel():
                feed_digest(h, v, d1, tr)
        else:
            h.update(a.tobytes())
    elif isinstance(obj, type):
        h.update(b'type' + repr(obj).encode())
    elif hasattr(obj, '__dict__'):
        h.update(b'o' + type(obj).__qualname__.encode())
        feed_digest(h, vars(obj), d1, tr)
    elif hasattr(obj, '__slots__'):
        h.update(b'o' + type(obj).__qualname__.encode())
        feed_digest(h, {k: getattr(obj, k) for k in obj.__slots__
                        if hasattr(obj, k)}, d1, tr)
    else:
        _unreadable(h, type(obj).__name__)


def _ordered_sum(start, values):
    """start + v0 + v1 + ... added left to right (np.add.accumulate is
    the sequential recurrence, so this equals the Python loop)."""
    if values.size == 0:
        return start
    return float(np.add.accumulate(np.concatenate(([start], values)))[-1])


_OUTCOME_DICTS = ('seeds', 'neutrals', 'recorded', 'named', 'ionizing',
                  'quenched', 'loss')
_OUTCOME_SCALARS = ('heat', 'absorbed', 'dh_charged', 'stock')


def accumulate_events(ab, la, ca, ia, zs, rates, Es, casc, lev, dz):
    """The transfer's sums at one absorbing layer for its events in serial
    order (outcome zs[k] absorbed at rate rates[k], photon energy Es[k],
    cascade flag, He level index or -1), identical to the event loop
        ab.add(z, rate); ia += rate*E*dz; ca += rate*E*dz (cascade);
        la[level] += rate; nx[k2] += (rate*c2, rate*e2)
    : every key and field is summed by an ordered cumulative sum over the
    events that carry it, starting from its current value (a key is
    present afterwards if it was present or an event carried it;
    Outcome.add skips an event of rate 0, the other sums do not).
    Returns (ab, la, nx, ca, ia)."""
    n = len(zs)
    if n == 0:
        return ab, la, {}, ca, ia
    # distinct outcomes and the keys they carry
    idx = {}
    zi = np.empty(n, dtype=np.int64)
    uniq = []
    for k, z in enumerate(zs):
        u = idx.get(id(z))
        if u is None:
            u = idx[id(z)] = len(uniq)
            uniq.append(z)
        zi[k] = u
    m = len(uniq)
    live = rates != 0.0
    for field in _OUTCOME_DICTS:
        keys = {}
        for z in uniq:
            for k in getattr(z, field):
                keys.setdefault(k, len(keys))
        if not keys:
            continue
        V = np.zeros((m, len(keys)))
        P = np.zeros((m, len(keys)), dtype=bool)
        for u, z in enumerate(uniq):
            for k, v in getattr(z, field).items():
                V[u, keys[k]] = v
                P[u, keys[k]] = True
        d = getattr(ab, field)
        for k, c in keys.items():
            sel = P[zi, c] & live
            if not np.any(sel):
                continue
            d[k] = _ordered_sum(d.get(k, 0.0), rates[sel]*V[zi[sel], c])
    for field in _OUTCOME_SCALARS:
        V = np.array([getattr(z, field) for z in uniq], dtype=float)
        setattr(ab, field, _ordered_sum(getattr(ab, field),
                                        rates[live]*V[zi[live]]))
    # photons: the absorbed outcome (live events) and the next generation
    # (every event)
    keys = {}
    for z in uniq:
        for k in z.photons:
            keys.setdefault(k, len(keys))
    nx = {}
    if keys:
        C = np.zeros((m, len(keys)))
        Ee = np.zeros((m, len(keys)))
        P = np.zeros((m, len(keys)), dtype=bool)
        for u, z in enumerate(uniq):
            for k, (c, e) in z.photons.items():
                C[u, keys[k]] = c
                Ee[u, keys[k]] = e
                P[u, keys[k]] = True
        for k, col in keys.items():
            sel_all = P[zi, col]
            sel = sel_all & live
            if np.any(sel):
                p = ab.photons.setdefault(k, [0.0, 0.0])
                p[0] = _ordered_sum(p[0], rates[sel]*C[zi[sel], col])
                p[1] = _ordered_sum(p[1], rates[sel]*Ee[zi[sel], col])
            if np.any(sel_all):
                nx[k] = (_ordered_sum(0.0, rates[sel_all]*C[zi[sel_all], col]),
                         _ordered_sum(0.0, rates[sel_all]*Ee[zi[sel_all],
                                                            col]))
    w = rates*Es*dz
    ia = _ordered_sum(ia, w)
    ca = _ordered_sum(ca, w[casc])
    for lv in range(la.size):
        sel = lev == lv
        if np.any(sel):
            la[lv] = _ordered_sum(float(la[lv]), rates[sel])
    return ab, la, nx, ca, ia


def copy_outcome(o):
    """An independent copy of an Outcome (its dicts and photon lists)."""
    c = Outcome()
    for d in ('seeds', 'neutrals', 'ionizing', 'quenched', 'loss',
              'recorded', 'named'):
        setattr(c, d, dict(getattr(o, d)))
    c.photons = {k: list(v) for k, v in o.photons.items()}
    for x in ('heat', 'absorbed', 'dh_charged', 'stock'):
        setattr(c, x, getattr(o, x))
    return c


class RateValueRefusal(ValueError):
    """A rate callback or scale returned a non-finite, negative or bool
    value: refused wherever it is met."""


def _side(rx, which):
    return dict(getattr(rx, which))


# ------------------------------------------------- layers on processes
# The layer stages of an outer iteration (local outcomes, absorption
# outcomes, seed vectors and emission columns, the B2 node solves) are
# independent between layers.  With workers > 1 they run on forked
# processes that inherit the driver at the moment of the fork (caches
# included); each returns its results and the cache entries it made,
# which the parent merges before the next stage.  The parent assembles A
# and s0 and adds the results in the serial order, so the result equals
# the serial path's to the last bit (by construction; no installed test
# compares the two paths).
# One driver at a time may run layer stages on processes in a parent
# process (the forked processes find it in _FORKED_DRIVER): a second
# driver entering a layer stage while one is active (e.g. from another
# thread) refuses.
_FORKED_DRIVER = None


def _layer_task(args):
    name, items = args
    return getattr(_FORKED_DRIVER, name)(items)


def _one_blas_thread():
    try:
        import threadpoolctl
        threadpoolctl.threadpool_limits(1)
    except ImportError:
        pass


# The one owner of the frozen parent heap for every worker pool of this
# package (the layer stages here and the Spencer-Fano solves of
# native_grid_ion_chain.SpencerFanoCache): the process id of the call that
# froze it, or None.  gc.freeze()/gc.unfreeze() act on the whole
# interpreter and do not nest, so a second (nested or concurrent) pool, a
# forked worker (it inherits the owner and the frozen objects) or a heap
# frozen by someone else leaves the GC state untouched.
_HEAP_FREEZE_OWNER = None
_HEAP_FREEZE_LOCK = threading.Lock()


@contextlib.contextmanager
def parent_heap_frozen_for_fork(context):
    """For the lifetime of a worker pool created from `context` (enter
    before the pool is created, leave after it is torn down): move the
    parent's GC-tracked objects to the permanent generation (gc.freeze)
    before the fork, and return them in the creating parent afterwards
    (gc.unfreeze, also on an exception).  Why: a collection in a forked
    worker writes the GC header of every inherited container object and so
    copies those pages (measured: ~28 % of the parent heap per worker per
    full collection, 1.2-1.5 s per 0.9 M objects; 0.04 s and no copy with
    the objects frozen).  Collection order enters no computed number.
    Bypassed, with the GC state untouched, unless the start method is fork,
    nothing is frozen already and no owner is active.  The prior enabled or
    disabled state of the collector is restored.  Yields True when this
    call owns the freeze."""
    global _HEAP_FREEZE_OWNER
    pid = os.getpid()
    owner = False
    if context.get_start_method() == 'fork' and gc.get_freeze_count() == 0:
        with _HEAP_FREEZE_LOCK:
            if _HEAP_FREEZE_OWNER is None:
                _HEAP_FREEZE_OWNER = pid
                owner = True
    if not owner:
        yield False
        return
    enabled = gc.isenabled()
    try:
        gc.freeze()
        yield True
    finally:
        try:
            # only the creating parent thaws; a forked worker never returns here
            if os.getpid() == pid:
                gc.unfreeze()
                if enabled:
                    gc.enable()
                else:
                    gc.disable()
        finally:
            _HEAP_FREEZE_OWNER = None


# ------------------------------------------------------------------ driver
class ColumnIonChainHeating:
    """Inputs, bottom (0) to top (nz-1), one entry per layer:
      dz [cm], T [K], neutral_densities [{species: cm^-3}];
      absorbers {species: photodissociation_branches.f3_tables(...)}: the
        column's ground-state absorbers of its own photons;
      primary_channels {absorber: (ion, fragments)} of the photoionisation
        channel, or {absorber: None} for an absorber without a cation in
        the species table: its photoionisation is DROPPED (no ion), its
        absorbed energy is the named term 'dropped_ionization' and its
        photons are reported with their share (result 'dropped_ionization');
        an absorber with photoionisation and no entry refuses;
      neutral_densities: the column composition; B2 receives every neutral
        of the species table (the collider M excepted), zero where the
        column does not carry it (listed per node in
        'neutrals_set_to_zero'); column species outside the table are
        absorbers only (listed in 'neutrals_outside_table');
      tau_wind(E [eV]) optical depth of the wind above the face;
      species, reactions: Codex's Species / Reaction records (B2);
      solve_ion_kinetics: B2 (Codex's solver, or the stand-in);
      degradation(j, n_e) -> Spencer-Fano Solution at node j for that
        electron density (electron_state 'updated'), or
        fixed_degradation [Solution per node] (electron_state 'fixed');
      transport_time [s] per node (B4: H^2/K_zz and the advection time,
        the shorter);
      photochemical_rates [{key: s^-1}] per node (B2 one-body rates);
      excited_level_photoionization [{level: [(E_photon eV, nu s^-1)]}]
        per node: the stellar photoionization of each level; required for
        every populated level (an empty list states 'none');
      excited_level_cross_sections {level: sigma(E eV) [cm^2]}: required
        for every populated level (the column's own photons);
      recombination_levels 'resolved' | 'ground_only';
      singlet_routing: how excited-singlet recombinations, singlet n >= 3
        excitations and q_singlets_n3 end: 'garcia_munoz_2025' (adopted:
        2^1S / 2^1P in the ratio of the effective case-B coefficients of
        Garcia Munoz 2025, network lines 43 and 45), or the limits
        '2^1S', '2^1P' (sensitivity);
      penning_ionization_fraction (1 adopted, 0.5 sensitivity);
      edge_rate_scale (1; 0.5/2 sensitivity of the below-range edge rates);
      mechanism_species: optional set; every neutral tendency must be one;
      photon_energy_digits: photons of a continuum are binned at their
        energy rounded to this many decimals of an eV (9);
      reaction_set: the record of column_reaction_set.load (its digests
        are recorded; the executed identifiers must equal its complete
        executed set: a missing or an extra identifier refuses);
      rate_status(reaction, T) -> status string (e.g. 'inside', 'edge',
        'range not stated'): called for every reaction at every node in
        the acceptance and recorded; a status starting with 'refuse'
        refuses;
      acceptance_checks: callables check(column, result) -> record, called
        in the acceptance and recorded (e.g. the shared-rate module's
        three-body check); an exception refuses;
      rate_coefficient(reaction, T, photochemical_rates): the evaluator of
        the reaction records (default Codex's ion_reactions.coefficient),
        returning the UNSCALED coefficient; rate_scales {identifier:
        factor} applied at every node, or a list of such mappings, one per
        node (e.g. validity_and_sensitivity.extended_rate_scales: the rows
        evaluated above their published range at each node's T): the
        sensitivity factors.  Both are passed to B2 and used, the same way
        (validity evaluated first, the factor applied once), for the
        column's events and energies;
      workers: processes for the layer stages (1: in this process; > 1:
        forked processes, fork start method, one BLAS thread each); the
        result does not depend on it.  One driver at a time per parent
        process may use processes (a second one refuses);
      held_outcome_reuse: the reuse of held outcomes from a restart state
        when a caller-supplied callable enters them (the rate evaluator):
        'adopted' (default, conservative): reuse only with an adopted
        module function (column_reaction_set.rate_coefficient,
        ion_reactions.coefficient); with any other evaluator no reuse
        across calls; 'traced': reuse keyed by the content hash of the
        evaluator (feed_digest follows globals, closures, defaults,
        partial arguments and attributes by content); reuse with a
        caller-supplied callable is safe only within what that hash can
        see (state held in extension objects or reached by other means is
        not seen); 'never': no reuse.
    """

    def __init__(self, *, dz, T, neutral_densities, absorbers,
                 primary_channels, tau_wind, species, reactions,
                 solve_ion_kinetics, transport_time, degradation=None,
                 fixed_degradation=None, electron_state='updated',
                 initial_electron_density=None, photochemical_rates=None,
                 excited_level_photoionization=None,
                 excited_level_cross_sections=None,
                 recombination_levels='resolved',
                 singlet_routing='garcia_munoz_2025',
                 penning_ionization_fraction=1.0, penning_table=None,
                 edge_rate_scale=1.0, line_points=81, mechanism_species=None,
                 photon_energy_digits=9, rate_coefficient=None,
                 rate_scales=None, reaction_set=None, rate_status=None,
                 h2s_mixing='seaton_1955',
                 acceptance_checks=(),
                 tol=1e-10, max_outer=60, strict=True, workers=1,
                 held_outcome_reuse='adopted'):
        self.dz = vs.positive_reals(dz, 'layer thicknesses')
        self.nz = self.dz.size
        if self.dz.ndim != 1 or self.nz < 1:
            raise ValueError('layer thicknesses must be a 1-D list')
        self.T = vs.positive_reals(T, 'temperatures')
        if self.T.shape != self.dz.shape:
            raise ValueError('one temperature for each layer')
        if not isinstance(species, dict) or 'e-' not in species or any(
                not isinstance(k, str) or getattr(v, 'charge', None)
                not in (-1, 0, 1) or isinstance(v.charge, bool)
                for k, v in species.items()):
            raise ValueError('species: a table {name: Species} with charges'
                             ' -1, 0 or +1 and the electron e-')
        self.n = [dict(d) for d in neutral_densities]
        if len(self.n) != self.nz:
            raise ValueError('one neutral density mapping for each layer')
        for d in self.n:
            for k, v in list(d.items()):
                if not isinstance(k, str):
                    raise ValueError('neutral name %r is not a string' % k)
                d[k] = nonnegative_real(v, 'density of %s' % k)
                if getattr(species.get(k), 'charge', 0) != 0:
                    raise ValueError('%s is charged, not a neutral density'
                                     % k)
        # the neutrals of the species table B2 receives (every one, zero
        # where the column composition does not carry it)
        self.neutral_species = sorted(
            s for s, v in species.items()
            if getattr(v, 'charge', 0) == 0 and s != 'M')
        self.zero_neutrals = [sorted(s for s in self.neutral_species
                                     if s not in d) for d in self.n]
        self.outside_table = sorted(set().union(*self.n)
                                    - set(self.neutral_species))
        self.tt = vs.positive_reals(transport_time, 'transport times')
        if self.tt.shape != self.dz.shape:
            raise ValueError('one transport time for each layer')
        if not isinstance(absorbers, dict):
            raise ValueError('absorbers: a table {name: absorber table}')
        # every absorber table checked before any interpolation or branch
        # filtering (validity_and_sensitivity.check_absorber_table)
        self.absorbers = {s: vs.check_absorber_table(s, t)
                          for s, t in absorbers.items()}
        self.primary = dict(primary_channels)
        dt.check_pinned_files()
        formulas = dt.atct_formulas_0K()
        mechanism = dt.mechanism_neutral_composition()
        for s, ch in self.primary.items():
            check_primary_channel(s, ch, species, formulas, mechanism)
        # Omitting a channel (None) is an approximation: the photon makes no
        # ion, and its photoelectron is not degraded either (no secondary
        # ionization, excitation or heat); its whole energy is the named
        # term 'dropped_ionization'.  Allowed only where the species table
        # has no parent cation of the absorber.
        self.dropped_absorbers = sorted(s for s, ch in self.primary.items()
                                        if ch is None)
        self.tau_wind = tau_wind
        self.species = species
        self.reactions = list(reactions)
        self.solve = solve_ion_kinetics
        self.degradation = degradation
        self.fixed_sf = fixed_degradation
        if electron_state not in ('updated', 'fixed'):
            raise ValueError(electron_state)
        if electron_state == 'updated' and degradation is None:
            raise ValueError('electron_state updated needs degradation()')
        if electron_state == 'fixed' and fixed_degradation is None:
            raise ValueError('electron_state fixed needs the solutions')
        if fixed_degradation is not None and \
                len(fixed_degradation) != self.nz:
            raise ValueError('one Spencer-Fano solution for each layer (%d'
                             ' for %d layers)' % (len(fixed_degradation),
                                                  self.nz))
        self.electron_state = electron_state
        if initial_electron_density is None:
            self.ne0 = np.zeros(self.nz)
        else:
            if len(initial_electron_density) != self.nz:
                raise ValueError('one initial electron density for each'
                                 ' layer')
            self.ne0 = np.array([nonnegative_real(
                v, 'initial electron density') for v in
                initial_electron_density])
        self.pr = photochemical_rates or [{} for _ in range(self.nz)]
        if len(self.pr) != self.nz:
            raise ValueError('one photochemical rate mapping for each layer')
        self.pr = [{k: nonnegative_real(v, 'photochemical rate %s' % k)
                    for k, v in d.items()} for d in self.pr]
        self.lev_pi = excited_level_photoionization or \
            [{} for _ in range(self.nz)]
        # 2^3S: the wind's definition; 2^1S, 2^1P: NORAD (Nahar 2010) with
        # the thresholds at the NIST energies (adopted choice)
        self.lev_sigma = {'2^3S': hl.sigma_HeI23S,
                          '2^1S': nh.cross_section_function('2^1S'),
                          '2^1P': nh.cross_section_function('2^1P')}
        if excited_level_cross_sections is not None:
            self.lev_sigma = dict(excited_level_cross_sections)
        for lev, f in self.lev_sigma.items():
            if lev not in E_LEVEL or not (f is None or callable(f)):
                raise ValueError('level cross section of %r is not a'
                                 ' function of a He level' % lev)
        if recombination_levels not in ('resolved', 'ground_only'):
            raise ValueError(recombination_levels)
        self.rec_mode = recombination_levels
        if singlet_routing not in ('garcia_munoz_2025', '2^1S', '2^1P'):
            raise ValueError(singlet_routing)
        self.singlet_routing = singlet_routing
        self.f_ion = nonnegative_real(penning_ionization_fraction,
                                      'Penning ionization fraction')
        if self.f_ion > 1.0:
            raise ValueError('Penning ionization fraction %r above 1'
                             % self.f_ion)
        self.ptable = penning_table
        for r in (penning_table if penning_table is not None
                  else dt.penning_rate_table()):
            if r.get('form') not in ('CONST', 'L74') or \
                    len(r.get('params', ())) != {'CONST': 1, 'L74': 2}[
                        r['form']]:
                raise ValueError('Penning table row %r' % (r,))
            # products_dropped: a bool, authorized only for the pairs of
            # data_tables.PRODUCTS_DROPPED_PAIRS (C2H2 and the trace partners
            # without a parent cation in the ion set)
            dt.check_penning_row(r)
            for x in r['params']:
                nonnegative_real(x, 'Penning parameter of %s + %s'
                                 % (r['level'], r['partner']))
        self.edge_scale = nonnegative_real(edge_rate_scale,
                                           'edge rate scale')
        for v, what, lo, hi in ((line_points, 'line_points', 3, 100001),
                                (photon_energy_digits,
                                 'photon_energy_digits', 0, 15),
                                (max_outer, 'max_outer', 1, 100000)):
            if isinstance(v, (bool, np.bool_)) or not isinstance(
                    v, (int, np.integer)) or not lo <= v <= hi:
                raise ValueError('%s is %r: not an integer in [%d, %d]'
                                 % (what, v, lo, hi))
        self.nx = int(line_points)
        self.digits = int(photon_energy_digits)
        self.rate_coefficient = rate_coefficient or ir.coefficient
        if h2s_mixing not in ('seaton_1955', 'pengelly_seaton_1964', 'none'):
            raise ValueError(h2s_mixing)
        self.h2s_mixing = h2s_mixing
        count = Counter(rx.identifier for rx in self.reactions)
        twice = sorted(k for k, v in count.items() if v > 1)
        if twice:
            raise ValueError('reaction identifiers executed more than once:'
                             ' %s' % twice)
        ids = set(count)
        # provenance of the reaction set (column_reaction_set.load record):
        # the executed identifiers must equal its executed set, with
        # multiplicity
        self.reaction_set = reaction_set
        if reaction_set is not None:
            expected = Counter(reaction_set['executed_identifiers'])
            extra = sorted((count - expected).elements())
            missing = sorted((expected - count).elements())
            if extra or missing:
                raise ValueError('executed identifiers differ from the'
                                 ' expected active set: extra %s, missing %s'
                                 % (extra, missing))
        self.rate_status = rate_status
        self.acceptance_checks = tuple(acceptance_checks)
        if isinstance(rate_scales, (list, tuple)):
            if len(rate_scales) != self.nz:
                raise ValueError('one rate scale mapping per layer')
            self.rate_scales = [dict(d) for d in rate_scales]
            each = self.rate_scales
        else:
            self.rate_scales = dict(rate_scales or {})
            each = [self.rate_scales]
        for d in each:
            for k, v in d.items():
                if k not in ids:
                    raise ValueError('rate scale for an unknown reaction %s'
                                     % k)
                d[k] = nonnegative_real(v, 'rate scale of %s' % k)
        if mechanism_species is not None and not all(
                isinstance(x, str) for x in mechanism_species):
            raise ValueError('mechanism_species: names (strings)')
        self.mech = mechanism_species
        self.tol = nonnegative_real(tol, 'tol')
        if not 0.0 < self.tol < 1.0:
            raise ValueError('tol is %r: not in (0, 1)' % tol)
        self.max_outer = int(max_outer)
        if isinstance(workers, (bool, np.bool_)) or int(workers) != workers \
                or workers < 1:
            raise ValueError('workers is %r: not a positive integer'
                             % (workers,))
        self.workers = int(workers)
        if held_outcome_reuse not in ('adopted', 'traced', 'never'):
            raise ValueError('held_outcome_reuse %r: adopted, traced or'
                             ' never' % (held_outcome_reuse,))
        self.held_outcome_reuse = held_outcome_reuse
        if not isinstance(strict, (bool, np.bool_)):
            raise ValueError('strict is %r: not a bool' % strict)
        self.strict = bool(strict)
        for chk in acceptance_checks:
            if not callable(chk):
                raise ValueError('acceptance check %r is not callable' % chk)
        for f, what in ((tau_wind, 'tau_wind'),
                        (solve_ion_kinetics, 'solve_ion_kinetics'),
                        (rate_coefficient, 'rate_coefficient'),
                        (rate_status, 'rate_status'),
                        (degradation, 'degradation')):
            if f is not None and not callable(f):
                raise ValueError('%s is not callable' % what)
        self.h0 = pdb.enthalpies_0K()
        # the three-body collider M is unchanged by its reactions
        self.h0['M'] = 0.0
        # HNC product approximation: the rows present, each a non-radiative
        # reaction with one HCN product; the isomer energy from the table
        self.hnc_rows = [rx.identifier for rx in self.reactions
                         if rx.identifier in HNC_AS_HCN_REACTIONS]
        for rx in self.reactions:
            if rx.identifier in HNC_AS_HCN_REACTIONS and (
                    dict(rx.products).get('HCN') != 1
                    or 'Photon' in rx.products):
                raise ValueError('%s: not the recorded HNC product row'
                                 % rx.identifier)
        self.hnc_isomer_energy = self.h('HNC') - self.h('HCN')
        # column absorbers whose products cannot be followed (gate 2): a
        # 0 K enthalpy is needed for the absorber and the products of every
        # photodissociation branch with a nonzero yield, and for the
        # absorber, ion and fragments of a photoionisation channel (an
        # absorber whose absorption is all unassigned, or whose
        # photoionisation is dropped, needs none)
        self.untracked_absorbers = {}
        for sname, tab in self.absorbers.items():
            need = []
            for b, (prods, qwl, qy) in tab['branches'].items():
                if np.any(np.asarray(qy) > 0.0):
                    need += [sname] + list(prods)
            pc = self.primary.get(sname)
            if pc is not None and np.any(np.asarray(tab['ionisation']) > 0.0):
                need += [sname, pc[0]] + list(pc[1])
            missing = sorted({p_ for p_ in need if p_ not in self.h0})
            if missing:
                self.untracked_absorbers[sname] = missing
        self.has_collider = any('M' in rx.reactants for rx in self.reactions)
        if any('M' in d for d in neutral_densities):
            raise ValueError("'M' is the collider, not an input density")
        self.I_He = self.h0['He+'] - self.h0['He']
        self.check_level_photoionization_input()
        self.charged = sorted(s for s, v in species.items()
                              if getattr(v, 'charge', 0) != 0)
        if 'e-' not in self.charged:
            raise ValueError("species must contain the electron 'e-'")
        self.types = self.charged + list(SEED_LEVELS)
        self.ti = {t: k for k, t in enumerate(self.types)}
        self.nt = len(self.types)
        self.N = self.nz*self.nt
        self.h_two_y, self.h_two_n = hn2.two_photon_spectrum()
        y, nb = dt.two_photon_spectrum()
        self.two_y, self.two_n = y, nb*2.0/nb.sum()
        self.rad = dt.helium_radiative_data()
        self.diag = dict(edge_rates_used=False,
                         below_threshold_absorption=set())
        self._layer_diag = {}

    # ------------------------------------------------------- opacities
    def h(self, s):
        if s not in self.h0:
            raise KeyError('no 0 K enthalpy of formation for %s' % s)
        return self.h0[s]

    def _split(self, s, E):
        key = (s, E)
        if key not in self._split_cache:
            c = pdb.channel_split(self.absorbers[s], E)
            what = 'cross section of %s at %.6f eV' % (s, E)
            for k in ('absorption', 'ionisation', 'dissociation',
                      'unassigned'):
                nonnegative_real(c[k], '%s (%s)' % (what, k))
            for b, (_, sig) in c['branches'].items():
                nonnegative_real(sig, '%s (branch %s)' % (what, b))
            self._split_cache[key] = c
        return self._split_cache[key]

    def wind_optical_depth(self, E):
        """tau_wind(E), checked (finite, nonnegative)."""
        return nonnegative_real(self.tau_wind(E),
                                'wind optical depth at %.6f eV' % E)

    def singlet_split(self, T):
        if self.singlet_routing == 'garcia_munoz_2025':
            f, _ = gmn.singlet_split(T), None
            return f
        other = '2^1P' if self.singlet_routing == '2^1S' else '2^1S'
        return {self.singlet_routing: 1.0, other: 0.0}

    def kappa_parts(self, E, with_levels=True):
        """{absorber: kappa per layer [cm^-1]} at photon energy E."""
        out = {}
        for s in self.absorbers:
            sig = self._split(s, E)['absorption']
            if sig > 0.0:
                out[s] = np.array([self.n[j].get(s, 0.0)*sig
                                   for j in range(self.nz)])
        if with_levels:
            for lev in LEVELS:
                pop = self.n_level[:, LEVELS.index(lev)]
                if np.any(pop > 0.0):
                    if self.lev_sigma.get(lev) is None:
                        raise ValueError('photoionization cross section of'
                                         ' He(%s) not given (level'
                                         ' populated)' % lev)
                    sig = nonnegative_real(
                        self.lev_sigma[lev](E), 'photoionization cross'
                        ' section of He(%s) at %.6f eV' % (lev, E))
                    if sig > 0.0 and E + E_LEVEL[lev] - self.I_He < -1e-9:
                        raise ValueError('photoionization cross section of'
                                         ' He(%s) positive at %.6f eV, below'
                                         ' its threshold %.6f eV'
                                         % (lev, E, self.level_threshold(lev)))
                    if sig > 0.0:
                        out['He(%s)' % lev] = pop*sig
        return out

    # ------------------------------------------------------- B1 events
    def level_threshold(self, lev):
        """Photoionization threshold [eV] of He(lev): I(He, 0 K, ATcT) -
        E(lev), the convention of photoionization_event (an event below it,
        by more than 1e-9 eV, makes no ion)."""
        return self.I_He - E_LEVEL[lev]

    def check_level_photoionization_input(self):
        """Every stellar photoionization row of every level at every node
        (checked_level_photoionization), before any level loss is built."""
        if len(self.lev_pi) != self.nz:
            raise ValueError('one excited-level photoionization mapping for'
                             ' each layer')
        for d in self.lev_pi:
            for lev, rows in d.items():
                if lev not in E_LEVEL:
                    raise ValueError('unknown He level %r' % lev)
                self.checked_level_photoionization(lev, rows)

    def checked_level_photoionization(self, lev, rows):
        """The stellar photoionization rows [(E_photon eV, nu s^-1)] of
        He(lev), checked: E finite and positive, nu finite and
        nonnegative, and a positive nu only at E at or above the level
        threshold (else refused: such photons cannot ionize the level, and
        counting them would make stellar ionizations that do not exist and
        deplete the level).  Rows with nu = 0 contribute nothing."""
        out = []
        for Eph, f in rows:
            what = 'stellar photoionization of He(%s)' % lev
            nonnegative_real(f, what + ' (frequency)')
            if nonnegative_real(Eph, what + ' (photon energy)') <= 0.0:
                raise ValueError(what + ' at zero photon energy')
            if f > 0.0 and Eph + E_LEVEL[lev] - self.I_He < -1e-9:
                raise ValueError('stellar photoionization of He(%s) at %.6f'
                                 ' eV below its threshold %.6f eV with'
                                 ' frequency %.3e s^-1'
                                 % (lev, Eph, self.level_threshold(lev), f))
            out.append((float(Eph), float(f)))
        return out

    def _sf(self, j):
        return self.sf[j]

    def stellar_event(self, j, absorber, E):
        """photoionization_event of one stellar photon, held with the
        absorption outcomes (it depends on the Spencer-Fano solution and T
        of the layer only)."""
        key = (j, absorber, E, 'stellar')
        o = self._z_cache.get(key)
        if o is None:
            o = self.photoionization_event(j, absorber, E)
            self._z_cache[key] = o
        return o

    def photoionization_event(self, j, absorber, E, ion=None, fragments=(),
                              extra_neutrals=(), energy_in=None,
                              absorbed=None):
        """Outcome of one photoionization-type event at node j: a photon
        E absorbed by `absorber` (or a level, or a Penning de-excitation
        with energy_in), primary ion + fragments, Spencer-Fano yields."""
        o = Outcome()
        Ein = E if energy_in is None else energy_in
        o.absorbed = E if absorbed is None else absorbed
        if ion is None:
            if absorber not in self.primary:
                raise ValueError('no primary photoionisation channel of %s'
                                 % absorber)
            if self.primary[absorber] is None:
                # no cation of the species table: the ionization is
                # dropped, its photon counted and its energy named
                o.inc(o.named, 'dropped_ionization', Ein)
                o.inc(o.ionizing, absorber, 1.0)
                return o
            ion, fragments = self.primary[absorber]
        h = self.h0
        W = self.h(ion) + sum(self.h(f) for f in fragments) - self.h(absorber)
        if Ein - W < -1e-9:
            # the F3 table assigns photoionisation below the 0 K threshold
            # (a bin of the table): no ion, named unassigned absorption
            o.inc(o.named, 'unassigned_absorption', Ein)
            self.diag['below_threshold_absorption'].add(
                (absorber, round(Ein, 6)))
            self._layer_diag.setdefault(j, [set(), np.inf])[0].add(
                (absorber, round(Ein, 6)))
            return o
        if o.absorbed > 0.0:
            o.inc(o.ionizing, absorber, 1.0)
        y = b1.yields_per_photon(self._sf(j), Ein, absorber, ion, fragments,
                                 h)
        for k, v in y['cations'].items():
            o.inc(o.seeds, k, v)
        for k, v in y['anions'].items():
            o.inc(o.seeds, k, v)
        o.inc(o.seeds, 'e-', sum(y['cations'].values())
              - sum(y['anions'].values()))
        for k, v in y['neutrals'].items():
            o.inc(o.neutrals, k, v)
        for k in extra_neutrals:
            o.inc(o.neutrals, k, -1.0)
        o.heat = y['direct_heat']
        exc = y['excitation_energy']
        # H excited by the photoelectron: every excitation reaches n = 2;
        # 2p leaves as one Ly-alpha photon, 2s is an H(2s) seed (mixing to
        # 2p or two-photon decay, h2s_outcome); the rest of the energy
        # leaves as H cascade photons; all transferred
        hlv = y['h_levels']
        nH = sum(hlv.values())
        if nH > 0.0:
            # n = 2 arrivals: the direct 2s and 2p excitations as they are,
            # those of n >= 3 split by the case-B 2s share (stated)
            f2s = hn2.case_b_2s_share(float(self.T[j]))
            n3 = hlv['N_H_n3'] + hlv['N_H_n4'] + hlv['N_H_n5plus']
            n2s = hlv['N_H_2s'] + f2s*n3
            n2p = hlv['N_H_2p'] + (1.0 - f2s)*n3
            if n2p > 0.0:
                o.photon(('line', 'HLya'), n2p, n2p*E_H2P)
            if n2s > 0.0:
                o.inc(o.seeds, 'H(2s)', n2s)
            casc_H = exc['E_exc_H'] - n2p*E_H2P - n2s*hn2.E_H2S
            if casc_H < -1e-5*nH:
                raise ValueError('H excitation energy below the n = 2 energy')
            if casc_H > 0.0:
                self._cascade(o, casc_H, 'H')
            elif casc_H < 0.0:
                # the record's n = 2 energy (10.1988255 eV) against the
                # NIST 2s and 2p energies used here: a reference difference
                o.inc(o.named, 'sf_record_vs_atct', casc_H)
        o.inc(o.recorded, 'H2_electronic_excitation',
              exc['E_exc_H2_singlet'] + exc['E_exc_H2_triplet_bound']
              + exc['E_exc_H_from_H2'])
        lev = y['he_levels']
        trip = lev['N_He_2_3S'] + lev['N_He_2_3P'] + lev['N_He_triplet_n3plus']
        s1 = lev['N_He_2_1S']
        s1p = lev['N_He_2_1P']
        sn3 = lev['N_He_singlet_n3plus']
        prod = {'2^3S': trip, '2^1S': s1, '2^1P': s1p}
        for l, f in self.singlet_split(float(self.T[j])).items():
            prod[l] += f*sn3
        stock = o.seeds.get('H(2s)', 0.0)*hn2.E_H2S
        for l, c in prod.items():
            if c != 0.0:
                o.inc(o.seeds, l, c)
                stock += c*E_LEVEL[l]
        he_exc = exc['E_exc_He_singlet'] + exc['E_exc_He_triplet'] + \
            exc['E_He23S_out']
        cascade = he_exc - (stock - o.seeds.get('H(2s)', 0.0)*hn2.E_H2S)
        if cascade < -1e-9*max(Ein, 1.0):
            raise ValueError('He excitation energy below the level energies')
        if cascade > 0.0:
            self._cascade(o, cascade)
        o.stock = stock
        o.inc(o.named, 'sf_closure', y['closure']*max(y['E_pe'], 0.0))
        dhn = sum(self.h(k)*v for k, v in o.neutrals.items())
        dhc = sum(self.h(k)*v for k, v in o.seeds.items()
                  if k not in SEED_LEVELS and k != 'e-')
        o.dh_charged = dhc
        recorded_parts = (y['direct_heat'] + he_exc + exc['E_exc_H']
                          + o.recorded['H2_electronic_excitation']
                          + y['closure']*max(y['E_pe'], 0.0))
        # the record's own ionization/chemical energies against the ATcT
        # enthalpy change of the counted products
        o.inc(o.named, 'sf_record_vs_atct',
              Ein - recorded_parts - dhn - dhc
              if y['E_pe'] > 0.0 else Ein - dhn - dhc)
        return o

    def _cont(self, o, E, count):
        """count continuum photons of energy E: transferred and absorbed
        at the bin energy round(E, photon_energy_digits); the difference
        count (E - bin energy) is the named term photon_energy_binning at
        the emitting node, so emission and absorption carry one energy."""
        Eb = round(E, self.digits)
        o.photon(('cont', Eb), count, count*Eb)
        if E != Eb:
            o.inc(o.named, 'photon_energy_binning', count*(E - Eb))

    def _cascade(self, o, energy, band='He'):
        """Cascade photons of He (to its metastable/resonance levels) or
        of H (to n = 2), transferred at the band's largest photon energy
        (photon number = energy / that energy; stated)."""
        if band == 'He':
            o.photon(('cascade', HE_CASCADE, self.cascade_energy),
                     energy/self.cascade_energy, energy)
        else:
            o.photon(('cascade', H_CASCADE, self.cascade_energy_H),
                     energy/self.cascade_energy_H, energy)

    def absorption_outcome(self, j, absorber, E, kind='cont'):
        """Z: outcome of one photon of energy E absorbed at node j by an
        absorber (ground-state species, a He level 'He(<level>)', or a
        resonance line of LINES, kind 'line')."""
        key = (j, absorber, E, kind)
        c = self._z_cache.get(key)
        if c is not None:
            return c
        if kind == 'line':
            up = LINES[absorber]['upper']
            o = Outcome()
            o.absorbed = E
            o.inc(o.seeds, up, 1.0)
            o.stock = STOCK_E[up]
            o.heat = E - STOCK_E[up]         # zero: the line energy
        elif absorber.startswith('He('):
            lev = absorber[3:-1]
            o = self.photoionization_event(j, 'He', E, ion='He+',
                                           energy_in=E + E_LEVEL[lev],
                                           absorbed=E)
            o.inc(o.named, 'level_energy_into_photoionization',
                  -E_LEVEL[lev])
        elif absorber in self.untracked_absorbers:
            # gate 2: opacity counted, products not followed; the absorbed
            # energy is a named term (checked against GATE_SHARE)
            o = Outcome()
            o.absorbed = E
            o.inc(o.named, 'excluded_absorber_absorption:' + absorber, E)
        else:
            cs = self._split(absorber, E)
            a = cs['absorption']
            o = Outcome()
            if a <= 0.0:
                raise ValueError('absorption by %s at %.4f eV with zero'
                                 ' cross section' % (absorber, E))
            fi = cs['ionisation']/a
            if fi > 0.0:
                o.add(self.photoionization_event(j, absorber, E), fi)
            for name, (prods, sig) in cs['branches'].items():
                fb = sig/a
                ob = Outcome()
                ob.absorbed = E
                ob.inc(ob.neutrals, absorber, -1.0)
                for p in prods:
                    ob.inc(ob.neutrals, p, 1.0)
                dH = pdb.branch_energy(absorber, prods, self.h0)
                ob.inc(ob.named, 'photodissociation_excess', E - dH)
                self.diag['photodissociation_min_excess_eV'] = min(
                    self.diag.get('photodissociation_min_excess_eV', np.inf),
                    E - dH)
                ld = self._layer_diag.setdefault(j, [set(), np.inf])
                ld[1] = min(ld[1], E - dH)
                o.add(ob, fb)
            fu = cs['unassigned']/a
            if fu > 0.0:
                ou = Outcome()
                ou.absorbed = E
                ou.inc(ou.named, 'unassigned_absorption', E)
                o.add(ou, fu)
        self._z_cache[key] = o
        return o

    # ------------------------------------------------------- transfer
    def response(self, j, key):
        """Absorption events [(i, absorber, E, kind, photons absorbed per
        photon emitted)] and boundary fractions for one photon type
        emitted at node j."""
        rk = (j, key)
        c = self._resp_cache.get(rk)
        if c is not None:
            return c
        if key[0] == 'line':
            c = self._line_response(j, key[1])
        else:
            if key[0] == 'cascade':
                E = key[2]
                parts = self.kappa_parts(E, with_levels=False)
            else:
                E = key[1]
                parts = self.kappa_parts(E)
            ktot = sum(parts.values()) if parts else np.zeros(self.nz)
            P, wind, space, bottom = kernel_column(ktot*self.dz, j,
                                                   self.wind_optical_depth(E))
            # the event weights P k / ktot dz_j / dz_i by array arithmetic
            # (the same operations in the same order as element by
            # element), the event list in layer-major, absorber-minor order
            names = list(parts)
            ev = []
            if names:
                K = np.array([parts[a] for a in names])
                with np.errstate(divide='ignore', invalid='ignore'):
                    W = ((P[None, :]*K)/ktot[None, :]*self.dz[j]
                         / self.dz[None, :]).tolist()
                pos = (K > 0.0).tolist()
                Pl = P.tolist()
                for i in range(self.nz):
                    if Pl[i] <= 0.0:
                        continue
                    for a, s in enumerate(names):
                        if pos[a][i]:
                            ev.append((i, s, E, 'cont', W[a][i]))
            c = dict(events=ev, to_wind=wind, to_space=space,
                     to_bottom=bottom, E=E)
        self._resp_cache[rk] = c
        return c

    def _line_setup(self):
        self.lines = {}
        for name, Ld in LINES.items():
            nu0 = C_CMS/Ld['lam']
            vD = np.sqrt(2.0*1.380649e-16*self.T/Ld['mass'])
            dnu = nu0*vD/C_CMS
            r = float(dnu.max())/dnu
            nA = np.array([d.get(Ld['absorber'], 0.0) for d in self.n])
            sig0 = PI_E2_MC*Ld['f']/(np.sqrt(np.pi)*dnu)
            tau0 = float(np.sum(nA*sig0*self.dz))
            xm = max(6.0/float(r.min()), float(np.sqrt(np.log(
                max(tau0, 1.0)/1e-8)))/float(r.min()))
            x = np.linspace(0.0, xm, self.nx)
            wq = np.full(self.nx, x[1] - x[0])
            wq[0] *= 0.5
            wq[-1] *= 0.5
            wq *= 2.0                              # +x and -x
            wq[0] *= 0.5                           # x = 0 counted once
            prof = np.exp(-(np.outer(r, x))**2)    # nz x nx
            emis = prof*r[:, None]/np.sqrt(np.pi)*wq[None, :]
            emis /= emis.sum(axis=1)[:, None]      # quadrature normalized
            self.lines[name] = dict(x=x, emis=emis,
                                    kline=(nA*sig0)[:, None]*prof,
                                    E=Ld['E'], tau0=tau0, xmax=xm,
                                    exclude=Ld['exclude'])
        self.line = self.lines['He584']

    def _line_response(self, j, name='He584'):
        L = self.lines[name]
        E = L['E']
        parts = {s: v for s, v in self.kappa_parts(E).items()
                 if s not in L['exclude']}
        kc = sum(parts.values()) if parts else np.zeros(self.nz)
        tw = self.wind_optical_depth(E)
        acc = {}
        wind = space = bottom = 0.0
        for k in range(self.nx):
            wgt = L['emis'][j, k]
            if wgt <= 0.0:
                continue
            kl = L['kline'][:, k]
            kt = kc + kl
            P, wi, sp, bo = kernel_column(kt*self.dz, j, tw)
            wind += wgt*wi
            space += wgt*sp
            bottom += wgt*bo
            for i in range(self.nz):
                if P[i] <= 0.0 or kt[i] <= 0.0:
                    continue
                f = wgt*P[i]*self.dz[j]/self.dz[i]/kt[i]
                if kl[i] > 0.0:
                    acc[(i, name, 'line')] = acc.get(
                        (i, name, 'line'), 0.0) + f*kl[i]
                for s, kk in parts.items():
                    if kk[i] > 0.0:
                        acc[(i, s, 'cont')] = acc.get((i, s, 'cont'), 0.0) \
                            + f*kk[i]
        ev = [(i, s, E, kind, v) for (i, s, kind), v in acc.items()]
        return dict(events=ev, to_wind=wind, to_space=space, to_bottom=bottom,
                    E=E)

    # ------------------------------------------------------- B2 -> Y, L
    def collider_densities(self, j):
        """Neutral densities B2 receives at node j: every neutral of the
        species table, zero where the column does not carry it, and the
        three-body collider M = the total neutral density of the column
        composition (present when a reaction has M)."""
        d = {s: self.n[j].get(s, 0.0) for s in self.neutral_species}
        if self.has_collider:
            d['M'] = sum(v for k, v in self.n[j].items() if k != 'M')
        return d

    def _densities(self, j, res):
        d = self.collider_densities(j)
        for s in self.charged:
            d[s] = 0.0
        d.update(res.cation_densities)
        d.update(res.anion_densities)
        d['e-'] = res.electron_density
        return d

    def charged_outcomes(self, j, res):
        """Y and L of every charged seed type at node j (absorbing Markov
        chain of the destruction fractions at the B2 state), the reaction
        event rates per seed, and the species without any loss."""
        T = float(self.T[j])
        dens = self._densities(j, res)
        C = self.charged
        ci = {s: k for k, s in enumerate(C)}
        nu = {s: [] for s in C}          # (reaction, frequency, attributed)
        rows = []
        invalid = {}
        for rx in self.reactions:
            re_ = _side(rx, 'reactants')
            pr_ = _side(rx, 'products')
            chg = [s for s in re_ if s in ci]
            if not chg:
                continue
            if any(dens.get(s, 0.0) <= 0.0 for s in re_ if s not in ci):
                continue
            cats = [s for s in chg if self.species[s].charge > 0]
            att = cats[0] if cats else chg[0]
            k = None
            bad = None
            for s in chg:
                v = 1.0
                for x, m in re_.items():
                    if x == s:
                        v *= m*dens.get(x, 0.0)**(m - 1)
                    else:
                        v *= dens.get(x, 0.0)**m
                if v <= 0.0:
                    continue
                if k is None and bad is None:
                    try:
                        k = self.coefficient(rx, T, j)
                    except RateValueRefusal:
                        raise
                    except ValueError as err:
                        bad = str(err)
                if bad is not None:
                    # a loss channel without a valid rate here: the species
                    # may not be reached (checked in post)
                    invalid.setdefault(s, []).append(bad)
                    continue
                if k*v > 0.0:          # a zero coefficient makes no event
                    nu[s].append((rx, k*v, s == att))
            rows.append((rx, re_, pr_, att))
        nC = len(C)
        M = np.zeros((nC, nC))
        frac = {}
        noloss = []
        for s in C:
            tot = sum(v for _, v, _ in nu[s])
            if tot <= 0.0:
                noloss.append(s)
                continue
            for rx, v, a in nu[s]:
                if not a:
                    continue
                f = v/tot
                frac[(s, rx.identifier)] = (rx, f)
                for p, m in _side(rx, 'products').items():
                    if p in ci:
                        M[ci[p], ci[s]] += f*m
        G = np.linalg.solve(np.eye(nC) - M, np.eye(nC))
        # events of each reaction per seed of each type
        ev_rx = {}
        for (s, rid), (rx, f) in frac.items():
            ev_rx.setdefault(rid, (rx, np.zeros(nC)))[1][:] += f*G[ci[s], :]
        outs = {s: Outcome() for s in C}
        for rid, (rx, per_seed) in ev_rx.items():
            o = self.reaction_event(j, rx)
            for s in C:
                if per_seed[ci[s]] != 0.0:
                    outs[s].add(o, per_seed[ci[s]])
        self._invalid[j] = invalid
        return outs, ev_rx, noloss, G, ci

    def scales_at(self, j):
        """{identifier: factor} of the sensitivity at node j."""
        if isinstance(self.rate_scales, list):
            return self.rate_scales[j]
        return self.rate_scales

    def coefficient(self, rx, T, j, scaled=True):
        """The rate coefficient of a record at node j: the callback's
        UNSCALED value, then the scale; both must be finite and
        nonnegative (else RateValueRefusal, never filtered as zero)."""
        # the provider's own refusal (e.g. a temperature outside the
        # published range) is an applicability ValueError: it propagates as
        # such, and charged_outcomes refuses only where the reaction's
        # charged reactant is reached; a returned value that is not a
        # finite nonnegative number is a RateValueRefusal everywhere
        k = self.rate_coefficient(rx, T, self.pr[j])
        try:
            k = nonnegative_real(k, '%s: rate coefficient at %g K'
                                 % (rx.identifier, T))
            if scaled:
                k = nonnegative_real(
                    k*self.scales_at(j).get(rx.identifier, 1.0),
                    '%s: scaled rate' % rx.identifier)
        except ValueError as err:
            raise RateValueRefusal(str(err))
        return k

    def captured_electron_energy(self, rx, T, j):
        """Mean kinetic energy [eV] of the captured electrons, Maxwellian:
        k_B T (3/2 + dln k/dln T); the Kooij form through the energy
        record of reaction_energy (from_reader_reaction), any other law by
        a centred logarithmic difference of its coefficient."""
        if rx.law == 'Kooij':
            return b3.captured_electron_energy_eV(
                b3.from_reader_reaction(rx), T)
        lo, hi = rx.Tmin_K, rx.Tmax_K
        T1, T2 = max(T*(1 - 1e-4), lo), min(T*(1 + 1e-4), hi)
        if not T2 > T1:
            raise ValueError('%s: no temperature interval for dln k/dln T'
                             ' at %g K' % (rx.identifier, T))
        # a constant rate scale cancels in the logarithmic derivative
        k1 = self.coefficient(rx, T1, j, scaled=False)
        k2 = self.coefficient(rx, T2, j, scaled=False)
        if not (k1 > 0.0 and k2 > 0.0):
            raise ValueError('%s: nonpositive coefficient in dln k/dln T'
                             % rx.identifier)
        return dt.K_B_EV*T*(1.5 + math.log(k2/k1)/math.log(T2/T1))

    def reaction_event(self, j, rx):
        """Outcome of one event of a B2 reaction at node j (Hess at 0 K;
        radiative branches with the level-resolved recombination)."""
        key = (j, rx.identifier)
        c = self._rx_cache.get(key)
        if c is not None:
            return c
        T = float(self.T[j])
        re_ = _side(rx, 'reactants')
        pr_ = _side(rx, 'products')
        o = Outcome()
        # 0 K reaction energy through the reader's record (Codex Reaction
        # -> energy record, KIDA names restored, multiplicities kept)
        rec = b3.from_reader_reaction(rx)
        dE = b3.reaction_energy_eV(rec['reactants'], rec['products'],
                                   self.h0)
        for s, m in re_.items():
            if getattr(self.species.get(s), 'charge', 0) == 0:
                o.inc(o.neutrals, s, -m)
            elif s != 'e-':
                o.dh_charged -= m*self.h(s)
        for s, m in pr_.items():
            if s == 'Photon':
                continue
            if getattr(self.species[s], 'charge', 0) == 0:
                o.inc(o.neutrals, s, m)
            elif s != 'e-':
                o.dh_charged += m*self.h(s)
        if 'Photon' not in pr_:
            o.heat = dE
        else:
            Ek = self.captured_electron_energy(rx, T, j) \
                if 'e-' in re_ else 0.0
            o.heat = -Ek
            Eph = dE + Ek
            ion = None
            if re_ == {'He+': 1, 'e-': 1} and pr_.get('He') == 1:
                ion = 'He'
            elif re_ == {'H+': 1, 'e-': 1} and pr_.get('H') == 1:
                ion = 'H'
            if ion is None or self.rec_mode == 'ground_only':
                self._cont(o, Eph, 1.0)
            else:
                fr = self.recombination_partition(rx, T, ion)
                self._cont(o, Eph, fr['ground'])
                if ion == 'H':
                    # captures into n >= 2: the case-B share reaching 2s is
                    # an H(2s) seed, the rest reaches 2p (one Ly-alpha
                    # photon each); the H cascade photons above n = 2
                    f = fr['excited']
                    f2s = f*hn2.case_b_2s_share(T)
                    f2p = f - f2s
                    o.photon(('line', 'HLya'), f2p, f2p*E_H2P)
                    o.inc(o.seeds, 'H(2s)', f2s)
                    o.stock += f2s*hn2.E_H2S
                    self._cascade(o, f2p*(Eph - E_H2P)
                                  + f2s*(Eph - hn2.E_H2S), 'H')
                else:
                    for lev in ('2^3S', '2^1S', '2^1P'):
                        f = fr.get(lev, 0.0)
                        if f == 0.0:
                            continue
                        o.inc(o.seeds, lev, f)
                        o.stock += f*E_LEVEL[lev]
                        self._cascade(o, f*(Eph - E_LEVEL[lev]))
        self._rx_cache[key] = o
        return o

    @staticmethod
    def recombination_process(rx):
        """'RR', 'DR' or 'total' for a recombination record: the wind's
        rows name their term (rr_badnell / alpha_rr: radiative;
        dr_HeII_badnell / alpha_dr: dielectronic); a KIDA row is the total
        coefficient."""
        rid = rx.identifier
        if 'dr_' in rid.split(':')[-1] or 'alpha_dr' in rid:
            return 'DR'
        if 'rr_badnell' in rid or 'alpha_rr' in rid:
            return 'RR'
        return 'total'

    def recombination_partition(self, rx, T, ion):
        """Level fractions of the events of one recombination row: RR
        and DR rows by their process; a total row split into RR and DR by
        the wind's Badnell terms (dielectronic_share)."""
        proc = self.recombination_process(rx)
        if proc in ('RR', 'DR'):
            return rl.level_fractions(T, ion, self.singlet_split(T), proc)
        fR = rl.level_fractions(T, ion, self.singlet_split(T), 'RR')
        d = rl.dielectronic_share(T, ion)
        if d == 0.0:
            return fR
        fD = rl.level_fractions(T, ion, self.singlet_split(T), 'DR')
        return {k: (1.0 - d)*fR.get(k, 0.0) + d*fD.get(k, 0.0)
                for k in set(fR) | set(fD)}

    def h2s_branching(self, j, res=None, **case):
        res = self.ion[j] if res is None else res
        kw = dict(mixing=self.h2s_mixing, n_H2=self.n[j].get('H2', 0.0))
        kw.update(case)
        return hn2.two_s_branching(float(self.T[j]),
                                   res.cation_densities.get('H+', 0.0),
                                   res.electron_density,
                                   self.n[j].get('He', 0.0), **kw)

    def h2s_outcome(self, j):
        """One H(2s) at node j: 2s -> 2p (protons, electrons, He, the
        radiative part of H2 quenching) and Ly-alpha (the collision supplies
        E(2p) - E(2s), 1.5e-5 eV, from the gas: heat); H(2s) + H2 -> H3+ +
        e- (the non-radiative part; its exothermicity is heat, the H3+ a
        cation seed); or the two-photon decay (Nussbaumer & Schmutz 1984
        spectrum)."""
        b = self.h2s_branching(j)
        o = Outcome()
        o.stock = -hn2.E_H2S
        fL = b['lyman_alpha']
        if fL > 0.0:
            o.photon(('line', 'HLya'), fL, fL*E_H2P)
            o.heat = -fL*(E_H2P - hn2.E_H2S)
        f3 = b['h3plus']
        if f3 > 0.0:
            if 'H3+' not in self.ti:
                raise ValueError('H(2s) + H2 -> H3+ + e-: H3+ is not a'
                                 ' species of the B2 set')
            o.inc(o.seeds, 'H3+', f3)
            o.inc(o.seeds, 'e-', f3)
            o.inc(o.neutrals, 'H', -f3)
            o.inc(o.neutrals, 'H2', -f3)
            o.dh_charged += f3*self.h('H3+')
            o.heat += f3*(hn2.E_H2S + self.h('H') + self.h('H2')
                          - self.h('H3+'))
        f2 = b['two_photon']
        for y, c in zip(self.h_two_y, self.h_two_n):
            self._cont(o, y*hn2.E_H2S, f2*c)
        return o

    def level_outcomes(self, j, ne):
        """Y and L of the He levels at node j: {level: Outcome per seed},
        the total loss frequency of each level and its channel table."""
        T = float(self.T[j])
        n = self.n[j]
        outs = {}
        nu_tot = {}
        table = {}
        E1S, E1P, E3 = E_LEVEL['2^1S'], E_LEVEL['2^1P'], E_LEVEL['2^3S']
        for lev in LEVELS:
            ch = []
            for name, f, oc in hl.radiative_channels(lev):
                ch.append((name, f, oc))
            # a partner without an adopted rate is checked where the level
            # is populated (post, gate 1: bound share below GATE_SHARE)
            hv, edge = hl.heavy_channels(lev, n, T, self.f_ion, self.ptable,
                                         self.edge_scale, strict=False)
            unrated = hl.unrated_partners(lev, n, self.ptable)
            self.diag['edge_rates_used'] |= edge
            ch.extend(hv)
            if lev == '2^3S':
                ec, edge = hl.electron_channels(T, ne, self.edge_scale)
                self.diag['edge_rates_used'] |= edge
                ch.extend(ec)
            stellar = self.lev_pi[j].get(lev)
            if stellar is None:
                stellar = 'missing'
            else:
                for Eph, f in self.checked_level_photoionization(lev,
                                                                  stellar):
                    if f > 0.0:
                        ch.append(('stellar_photoionization', f,
                                   dict(kind='stellar', E=Eph)))
            nd = self.nu_diff[j, LEVELS.index(lev)]
            if nd > 0.0:
                ch.append(('diffuse_photoionization', nd,
                           dict(kind='diffuse')))
            tot = sum(f for _, f, _ in ch)
            nu_tot[lev] = tot
            table[lev] = (ch, stellar, unrated)
            o = Outcome()
            o.stock = -E_LEVEL[lev]
            for name, f, oc in ch:
                if f <= 0.0:
                    continue
                b = f/tot
                o.add(self._level_channel(j, lev, name, oc), b)
            outs[lev] = o
        return outs, nu_tot, table

    def _level_channel(self, j, lev, name, oc):
        o = Outcome()
        El = E_LEVEL[lev]
        E1S, E1P = E_LEVEL['2^1S'], E_LEVEL['2^1P']
        kind = oc.get('kind')
        if kind == 'M1':
            self._cont(o, El, 1.0)
        elif kind == 'two_photon':
            for y, c in zip(self.two_y, self.two_n):
                self._cont(o, y*E1S, c)
        elif kind == 'line584':
            o.photon(('line', 'He584'), 1.0, E1P)
        elif kind == 'branch206':
            self._cont(o, E1P - E1S, 1.0)
            o.inc(o.seeds, '2^1S', 1.0)
            o.stock = E1S
        elif kind == 'penning':
            o = self.photoionization_event(
                j, oc['partner'], 0.0, ion=oc['ion'],
                fragments=oc['fragments'],
                extra_neutrals=oc['extra_neutrals'], energy_in=El,
                absorbed=0.0)
        elif kind == 'nonionizing':
            o.inc(o.named, 'penning_nonionizing', El)
        elif kind == 'dropped_quench':
            # He(2^3S, 2^1S, 2^1P) + a partner whose parent cation is not
            # in the ion set (C2H2, and the trace partners O2, NO, N2O,
            # C2H6, C2H4, CH3OH, C3H6, C3H4, H2CO; products not carried;
            # data_tables.PRODUCTS_DROPPED_PAIRS).
            # Adopted assumption: Penning ionization (f_ion = 1), so the
            # level returns to GROUND He (singlet-to-triplet conversion is
            # an electron collision, a separate channel of the level
            # calculation), which the neutral He reservoir already holds
            # (an excited level counts as He): no neutral change; the
            # partner unchanged; the level's own excitation energy El is booked
            # once as the named term dropped_quench, with zero heat,
            # photon, charged or partner source.  Each loss event of the level
            # takes exactly one channel (branching f/tot of level_outcomes),
            # so for 2^1P the quench and the 58.4 nm resonance photon (or
            # the 2.06 um branch) never share an event: El is booked once,
            # either as this named term or as the emitted photon energy
            o.inc(o.named, 'dropped_quench', El)
            o.inc(o.quenched, (lev, oc['partner']), 1.0)
        elif kind == 'stellar':
            o = self.photoionization_event(j, 'He', oc['E'], ion='He+',
                                           energy_in=oc['E'] + El,
                                           absorbed=oc['E'])
        elif kind == 'diffuse':
            o.inc(o.named, 'level_energy_into_photoionization', El)
        else:
            # electron collisions of 2^3S
            o.heat = oc['heat']
            if 'level' in oc:
                o.inc(o.seeds, oc['level'], 1.0)
                o.stock = E_LEVEL[oc['level']]
            if 'cascade_from' in oc:
                for end, f in self.singlet_split(float(self.T[j])).items():
                    if f == 0.0:
                        continue
                    o.inc(o.seeds, end, f)
                    o.stock += f*E_LEVEL[end]
                    self._cascade(o, f*(oc['cascade_from'] - E_LEVEL[end]))
            if oc.get('ion') == 'He+':
                o.inc(o.seeds, 'He+', 1.0)
                o.inc(o.seeds, 'e-', 1.0)
                o.inc(o.neutrals, 'He', -1.0)
                o.dh_charged = self.h('He+')
                o.heat = -(self.h('He+') - self.h('He') - El)
        return o

    # ------------------------------------------------------- one pass
    MAX_GENERATIONS = 6

    def _seed_vector(self, j, key, depth=0):
        """Seeds (global vector) made by one photon of type `key` emitted
        at node j: the seeds of its absorption events plus, recursively,
        those of the photons the absorption events emit themselves (Ly-
        alpha and cascades of the photoelectron's H and He excitation)."""
        u = self._seed_cache.get((j, key))
        if u is not None:
            return u
        if depth > self.MAX_GENERATIONS:
            raise ValueError('photon generations beyond %d (%r)'
                             % (self.MAX_GENERATIONS, key))
        u = np.zeros(self.N)
        r = self.response(j, key)
        for (i, s, E, kind, f) in r['events']:
            z = self.absorption_outcome(i, s, E, kind)
            for t, c in z.seeds.items():
                u[i*self.nt + self.ti[t]] += f*c
            for k2, (c2, _) in z.photons.items():
                if c2 != 0.0:
                    u += f*c2*self._seed_vector(i, k2, depth + 1)
        self._seed_cache[(j, key)] = u
        return u

    def _emission_responses(self, j, o):
        """seeds (global vector) made by the photons of an outcome."""
        v = np.zeros(self.N)
        for key, (cnt, _) in o.photons.items():
            if cnt != 0.0:
                v += cnt*self._seed_vector(j, key)
        return v

    # ------------------------------------------- layer stages, processes
    def _map_layers(self, name, items):
        """[self.<name>(part) for the parts of items]: in this process
        (workers 1) or on forked processes (interleaved parts)."""
        items = list(items)
        nw = min(self.workers, len(items))
        if nw <= 1:
            return [getattr(self, name)(items)]
        parts = [items[k::nw] for k in range(nw)]
        global _FORKED_DRIVER
        if _FORKED_DRIVER is not None:
            raise RuntimeError('another driver runs layer stages on processes'
                               ' in this process: one at a time')
        _FORKED_DRIVER = self
        ctx = mp.get_context('fork')
        try:
            # the parent's objects are frozen out of the workers' collections
            # for the pool's lifetime, so that a collection in a worker does
            # not copy the inherited heap (parent_heap_frozen_for_fork); the
            # thaw comes after the pool's teardown
            with parent_heap_frozen_for_fork(ctx):
                with ctx.Pool(nw, initializer=_one_blas_thread) as pool:
                    return pool.map(_layer_task, [(name, p) for p in parts],
                                    chunksize=1)
        finally:
            _FORKED_DRIVER = None

    _CACHES = ('_z_cache', '_rx_cache', '_split_cache', '_resp_cache',
               '_seed_cache')

    def _cache_marks(self):
        return {c: len(getattr(self, c)) for c in self._CACHES}

    def _cache_entries(self, marks, keep=('_z_cache', '_rx_cache',
                                          '_split_cache', '_resp_cache')):
        """Entries made since marks (dicts keep insertion order) of the
        caches in keep, and the diagnostics; in the parent process itself
        (one process) nothing: the entries are already in its caches."""
        import itertools
        if _FORKED_DRIVER is not self:
            return {}
        out = {c: list(itertools.islice(getattr(self, c).items(), marks[c],
                                        None)) for c in keep}
        out['diag'] = (self.diag['edge_rates_used'],
                       set(self.diag['below_threshold_absorption']),
                       self.diag.get('photodissociation_min_excess_eV'),
                       {j_: (set(v[0]), v[1])
                        for j_, v in self._layer_diag.items()})
        return out

    def _merge_entries(self, ent):
        for c, items in ent.items():
            if c == 'diag':
                edge, below, mx, ld = items
                self.diag['edge_rates_used'] |= edge
                self.diag['below_threshold_absorption'] |= below
                for j_, (b_, m_) in ld.items():
                    cur = self._layer_diag.setdefault(j_, [set(), np.inf])
                    cur[0] |= b_
                    cur[1] = min(cur[1], m_)
                if mx is not None:
                    self.diag['photodissociation_min_excess_eV'] = min(
                        self.diag.get('photodissociation_min_excess_eV',
                                      np.inf), mx)
                continue
            d = getattr(self, c)
            for k, v in items:
                if k not in d:
                    d[k] = v

    def _local_outcome_task(self, js):
        """Stage 1: stellar outcome and local outcomes of layers js."""
        m = self._cache_marks()
        out = []
        for j in js:
            o0 = Outcome()
            for (s, E, rate) in self.stellar[j]:
                o0.add(self.stellar_event(j, s, E), rate)
            outs, ev_rx, noloss, G, ci = self.charged_outcomes(j, self.ion[j])
            louts, nu_tot, table = self.level_outcomes(j, self.ne_state[j])
            outs.update(louts)
            # H(2p) made by Ly-alpha absorption: re-emits Ly-alpha (A =
            # 6.26e8 s^-1; collisional quenching not treated: stated)
            oh = Outcome()
            oh.stock = -E_H2P
            oh.photon(('line', 'HLya'), 1.0, E_H2P)
            outs['H(2p)'] = oh
            outs['H(2s)'] = self.h2s_outcome(j)
            # reactions travel as identifiers (reattached in the parent)
            ev = {rid: per_seed for rid, (rx, per_seed) in ev_rx.items()}
            out.append((j, o0, dict(outs=outs, ev_rx=ev, noloss=noloss,
                                    G=G, ci=ci, nu_tot=nu_tot, table=table),
                        self._invalid.get(j, {})))
        return dict(local=out, entries=self._cache_entries(m))

    def _response_task(self, items):
        """Stage 2: photon responses of the (emitting layer, photon type)
        items, the absorption-outcome keys they reach that this process
        has not computed, and the (layer, photon type) emissions of the
        reached outcomes it has (secondary photons)."""
        m = self._cache_marks()
        missing, emits = set(), set()
        for j, key in items:
            r = self.response(j, key)
            for (i, s, E, kind, f) in r['events']:
                zk = (i, s, E, kind)
                z = self._z_cache.get(zk)
                if z is None:
                    missing.add(zk)
                else:
                    for k2, (c2, _) in z.photons.items():
                        if c2 != 0.0:
                            emits.add((i, k2))
        return dict(missing=missing, emits=emits,
                    entries=self._cache_entries(m, keep=('_resp_cache',)))

    def _absorption_outcome_task(self, keys):
        """Stage 3: absorption outcomes of the reached keys (layer,
        absorber, E, kind), and the (layer, photon type) emissions of
        those that emit photons.  A refusal of an outcome is a refusal of
        the solve (every key here is reached by a photon)."""
        m = self._cache_marks()
        emits = set()
        for key in keys:
            z = self.absorption_outcome(*key)
            for k2, (c2, _) in z.photons.items():
                if c2 != 0.0:
                    emits.add((key[0], k2))
        return dict(emits=emits, entries=self._cache_entries(m))

    def _reached_outcomes(self, emissions):
        """Responses of the emissions [(layer, photon type)] and of every
        secondary emission their absorption outcomes make, and the
        absorption outcomes of exactly the (layer, absorber, energy) the
        responses reach (option c of integration step 2c: no outcome for
        an opacity no photon reaches).  Returns the secondary emissions by
        discovery round."""
        rounds = []
        todo = sorted(set(emissions), key=repr)
        seen = set(todo)
        while todo:
            missing, emits = set(), set()
            for part in self._map_layers('_response_task', todo):
                self._merge_entries(part['entries'])
                missing |= part['missing']
                emits |= part['emits']
            # (layer, absorber, energy, kind): ordered without repr
            missing = sorted(k for k in missing if k not in self._z_cache)
            for part in self._map_layers('_absorption_outcome_task',
                                         missing):
                self._merge_entries(part['entries'])
                emits |= part['emits']
            new = sorted((e for e in emits if e not in seen), key=repr)
            seen.update(new)
            if new:
                rounds.append(new)
            todo = new
            if len(rounds) > self.MAX_GENERATIONS:
                raise ValueError('photon generations beyond %d'
                                 % self.MAX_GENERATIONS)
        return rounds

    def _seed_vector_task(self, items):
        """Stage 4: seed vectors of (layer, photon type) items."""
        out = [(it, self._seed_vector(*it)) for it in items]
        return dict(vectors=out)

    def _emission_column_task(self, js):
        """Stage 5: for layers js the seeds made by the photons of the
        stellar outcome and of every seed type's outcome (columns of A),
        returned sparse (indices, values)."""
        out = []
        for j in js:
            v0 = self._emission_responses(j, self.stellar_out[j])
            cols = []
            for t in self.types:
                v = self._emission_responses(j, self.local[j]['outs'][t])
                nzi = np.flatnonzero(v)
                cols.append((nzi, v[nzi]))
            out.append((j, v0, cols))
        return dict(columns=out)

    def assemble(self):
        """A, s0 and the local outcomes for the current outer state.
        Stages (each layer-parallel with workers > 1): 1 local outcomes,
        2-3 responses of the emitted photons and the absorption outcomes
        they reach (with the secondary photons, to closure), 4 seed
        vectors of the secondary photon types (last discovered first),
        5 emission columns; A and s0 are then added in the serial order."""
        nz, nt = self.nz, self.nt
        A = np.zeros((self.N, self.N))
        s0 = np.zeros(self.N)
        by_id = {rx.identifier: rx for rx in self.reactions}
        local = {}
        for part in self._map_layers('_local_outcome_task', range(nz)):
            self._merge_entries(part['entries'])
            for j, o0, loc, inv in part['local']:
                loc['ev_rx'] = {rid: (by_id[rid], v)
                                for rid, v in loc['ev_rx'].items()}
                local[j] = (o0, loc)
                self._invalid[j] = inv
        self.stellar_out = [local[j][0] for j in range(nz)]
        self.local = [local[j][1] for j in range(nz)]
        top = set()
        for j in range(nz):
            top.update((j, k) for k, (c, _) in
                       self.stellar_out[j].photons.items() if c != 0.0)
            for o in self.local[j]['outs'].values():
                top.update((j, k) for k, (c, _) in o.photons.items()
                           if c != 0.0)
        rounds = self._reached_outcomes(top)
        for items in reversed(rounds):
            items = [it for it in items if it not in self._seed_cache]
            for part in self._map_layers('_seed_vector_task', items):
                for it, u in part['vectors']:
                    self._seed_cache.setdefault(it, u)
        cols = {}
        for part in self._map_layers('_emission_column_task', range(nz)):
            for j, v0, cj in part['columns']:
                cols[j] = (v0, cj)
        for j in range(nz):
            o0 = self.stellar_out[j]
            for t, c in o0.seeds.items():
                s0[j*nt + self.ti[t]] += c
            # photons of the stellar events (Ly-alpha, cascades)
            s0 += cols[j][0]
            outs = self.local[j]['outs']
            for k, t in enumerate(self.types):
                col = j*nt + self.ti[t]
                o = outs[t]
                for tt, c in o.seeds.items():
                    if tt not in self.ti:
                        raise ValueError('%s (made by %s at node %d) is not a'
                                         ' species of the B2 set' % (tt, t, j))
                    A[j*nt + self.ti[tt], col] += c
                nzi, vals = cols[j][1][k]
                v = np.zeros(self.N)
                v[nzi] = vals
                A[:, col] += v
        return A, s0

    def _ion_vector(self, res_list):
        fam = {}
        for s in self.charged:
            fam['ion:' + s] = np.array([
                (r.cation_densities.get(s, 0.0) + r.anion_densities.get(s, 0.0))
                if s != 'e-' else r.electron_density for r in res_list])
        return fam

    def _ion_solve_task(self, items):
        """B2 at the layers of items [(j, cation sources, anion
        sources)]."""
        return [(j, self.solve(cation_sources=cat, anion_sources=an,
                               neutral_densities=self.collider_densities(j),
                               temperature_K=float(self.T[j]),
                               species=self.species, reactions=self.reactions,
                               photochemical_rates=self.pr[j],
                               rate_scales=self.scales_at(j),
                               rate_coefficient=self.rate_coefficient))
                for j, cat, an in items]

    def _b2(self, q):
        items = []
        for j in range(self.nz):
            qj = q[j*self.nt:(j + 1)*self.nt]
            cat = {t: float(qj[self.ti[t]]) for t in self.charged
                   if t != 'e-' and self.species[t].charge > 0
                   and qj[self.ti[t]] != 0.0}
            an = {t: float(qj[self.ti[t]]) for t in self.charged
                  if t != 'e-' and self.species[t].charge < 0
                  and qj[self.ti[t]] != 0.0}
            if any(v < 0.0 for d in (cat, an) for v in d.values()):
                raise ValueError('negative seed at node %d reached B2'
                                 ' (checked_solution must run first)' % j)
            items.append((j, cat, an))
        solved = {}
        for part in self._map_layers('_ion_solve_task', items):
            solved.update(dict(part))
        out = []
        for j in range(self.nz):
            res = solved[j]
            if res.converged is not True:
                raise RuntimeError('B2 refused at node %d: %s'
                                   % (j, res.refusal_reason))
            # the solver's returned values, checked before any use
            what = 'B2 at node %d: ' % j
            nonnegative_real(res.electron_density, what + 'n_e')
            for name, d in (('cation', res.cation_densities),
                            ('anion', res.anion_densities),
                            ('reaction rate', res.reaction_rates)):
                for k, v in d.items():
                    nonnegative_real(v, what + '%s %s' % (name, k))
            ev = np.asarray(res.neutral_manifold_eigenvalues, dtype=complex)
            if not np.all(np.isfinite(ev)):
                raise ValueError(what + 'eigenvalues not finite')
            out.append(res)
        return out

    def _set_sf(self, ne):
        # the absorption outcomes depend on the Spencer-Fano solutions
        self._z_cache = {}
        self._layer_diag = {}
        if self.electron_state == 'fixed':
            self.sf = list(self.fixed_sf)
            self.sf_ne = np.array([getattr(s, 'n_e_used', np.nan)
                                   for s in self.sf])
        else:
            self.sf = [self.degradation(j, float(ne[j]))
                       for j in range(self.nz)]
            self.sf_ne = np.array(ne, dtype=float)

    # ------------------------------------------------------- run
    def layout_digest(self):
        """sha256 of what an ion state and level populations refer to:
        the layer count, the seed types (charged species and levels) and
        the executed reaction identifiers.  A restart state is accepted
        only for an equal layout."""
        import hashlib
        h = hashlib.sha256()
        h.update(repr((self.nz, list(self.types),
                       [rx.identifier for rx in self.reactions])).encode())
        return h.hexdigest()

    def run(self, stellar_photons, initial_state=None):
        """The solve (see _solve) with one BLAS thread in this process
        and in every layer process: LAPACK results then do not depend on
        the thread count, and the layer processes give the serial result to
        the last bit (measured: with a multithreaded BLAS in the parent the
        3-layer closed-v2 matrix A differed in elements of order 1e-76)."""
        import threadpoolctl
        with threadpoolctl.threadpool_limits(1):
            return self._solve(stellar_photons, initial_state)

    def _solve(self, stellar_photons, initial_state=None):
        """stellar_photons[j]: [(absorber, E [eV], rate [cm^-3 s^-1])]
        absorbed at node j in the photoionisation channel: exactly one row
        (possibly empty) for each layer.

        initial_state: the result['restart_state'] of an earlier accepted
        solve with the same layout (layout_digest: layers, seed types,
        reactions; refused otherwise).  It replaces only the starting
        iterate (ion state, level populations, diffuse level absorption);
        every input of this solve is the current one and the acceptance is
        unchanged (two successive outer iterations within tol, the B2 and
        Markov events equal, the full ledger and B4 checks), so the result
        does not depend on the starting iterate beyond the tolerance."""
        if len(stellar_photons) != self.nz:
            raise ValueError('%d stellar photon rows for %d layers'
                             % (len(stellar_photons), self.nz))
        for row in stellar_photons:
            for (s, E, r) in row:
                if not isinstance(s, str):
                    raise ValueError('stellar absorber %r is not a name' % s)
                nonnegative_real(r, 'stellar photon rate of %s' % s)
                if nonnegative_real(E, 'stellar photon energy of %s'
                                    % s) <= 0.0:
                    raise ValueError('stellar photon energy of %s is 0' % s)
                if s not in self.primary:
                    raise ValueError('no primary channel of %s' % s)
        self.stellar = stellar_photons
        self.check_level_photoionization_input()
        if initial_state is not None:
            if initial_state.get('layout') != self.layout_digest():
                raise ValueError('restart state of another layout (layers,'
                                 ' seed types or reactions differ)')
            if len(initial_state['ion']) != self.nz:
                raise ValueError('restart state with %d layers for %d'
                                 % (len(initial_state['ion']), self.nz))
            self.prepare_transfer(level_populations=np.asarray(
                initial_state['n_level'], dtype=float))
            with np.errstate(divide='ignore', invalid='ignore'):
                self.nu_diff = np.where(
                    self.n_level > 0.0, np.asarray(
                        initial_state['level_abs'], dtype=float)
                    / self.n_level, 0.0)
            self.ion = list(initial_state['ion'])
            # the electron state of the starting iterate (updated: the
            # Spencer-Fano solutions at its n_e; fixed: the given ones)
            self._set_sf(np.array([r.electron_density for r in self.ion]))
            held = initial_state.get('held_outcomes')
            if held is not None and held.get('global_') == \
                    self.held_outcomes_global_digest():
                # the common inputs are identical: the channel splits are
                # reused, and the outcomes of every layer whose own
                # inputs are identical (T, Spencer-Fano solution, rate
                # scales); the other layers' outcomes are rebuilt
                self._split_cache = dict(held['split'])
                same = {j for j, (a, b) in enumerate(zip(
                    held['layers'], self.held_outcomes_layer_digests()))
                    if a == b}
                self._z_cache = {k: v for k, v in held['absorption'].items()
                                 if k[0] in same}
                self._rx_cache = {k: v for k, v in held['reaction'].items()
                                  if k[0] in same}
                # the diagnostics of the reused layers only
                for j_ in same:
                    below, mx = held['layer_diag'].get(j_, (set(), np.inf))
                    self._layer_diag[j_] = [set(below), mx]
                    self.diag['below_threshold_absorption'] |= set(below)
                    if np.isfinite(mx):
                        self.diag['photodissociation_min_excess_eV'] = min(
                            self.diag.get('photodissociation_min_excess_eV',
                                          np.inf), mx)
                self.held_outcomes_reused = len(same)
        else:
            self.prepare_transfer()
            self._set_sf(self.ne0)
            # initial ion state: B2 at the stellar seeds alone
            q = np.zeros(self.N)
            for j in range(self.nz):
                o0 = Outcome()
                for (s, E, rate) in self.stellar[j]:
                    o0.add(self.stellar_event(j, s, E), rate)
                for t, c in o0.seeds.items():
                    q[j*self.nt + self.ti[t]] += c
            self.ion = self._b2(q)
        self.ne_state = np.array([r.electron_density for r in self.ion])
        prev = None
        history = []
        for it in range(1, self.max_outer + 1):
            self._reset_caches()
            A, s0 = self.assemble()
            Mfull = np.eye(self.N) - A
            lu = scipy.linalg.lu_factor(Mfull)
            q = scipy.linalg.lu_solve(lu, s0)
            q, solve_check = self.checked_solution(Mfull, s0, q)
            # 1-norm condition number estimated from the same LU
            # factorization (LAPACK gecon), no inverse formed
            cond = condition_number_1(Mfull, lu)
            # level populations and the diffuse absorption by the levels
            post = self.post(q)
            new_ion = self._b2(q)
            fam = {}
            for t in self.types:
                fam['q:' + t] = q[self.ti[t]::self.nt].copy()
            fam.update(self._ion_vector(self.ion))
            for k, lev in enumerate(LEVELS):
                fam['n_level:' + lev] = post['n_level'][:, k].copy()
                fam['level_absorption:' + lev] = post['level_abs'][:, k].copy()
            # Markov event rates against the B2 rates of the same sources
            mk = np.zeros(0)
            b2 = np.zeros(0)
            for j in range(self.nz):
                rr = new_ion[j].reaction_rates
                for rid, rate in post['events'][j].items():
                    mk = np.append(mk, rate)
                    b2 = np.append(b2, rr.get(rid, 0.0))
                for rid, rate in rr.items():
                    if rid not in post['events'][j]:
                        mk = np.append(mk, 0.0)
                        b2 = np.append(b2, rate)
            event_mismatch = float(np.max(np.abs(mk - b2))/max(
                np.max(np.abs(b2)), 1e-300)) if b2.size else 0.0
            ne_new = np.array([r.electron_density for r in new_ion])
            sf_mismatch = 0.0
            if self.electron_state == 'updated':
                sf_mismatch = float(np.max(np.abs(self.sf_ne - ne_new))
                                    / max(np.max(np.abs(ne_new)), 1e-300))
            fam_ion_new = self._ion_vector(new_ion)
            ion_change = outer_residual(self._ion_vector(self.ion),
                                        fam_ion_new)
            resid = outer_residual(prev, fam)
            history.append(dict(iteration=it, residual=resid,
                                solve_check=solve_check,
                                ion_change=ion_change['max'],
                                event_mismatch=event_mismatch,
                                sf_mismatch=sf_mismatch, condition_1=cond))
            done = (prev is not None and resid['max'] <= self.tol
                    and ion_change['max'] <= self.tol
                    and event_mismatch <= self.tol
                    and sf_mismatch <= self.tol)
            if done:
                if post['noloss_flow']:
                    s, j = post['noloss_flow'][0]
                    raise ValueError('%s produced at node %d without any'
                                     ' loss channel' % (s, j))
                return self.finish(q, A, s0, post, new_ion, history, cond)
            prev = fam
            self.ion = new_ion
            self.ne_state = ne_new
            self.n_level = post['n_level']
            with np.errstate(divide='ignore', invalid='ignore'):
                self.nu_diff = np.where(self.n_level > 0.0,
                                        post['level_abs']/self.n_level, 0.0)
            if self.electron_state == 'updated':
                self._set_sf(ne_new)
        raise RuntimeError('outer iteration did not converge in %d'
                           ' iterations (numerical coupling refusal); last'
                           ' %r; species reached without a loss channel in'
                           ' the last iterate %r'
                           % (self.max_outer, history[-1],
                              post['noloss_flow']))

    def prepare_transfer(self, level_populations=None):
        """Transfer state before any ion state: level populations (zero,
        or given [nz x 3]), the 58.4 nm frequency grid, empty caches."""
        self.cascade_energy = self.I_He - E_LEVEL['2^3S'] + \
            10.0*dt.K_B_EV*float(self.T.max())
        self.cascade_energy_H = self.h('H+') - self.h('H') - E_H2P + \
            10.0*dt.K_B_EV*float(self.T.max())
        self.n_level = np.zeros((self.nz, 3)) if level_populations is None \
            else np.asarray(level_populations, dtype=float)
        self.nu_diff = np.zeros((self.nz, 3))
        self._reset_caches()
        self._reset_held_outcomes()
        self._line_setup()

    def line_fates(self, j, name='He584'):
        """Fates of one line photon (LINES: 'He584', 'HLya') emitted at
        node j: dict(line [absorbed by the line at each node], continuum
        {absorber: [absorbed at each node]}, to_wind, to_space,
        to_bottom)."""
        r = self._line_response(j, name)
        line = np.zeros(self.nz)
        cont = {}
        for (i, s, E, kind, f) in r['events']:
            if kind == 'line':
                line[i] += f*self.dz[i]/self.dz[j]
            else:
                cont.setdefault(s, np.zeros(self.nz))[i] += \
                    f*self.dz[i]/self.dz[j]
        return dict(line=line, continuum=cont, to_wind=r['to_wind'],
                    to_space=r['to_space'], to_bottom=r['to_bottom'])

    def checked_solution(self, Mfull, s0, q, repair=1e-12, tol=1e-10):
        """Admissibility of the linear solution before any consumer.
        s0 and q must be finite; the source equation (I - A) q = s0 must
        hold to tol of its scale; q must be nonnegative.  A negative
        component no larger than `repair` times the largest component of
        q is roundoff of an exact zero (every column of A and s0 is
        nonnegative, so the exact solution of a convergent system is
        nonnegative): it is set to zero in q itself, the one vector both
        B2 and the transfer use, and the source equation is checked again
        with the repaired q.  Any larger negative component refuses.
        The electron seeds must equal cation minus anion seeds at every
        node.  Returns (q, dict of the checks)."""
        if not (np.all(np.isfinite(s0)) and np.all(s0 >= 0.0)):
            raise ValueError('stellar seeds not finite and nonnegative')
        A = np.eye(self.N) - Mfull
        if np.any(A < -1e-300):
            raise ValueError('negative entry in the transfer matrix')
        if not np.all(np.isfinite(q)):
            raise ValueError('linear solution not finite')
        qmax = float(np.max(np.abs(q))) if q.size else 0.0
        neg = q < 0.0
        worst = float(-q[neg].min()) if np.any(neg) else 0.0
        if worst > repair*max(qmax, 1e-300):
            raise ValueError('linear solution has a negative component'
                             ' %.3e (largest %.3e)' % (-worst, qmax))
        q = np.where(neg, 0.0, q)
        scale = float(np.max(np.abs(s0)) + np.max(np.abs(A).sum(axis=1))
                      * max(float(np.max(np.abs(q))), 1e-300)) \
            if q.size else 1.0
        res = float(np.max(np.abs(Mfull @ q - s0)))/max(scale, 1e-300)
        if not res <= tol:
            raise ValueError('source equation residual %.3e above %.1e'
                             % (res, tol))
        ce = 0.0
        for j in range(self.nz):
            qj = q[j*self.nt:(j + 1)*self.nt]
            cat = sum(qj[self.ti[t]] for t in self.charged if t != 'e-'
                      and self.species[t].charge > 0)
            an = sum(qj[self.ti[t]] for t in self.charged if t != 'e-'
                     and self.species[t].charge < 0)
            sc = max(cat, 1e-300)
            ce = max(ce, abs(qj[self.ti['e-']] - (cat - an))/sc)
        if not ce <= 1e-9:
            raise ValueError('electron seeds differ from cation minus anion'
                             ' seeds by %.3e' % ce)
        return q, dict(residual=res, repaired=int(np.sum(neg)),
                       largest_repaired=worst, electron_consistency=ce)

    def _reset_caches(self):
        """Caches that depend on the ion state or the level populations
        (rebuilt at every outer iteration): photon responses (opacity of
        the levels), seed vectors, invalid-rate records.  The outcomes
        that do not depend on them are held (_reset_held_outcomes)."""
        self._invalid = {}
        self._resp_cache = {}
        self._seed_cache = {}

    def _reset_held_outcomes(self):
        """Outcomes independent of the ion state: absorption outcomes
        (Spencer-Fano yields of each absorbed photon: depend on the
        Spencer-Fano solution and T of the layer), reaction-event outcomes
        and channel splits (T, tables, reaction data).  Reset when the
        Spencer-Fano solutions change (_set_sf) and at prepare_transfer."""
        self._z_cache = {}
        self._rx_cache = {}
        self._split_cache = {}
        # diagnostics of the held absorption outcomes, by layer
        self._layer_diag = {}

    def held_outcomes_global_digest(self):
        """sha256 of every input of the held outcomes common to all layers
        (integration step 2d, R1 of Codex's review of step 2c), each by its
        complete content:
          absorber tables (every array: wavelength grids, absorption,
            ionisation and dissociation cross sections, the photo-
            dissociation branches with their products and quantum-yield
            grids and values), the absorbers whose products are not
            followed (gate 2);
          primary photoionisation channels (ion, fragments);
          0 K enthalpies (the full table: reaction energies, thresholds,
            branch energies);
          reaction records (reactants, products, law, parameters,
            temperature limits) and the rate-coefficient evaluator;
          the species table (charges);
          settings: recombination levels, singlet routing, photon energy
            digits, H(2s) mixing, the cascade energies (they contain the
            column's largest T);
          the code that computes the outcomes: this module, the Spencer-
            Fano yields and solver, the reaction energy, recombination,
            hydrogen n = 2, Garcia Munoz network, photodissociation and
            data-table modules (source bytes);
          the pinned data files (bytes digests: ATcT, NIST He I, Penning,
            NORAD, Garcia Munoz network, Cool_coeff).
        The channel splits depend only on these."""
        import hashlib
        h = hashlib.sha256()
        feed_digest(h, self.absorbers)
        feed_digest(h, self.untracked_absorbers)
        feed_digest(h, self.primary)
        feed_digest(h, self.h0)
        feed_digest(h, list(self.reactions))
        self._feed_rate_evaluator(h)
        feed_digest(h, self.species)
        feed_digest(h, (self.rec_mode, self.singlet_routing, self.digits,
                        self.h2s_mixing, float(self.cascade_energy),
                        float(self.cascade_energy_H)))
        for mod in (sys.modules[__name__], b1, b1.sf, b3, rl, hn2, gmn, pdb,
                    dt):
            h.update(hashlib.sha256(open(mod.__file__, 'rb').read()).digest())
        for path in sorted(dt.PINNED_FILES):
            h.update(hashlib.sha256(open(path, 'rb').read()).digest())
        return h.hexdigest()

    def _adopted_evaluator(self):
        """The adopted module function the rate evaluator is, or None."""
        return adopted_evaluator_name(self.rate_coefficient)

    def _feed_rate_evaluator(self, h):
        """The rate evaluator in the common key, by the reuse policy
        (held_outcome_reuse): 'adopted' (default): an adopted module
        function by name and the bytes of the modules it reads (their data
        bound by the reaction-set and pinned-file digests); any other
        evaluator a random marker (no reuse across calls); 'traced': any
        evaluator by its content (feed_digest: safe only within what that
        traversal sees); 'never': a random marker."""
        mode = self.held_outcome_reuse
        name = self._adopted_evaluator()
        if mode == 'never' or (mode == 'adopted' and name is None):
            _unreadable(h, 'rate evaluator (%s)' % mode)
            return
        feed_digest(h, self.rate_coefficient)

    def held_outcomes_layer_digests(self):
        """sha256 for each layer of its own inputs of the held outcomes:
        T, the Spencer-Fano solution (its content), the rate scales and
        the photochemical rates of the layer (the absorption and reaction-event outcomes of layer
        j depend on these and on the common inputs only; option d of
        integration step 2c)."""
        import hashlib
        import pickle
        out = []
        for j in range(self.nz):
            h = hashlib.sha256()
            h.update(np.float64(self.T[j]).tobytes())
            # the solution's content (its 'timing' record of wall times
            # excluded: it differs between equal solutions)
            feed_digest(h, {k: v for k, v in vars(self.sf[j]).items()
                            if k != 'timing'})
            feed_digest(h, self.scales_at(j))
            feed_digest(h, self.pr[j])
            out.append(h.hexdigest())
        return out

    def held_outcomes_digest(self):
        """sha256 of every input of the held outcomes (the common digest
        and every layer digest)."""
        import hashlib
        h = hashlib.sha256()
        h.update(self.held_outcomes_global_digest().encode())
        for d in self.held_outcomes_layer_digests():
            h.update(d.encode())
        return h.hexdigest()

    def post(self, q):
        """Everything linear in q: event rates, emitted photons, absorbed
        photons, level populations and the levels' diffuse absorption."""
        nz, nt = self.nz, self.nt
        n_level = np.zeros((nz, 3))
        events = []
        emitted = [dict() for _ in range(nz)]      # key -> [count, energy]
        node_out = [Outcome() for _ in range(nz)]
        noloss_flow = []
        unrated_bound = []
        for j in range(nz):
            loc = self.local[j]
            qj = q[j*nt:(j + 1)*nt]
            node_out[j].add(self.stellar_out[j])
            for t in self.types:
                if qj[self.ti[t]] != 0.0:
                    node_out[j].add(loc['outs'][t], qj[self.ti[t]])
            for k, lev in enumerate(LEVELS):
                if qj[self.ti[lev]] > 0.0:
                    if loc['nu_tot'][lev] <= 0.0:
                        raise ValueError('He(%s) seeded without loss' % lev)
                    n_level[j, k] = qj[self.ti[lev]]/loc['nu_tot'][lev]
                    unrated = loc['table'][lev][2]
                    if unrated:
                        # gate 1: bound share of the unrated partners
                        share = UNRATED_PARTNER_K_MAX*sum(
                            self.n[j].get(p_, 0.0) for p_ in unrated) / \
                            loc['nu_tot'][lev]
                        unrated_bound.append((lev, j, share,
                                              n_level[j, k], list(unrated)))
                        if self.strict and not share < GATE_SHARE:
                            each = sorted(
                                ((UNRATED_PARTNER_K_MAX
                                  * self.n[j].get(p_, 0.0)
                                  / loc['nu_tot'][lev], p_)
                                 for p_ in unrated), reverse=True)
                            carry, acc = [], 0.0
                            for v, p_ in each:
                                if acc >= 0.9*share:
                                    break
                                carry.append('%s %.2e' % (p_, v))
                                acc += v
                            raise ValueError(
                                'He(%s) de-excitation partners without an'
                                ' adopted rate at node %d (level populated):'
                                ' bound share %.3e of the level loss (k_max'
                                ' %.1e) not below %.0e; the partners carrying'
                                ' 90%% of the bound (their shares): %s; all'
                                ' %d partners: %s'
                                % (lev, j, share, UNRATED_PARTNER_K_MAX,
                                   GATE_SHARE, ', '.join(carry),
                                   len(unrated), ' '.join(unrated)))
                    if loc['table'][lev][1] == 'missing':
                        raise ValueError('stellar photoionization of He(%s)'
                                         ' at node %d not given (level'
                                         ' populated)' % (lev, j))
            qC = np.array([qj[self.ti[s]] for s in self.charged])
            flow = loc['G'] @ qC
            # a species reached without any loss channel at this ion state:
            # refused at the converged state (run); during the iteration it
            # can be the lag of the ion state (e.g. a layer without stellar
            # input starts with no electrons, so its cations have no loss
            # until B2 sees the column's own photons)
            for s in loc['noloss']:
                if flow[loc['ci'][s]] > 0.0:
                    noloss_flow.append((s, j))
            for s, why in self._invalid.get(j, {}).items():
                if flow[loc['ci'][s]] > 0.0:
                    raise ValueError('%s produced at node %d, a loss channel'
                                     ' without a valid rate: %s'
                                     % (s, j, why[0]))
            ev = {}
            for rid, (rx, per_seed) in loc['ev_rx'].items():
                ev[rid] = float(per_seed @ qC)
            events.append(ev)
        # transfer of every emitted photon type; photons emitted by the
        # absorption events are transferred in turn (generations).  The
        # absorption at each layer is accumulated by the processes that
        # own the absorbing layers (option a of integration step 2c), each
        # in the serial event order, so every layer's sums are those of
        # one process; the column sums of the cascade and of all absorbed
        # energy are summed layer by layer (each layer in event order),
        # then over the layers in ascending order, in every case.
        absorbed = [Outcome() for _ in range(nz)]
        level_abs = np.zeros((nz, 3))
        boundary = dict(to_wind=0.0, to_space=0.0, to_bottom=0.0)
        band = {}
        cascade_lay = np.zeros(nz)
        internal_lay = np.zeros(nz)
        gen = [{k: (c, e) for k, (c, e) in node_out[j].photons.items()}
               for j in range(nz)]
        for g in range(self.MAX_GENERATIONS + 1):
            for j in range(nz):
                for key, (cnt, en) in gen[j].items():
                    if cnt == 0.0:
                        continue
                    r = self.response(j, key)
                    for b in ('to_wind', 'to_space', 'to_bottom'):
                        boundary[b] += r[b]*en*self.dz[j]
                        band.setdefault(self._band(key), dict(
                            to_wind=0.0, to_space=0.0, to_bottom=0.0))[b] += \
                            r[b]*en*self.dz[j]
            self._gen = gen
            self._absorbed_now = (absorbed, level_abs, cascade_lay,
                                  internal_lay)
            try:
                parts = self._map_layers('_absorption_task', range(nz))
            finally:
                del self._gen, self._absorbed_now
            nxt = [dict() for _ in range(nz)]
            for part in parts:
                for i, ab, la, nx, ca, ia in part:
                    absorbed[i] = ab
                    level_abs[i] = la
                    nxt[i] = nx
                    cascade_lay[i] = ca
                    internal_lay[i] = ia
            gen = nxt
            if not any(gen):
                break
        else:
            raise ValueError('photon generations beyond %d'
                             % self.MAX_GENERATIONS)
        cascade_abs = 0.0
        internal_abs = 0.0
        for i in range(nz):
            cascade_abs += cascade_lay[i]
            internal_abs += internal_lay[i]
        second = [Outcome() for _ in range(nz)]
        return dict(n_level=n_level, level_abs=level_abs, events=events,
                    noloss_flow=noloss_flow, unrated_bound=unrated_bound,
                    node_out=node_out, absorbed=absorbed, second=second,
                    boundary=boundary, band=band,
                    cascade_absorbed=cascade_abs,
                    internal_absorbed=internal_abs)

    def _absorption_task(self, layers):
        """One generation of the transfer for the absorbing layers given:
        every emitter's photons (self._gen) in the serial order, only the
        events at these layers; returns for each layer its absorbed
        outcome (continuing self._absorbed_now), level absorption, next
        generation photons and its cascade and absorbed energy sums, each
        continuing the accumulation of the earlier generations.  The
        events of a layer are collected in the serial order and summed by
        ordered cumulative sums (accumulate_events), the same sums as one
        Outcome.add per event."""
        mine = set(layers)
        ab0, la0, ca0, ia0 = self._absorbed_now
        ev = {i: ([], [], [], [], []) for i in layers}
        for j in range(self.nz):
            for key, (cnt, en) in self._gen[j].items():
                if cnt == 0.0:
                    continue
                casc = key[0] == 'cascade'
                for (i, s, E, kind, f) in self.response(j, key)['events']:
                    if i not in mine:
                        continue
                    zs, rates, Es, cs, lv = ev[i]
                    zs.append(self.absorption_outcome(i, s, E, kind))
                    rates.append(cnt*f)
                    Es.append(E)
                    cs.append(casc)
                    lv.append(LEVELS.index(s[3:-1]) if s.startswith('He(')
                              else -1)
        out = []
        for i in layers:
            zs, rates, Es, cs, lv = ev[i]
            ab, la, nx, ca, ia = accumulate_events(
                copy_outcome(ab0[i]), la0[i].copy(), float(ca0[i]),
                float(ia0[i]), zs, np.array(rates, dtype=float),
                np.array(Es, dtype=float), np.array(cs, dtype=bool),
                np.array(lv, dtype=int), self.dz[i])
            out.append((i, ab, la, nx, ca, ia))
        return out

    def _band(self, key):
        if key[0] == 'line':
            return {'He584': 'He 58.4 nm line',
                    'HLya': 'H Ly-alpha line'}[key[1]]
        if key[0] == 'cascade':
            return {HE_CASCADE: 'He cascade', H_CASCADE: 'H cascade'}[key[1]]
        return 'continuum %.4f eV' % key[1]

    # ------------------------------------------------------- acceptance
    def finish(self, q, A, s0, post, b2res, history, cond):
        nz = self.nz
        nodes = []
        for j in range(nz):
            tot = Outcome()
            tot.add(post['node_out'][j])
            tot.add(post['absorbed'][j])
            tot.add(post['second'][j])
            emitted = sum(e for k, (c, e) in tot.photons.items())
            by_band = {}
            for k, (c, e) in tot.photons.items():
                by_band[self._band(k)] = by_band.get(self._band(k), 0.0) + e
            recorded = sum(tot.recorded.values())
            dhn = sum(self.h(s)*v for s, v in tot.neutrals.items())
            named = sum(tot.named.values())
            residual = tot.absorbed - tot.heat - emitted - recorded - dhn \
                - named - tot.dh_charged - tot.stock
            tend = {}
            for s, v in tot.neutrals.items():
                tend[s] = tend.get(s, 0.0) + v
            # the collider M of three-body reactions is not changed by them
            if abs(tend.pop('M', 0.0)) > 1e-9*max(
                    abs(v) for v in list(tend.values()) + [1e-300]):
                raise ValueError('the collider M changed at node %d' % j)
            el = {}
            for s, v in tend.items():
                for e, m in pdb.elements(s).items():
                    el[e] = el.get(e, 0.0) + m*v
            # gross loss and production of each neutral (B6 forcing: the
            # loss as L_m n_m with the loss frequency L_m = loss / n_m)
            loss = {s: v for s, v in tot.loss.items() if s != 'M'}
            prod = {s: tend.get(s, 0.0) + loss.get(s, 0.0)
                    for s in set(tend) | set(loss)}
            lfreq = {s: v/self.n[j][s] for s, v in loss.items()
                     if self.n[j].get(s, 0.0) > 0.0}
            # gross event scale of the node (the net tendencies cancel):
            # seeds + chain events + absorbed energy / 1 eV
            scale = float(np.sum(np.abs(q[j*self.nt:(j + 1)*self.nt]))) \
                + sum(abs(v) for v in post['events'][j].values()) \
                + abs(tot.absorbed)
            # HNC product approximation: events of the rows carrying HNC
            # as HCN and the heat attributed to it [eV cm^-3 s^-1]
            hnc_ev = {rid: post['events'][j].get(rid, 0.0)
                      for rid in self.hnc_rows}
            nodes.append(dict(
                ionizing_photons=dict(tot.ionizing),
                dropped_ionization={s: tot.ionizing.get(s, 0.0)
                                    for s in self.dropped_absorbers},
                hnc_as_hcn=dict(events=hnc_ev,
                                heat=self.hnc_isomer_energy
                                * sum(hnc_ev.values())),
                neutrals_set_to_zero=list(self.zero_neutrals[j]),
                dropped_quench={lv: {p: v for (l2, p), v in
                                     tot.quenched.items() if l2 == lv}
                                for lv in sorted({l2 for l2, _ in
                                                  tot.quenched})},
                level_loss_events={lev: float(post['n_level'][j, k]
                                              * self.local[j]['nu_tot'][lev])
                                   for k, lev in enumerate(LEVELS)},
                absorbed=tot.absorbed, heat=tot.heat, emitted=emitted,
                emitted_by_band=by_band,
                stellar_level_absorbed=sum(
                    post['n_level'][j, k]*sum(f*E for E, f in
                                              self.lev_pi[j].get(lev, []))
                    for k, lev in enumerate(LEVELS)),
                stellar_level_events=sum(
                    post['n_level'][j, k]*sum(f for E, f in
                                              self.lev_pi[j].get(lev, []))
                    for k, lev in enumerate(LEVELS)),
                recorded=dict(tot.recorded), neutral_enthalpy=dhn,
                named=dict(tot.named), charged_enthalpy=tot.dh_charged,
                level_stock=tot.stock, residual=residual,
                tendencies=tend, element_change=el, tendency_scale=scale,
                neutral_loss=loss, neutral_production=prod,
                loss_frequency=lfreq,
                ion_state=b2res[j],
                b2_stability_status=getattr(b2res[j], 'stability_status',
                                            'not recorded'),
                seeds=dict(zip(
                    self.types, q[j*self.nt:(j + 1)*self.nt])),
                level_population=dict(zip(LEVELS, post['n_level'][j])),
                events=post['events'][j]))
        result = dict(nodes=nodes, boundary=post['boundary'],
                      band=post['band'], history=history,
                      iterations=len(history), condition_1=cond,
                      cascade_absorbed=post['cascade_absorbed'],
                      internal_absorbed=post['internal_absorbed'],
                      diagnostics=dict(self.diag), line=dict(
                          tau0=self.line['tau0'], xmax=self.line['xmax'],
                          points=self.nx), converged=True)
        dz = self.dz
        # photoionisation of absorbers without a cation in the table: the
        # dropped photons over the column [cm^-2 s^-1] and their share of
        # the stellar and of all ionizing photons.  One event definition:
        # a photon absorbed in a photoionisation channel at or above its
        # threshold (or dropped); stellar = the ground-state events of the
        # stellar input (photons reclassified as unassigned below threshold
        # excluded) + the stellar photoionizations of the He levels, each
        # once; all = every such event at the node (stellar, the column's
        # own photons, the diffuse level absorption); Penning events are
        # not photons and are in neither.
        st_ground = {}
        for j in range(nz):
            for a, v in self.stellar_out[j].ionizing.items():
                st_ground[a] = st_ground.get(a, 0.0) + dz[j]*v
        st_level = sum(dz[j]*nd['stellar_level_events']
                       for j, nd in enumerate(nodes))
        st_all = sum(st_ground.values()) + st_level
        all_ion = sum(dz[j]*sum(nd['ionizing_photons'].values())
                      for j, nd in enumerate(nodes))
        drop = {}
        for s in self.dropped_absorbers:
            st = st_ground.get(s, 0.0)
            tot = sum(dz[j]*nodes[j]['dropped_ionization'][s]
                      for j in range(nz))
            drop[s] = dict(stellar_photons=st, all_photons=tot,
                           stellar_share=st/st_all if st_all > 0.0 else 0.0,
                           all_share=tot/all_ion if all_ion > 0.0 else 0.0)
        result['dropped_ionization'] = drop
        result['ionizing_photons_column'] = dict(
            stellar=st_all, stellar_ground=sum(st_ground.values()),
            stellar_level=st_level, all=all_ion)
        result['dropped_ionization_note'] = (
            'an absorber without a cation in the species table: its'
            ' photoionisation makes no ion and its photoelectron is not'
            ' degraded (no secondary ionization, excitation or heat); the'
            ' absorbed energy is the named term dropped_ionization')
        # He level quenching with products not carried (He(2^3S) + C2H2):
        # column events [cm^-2 s^-1], their energy [eV cm^-2 s^-1] and two
        # shares with their denominators stated
        # (by level and partner: each level's own energy and loss as the
        # denominator, the same energy the layer ledger books)
        col_abs = sum(dz[j]*nd['absorbed'] for j, nd in enumerate(nodes))
        dq = {}
        for lv in sorted({lv for nd in nodes for lv in nd['dropped_quench']}):
            lev_loss = sum(dz[j]*nd['level_loss_events'][lv]
                           for j, nd in enumerate(nodes))
            dq[lv] = {}
            for p in sorted({p for nd in nodes
                             for p in nd['dropped_quench'].get(lv, {})}):
                ev = sum(dz[j]*nd['dropped_quench'].get(lv, {}).get(p, 0.0)
                         for j, nd in enumerate(nodes))
                dq[lv][p] = dict(
                    column_events=ev, column_energy=ev*E_LEVEL[lv],
                    share_of_level_loss=(ev/lev_loss if lev_loss > 0.0
                                         else 0.0),
                    share_of_absorbed_energy=(ev*E_LEVEL[lv]/col_abs
                                              if col_abs > 0.0 else 0.0))
        result['dropped_quench'] = dq
        # gate 1 record: unrated He-level partners, bound shares by level
        ub = {}
        for lev, j, share, nlev, parts in post['unrated_bound']:
            d = ub.setdefault(lev, dict(partners=set(), max_share=0.0,
                                        w=0.0, ws=0.0,
                                        layer=np.zeros(nz)))
            d['partners'] |= set(parts)
            d['layer'][j] = share
            d['max_share'] = max(d['max_share'], share)
            wgt = nlev*self.local[j]['nu_tot'][lev]*dz[j]
            d['w'] += wgt
            d['ws'] += wgt*share
        result['unrated_partner_bound'] = {
            lev: dict(partners=sorted(d['partners']),
                      max_share=d['max_share'],
                      column_share=d['ws']/d['w'] if d['w'] > 0.0 else 0.0,
                      layer_share=d['layer'],
                      k_max=UNRATED_PARTNER_K_MAX, gate=GATE_SHARE)
            for lev, d in ub.items()}
        # gate 2 record and check: column-photon energy absorbed by the
        # absorbers whose products are not followed
        pre = 'excluded_absorber_absorption:'
        by_abs = {a: np.array([post['absorbed'][j].named.get(pre + a, 0.0)
                               for j in range(nz)])
                  for a in self.untracked_absorbers}
        exc = sum(by_abs.values()) if by_abs else np.zeros(nz)
        absd = np.array([post['absorbed'][j].absorbed for j in range(nz)])
        lay = np.where(absd > 0.0, exc/np.where(absd > 0.0, absd, 1.0), 0.0)
        cabs = float(np.sum(absd*dz))
        col = float(np.sum(exc*dz))/cabs if cabs > 0.0 else 0.0
        col_by = {a: float(np.sum(v*dz))/cabs if cabs > 0.0 else 0.0
                  for a, v in by_abs.items()}
        result['excluded_absorbers'] = dict(
            layer_share=lay,
            absorbers={k: list(v) for k, v in
                       self.untracked_absorbers.items()},
            max_layer_share=float(lay.max()) if lay.size else 0.0,
            column_share=col, gate=GATE_SHARE,
            column_share_by_absorber=col_by,
            note='opacity kept in the transfer; the column photons they'
            ' absorb are the named term excluded_absorber_absorption (no'
            ' products); share of the column photons\' absorbed energy')
        if self.strict and self.untracked_absorbers and not (
                lay.max() < GATE_SHARE and col < GATE_SHARE):
            raise vs.Refusal('absorbers without 0 K enthalpies of their'
                             ' products take %.3e (largest layer) / %.3e'
                             ' (column) of the column photons\' absorbed'
                             ' energy, not below %.0e; column shares %s'
                             % (lay.max(), col, GATE_SHARE, ', '.join(
                                 '%s %.3e' % kv for kv in sorted(
                                     col_by.items(), key=lambda x: -x[1])
                                 if kv[1] > 0.0)))
        # what a later solve on the same layout may start from
        # (run(initial_state=...)): an iterate, never an accepted result
        result['restart_state'] = dict(
            layout=self.layout_digest(), ion=list(b2res),
            n_level=post['n_level'].copy(),
            level_abs=post['level_abs'].copy(),
            held_outcomes=dict(
                digest=self.held_outcomes_digest(),
                global_=self.held_outcomes_global_digest(),
                layers=self.held_outcomes_layer_digests(),
                absorption=dict(self._z_cache), reaction=dict(self._rx_cache),
                split=dict(self._split_cache),
                layer_diag={j_: (set(v[0]), v[1])
                            for j_, v in self._layer_diag.items()}))
        # the number of layers whose held outcomes were reused (0: none)
        result['held_outcomes_reused'] = getattr(
            self, 'held_outcomes_reused', 0)
        result['held_outcome_reuse'] = dict(
            mode=self.held_outcome_reuse,
            adopted_evaluator=self._adopted_evaluator())
        result['dropped_quench_note'] = (
            'He metastable (2^3S, 2^1S, 2^1P) quenching whose products are'
            ' not carried (C2H2: C2H2+ outside the ion set): the level'
            ' returns to ground He, the excitation energy of the quenched'
            ' level for each event is the named term'
            ' dropped_quench (no heat, photon, charged or C2H2 source).'
            ' Recorded by level and partner; share_of_level_loss = events /'
            ' all loss events of that level in the column (sum of n(level) x'
            ' total loss frequency x dz);'
            ' share_of_absorbed_energy = event energy / photon energy'
            ' absorbed in the column.  Chang et al. 1978 measured about 6%'
            ' dissociative excitation for He(2^3S) + C2H2 (descriptive only,'
            ' not used).')
        result['hnc_as_hcn'] = dict(
            rows=list(self.hnc_rows),
            isomer_energy_eV=self.hnc_isomer_energy,
            note='heat of the HNC product approximation (user decision'
            ' 2026-11-18): each event of these rows carries HNC as HCN and'
            ' releases dfH0(HNC) - dfH0(HCN) more heat than with HNC',
            column_events={rid: sum(dz[j]*nodes[j]['hnc_as_hcn']['events']
                                    [rid] for j in range(nz))
                           for rid in self.hnc_rows},
            column_heat=sum(dz[j]*nodes[j]['hnc_as_hcn']['heat']
                            for j in range(nz)))
        result['neutrals_set_to_zero'] = sorted(
            set.intersection(*[set(z) for z in self.zero_neutrals]))
        result['neutrals_outside_table'] = list(self.outside_table)
        self.accept(result)
        return result

    LEDGER_TOL = 1e-9

    def accept(self, result):
        """B4 checks and the energy and finiteness checks on the returned
        state (a failed check refuses).  The node energy residual is
        recomputed from its terms here (the stored value is not trusted):
          absorbed - heat - emitted - recorded - dH(neutrals) - named
            - dH(charged) - level stock
        must be finite and within LEDGER_TOL of the node's gross energy
        scale (absorbed + |heat| + emitted + recorded + |dH| + |named|);
        dH(charged) and the level stock must vanish to the same tolerance
        (steady state); every node quantity must be finite; and over the
        column the emitted photon energy must equal the internally
        absorbed energy plus the three boundary terms."""
        def finite(x, what, j):
            vals = list(x.values()) if isinstance(x, dict) else [x]
            for v in vals:
                if not np.isfinite(v):
                    raise vs.Refusal('%s not finite at node %d' % (what, j))
        checks = []
        tol = self.LEDGER_TOL
        col_emitted = 0.0
        for j, nd in enumerate(result['nodes']):
            for k in ('absorbed', 'heat', 'emitted', 'neutral_enthalpy',
                      'charged_enthalpy', 'level_stock', 'residual',
                      'tendency_scale', 'stellar_level_absorbed'):
                finite(nd[k], k, j)
            for k in ('recorded', 'named', 'tendencies', 'element_change',
                      'seeds', 'level_population', 'events',
                      'emitted_by_band'):
                finite(nd[k], k, j)
            res = nd['ion_state']
            finite(res.electron_density, 'electron density', j)
            finite(res.cation_densities, 'cation densities', j)
            finite(res.anion_densities, 'anion densities', j)
            dhn = sum(self.h(s)*v for s, v in nd['tendencies'].items())
            rec = sum(nd['recorded'].values())
            named = sum(nd['named'].values())
            r = nd['absorbed'] - nd['heat'] - nd['emitted'] - rec - dhn \
                - named - nd['charged_enthalpy'] - nd['level_stock']
            gross = abs(nd['absorbed']) + abs(nd['heat']) \
                + abs(nd['emitted']) + abs(rec) + abs(dhn) \
                + sum(abs(v) for v in nd['named'].values())
            if not (np.isfinite(r) and abs(r) <= tol*max(gross, 1e-300)):
                raise vs.Refusal('energy ledger not closed at node %d:'
                                 ' residual %.3e of %.3e' % (j, r, gross))
            if not abs(nd['residual'] - r) <= tol*max(gross, 1e-300):
                raise vs.Refusal('stored energy residual differs from its'
                                 ' terms at node %d' % j)
            for k in ('charged_enthalpy', 'level_stock'):
                if not abs(nd[k]) <= tol*max(gross, 1e-300):
                    raise vs.Refusal('%s not steady at node %d: %.3e'
                                     % (k, j, nd[k]))
            col_emitted += nd['emitted']*self.dz[j]
            ntot = sum(self.n[j].values())
            x = vs.check_electron_fraction(res.electron_density, ntot)
            seeds = nd['seeds']
            P = sum(v for t, v in seeds.items() if t in self.species and
                    t != 'e-' and self.species[t].charge > 0)
            S = sum(v for t, v in seeds.items() if t in self.species and
                    t != 'e-' and self.species[t].charge < 0)
            vs.check_attachment_bound(S, P)
            active = [s for s in res.active_species if s != 'e-']
            if active and len(res.neutral_manifold_eigenvalues) == 0:
                raise vs.Refusal('B2 returned no eigenvalues for the active'
                                 ' ions at node %d' % j)
            slow = vs.check_steady_ions(res.neutral_manifold_eigenvalues,
                                        float(self.tt[j]))
            if self.mech is not None:
                bad = [s for s in nd['tendencies'] if s not in self.mech]
                if bad:
                    raise vs.Refusal('neutral products outside the'
                                     ' mechanism at node %d: %s' % (j, bad))
            sc = nd['tendency_scale']
            if not all(abs(v) <= 1e-9*sc
                       for v in nd['element_change'].values()):
                raise vs.Refusal('element budget of the tendencies not'
                                 ' closed at node %d: %r'
                                 % (j, nd['element_change']))
            ne = res.electron_density
            bound = {lev: hl.singlet_quenching_gas_kinetic_estimate(
                lev, float(self.T[j]), ne) for lev in ('2^1S', '2^1P')}
            frac = {lev: bound[lev]/(bound[lev] + self.local[j]['nu_tot'][lev])
                    for lev in bound}
            # He(2^1P) + H: rate 0 by decision; a gas-kinetic estimate
            # against the other losses of 2^1P
            bH = hl.he21p_h_quenching_gas_kinetic_estimate(float(self.T[j]),
                                                  self.n[j].get('H', 0.0))
            fH = bH/(bH + self.local[j]['nu_tot']['2^1P'])
            # H(2s): the adopted branching and its sensitivity entries,
            # branching values at the SAME state (not reconverged columns)
            n_p = res.cation_densities.get('H+', 0.0)
            br = self.h2s_branching(j, res)
            sens = {}
            for other in ('seaton_1955', 'pengelly_seaton_1964', 'none'):
                if other == self.h2s_mixing:
                    continue
                if other == 'pengelly_seaton_1964' and \
                        not res.electron_density > 0.0:
                    continue
                sens['mixing ' + other] = self.h2s_branching(
                    j, res, mixing=other)
            sens['without He quenching'] = self.h2s_branching(
                j, res, he_quenching=False)
            sens['H2 non-radiative share 0'] = self.h2s_branching(
                j, res, h2_nonradiative_share=0.0)
            sens['cross section held at the lowest measured speed'] = \
                self.h2s_branching(j, res,
                                   cross_section='held_at_lowest_measured')
            sens['H2 non-radiative branch as H(1s) + H2 + heat'] = \
                self.h2s_branching(j, res,
                                   h2_nonradiative_product='H + H2 + heat')
            Tj = float(self.T[j])
            mix = dict(adopted=self.h2s_mixing, branching=br,
                       He_quenching=hn2.HE_QUENCHING_STATUS,
                       H2_quenching=hn2.H2_QUENCHING_STATUS,
                       extrapolated_share={
                           'He': hn2.extrapolated_share(Tj, 'He'),
                           'H2': hn2.extrapolated_share(Tj, 'H2')},
                       sensitivity_note='branching values at the same'
                       ' state, not reconverged columns',
                       sensitivity_at_same_state={
                           k: dict(two_photon=v['two_photon'],
                                   h3plus=v['h3plus'],
                                   nonradiative_heat=v['nonradiative_heat'],
                                   lyman_alpha=v['lyman_alpha'])
                           for k, v in sens.items()},
                       n_p=n_p, seeds=nd['seeds'].get('H(2s)', 0.0))
            checks.append(dict(node=j, x_e=x, attachment=S, ionization=P,
                               slowest_damping=slow,
                               b2_stability_status=getattr(
                                   res, 'stability_status', 'not recorded'),
                               energy_residual=r,
                               energy_scale=gross,
                               singlet_quench_estimate_fraction=frac,
                               he21p_h_estimate_fraction=fH,
                               hydrogen_2s_mixing=mix))
        b = result['boundary']
        for k in ('to_wind', 'to_space', 'to_bottom'):
            if not np.isfinite(b[k]):
                raise vs.Refusal('boundary term %s not finite' % k)
        col = col_emitted - result['internal_absorbed'] - b['to_wind'] \
            - b['to_space'] - b['to_bottom']
        if not (np.isfinite(col) and abs(col) <= tol*max(col_emitted,
                                                         1e-300)):
            raise vs.Refusal('column photon energy not closed: emitted %.6e,'
                             ' difference %.3e' % (col_emitted, col))
        result['acceptance'] = checks
        result['column_photon_closure'] = col
        result['estimates_stated'] = [
            'H(2s) mixing by protons and electrons below 1e4 K: Seaton 1955'
            ' 1e4 K values (labeled estimate)',
            'H(2s) + He: ' + hn2.HE_QUENCHING_STATUS,
            'H(2s) + H2: ' + hn2.H2_QUENCHING_STATUS,
            "sensitivity entry 'H2 non-radiative share 0' assigns the"
            ' entire H2 loss to Ly-alpha',
            'every sensitivity entry is a branching value at the same'
            ' state, not a reconverged column']
        if self.reaction_set is not None:
            result['reaction_set'] = {k: self.reaction_set[k] for k in (
                'active_sha256', 'kida_sha256', 'shared_sha256')}
        statuses = {}
        if self.rate_status is not None:
            for j in range(self.nz):
                rec = vs.rate_status_record(self.reactions, float(self.T[j]),
                                            self.rate_status)
                for rid, st in rec.items():
                    statuses.setdefault(rid, []).append((j, st))
        # Source applicability of the He(2^3S) temperature-law rows (CO2,
        # O2 measured; NO, N2O, C2H6 estimated temperature dependence),
        # including the distinction between the measured range and the L74
        # clamp, at the nodes where the partner is present
        ptable = self.ptable if self.ptable is not None else dt.penning_rate_table()
        result['diagnostics']['penning_source_status'] = [
            dict(node=j, **status)
            for j in range(self.nz)
            for row in ptable if self.n[j].get(row['partner'], 0.0) > 0.0
            for status in [dt.penning_source_status(row, self.T[j])]
            if status is not None]
        result['rate_status'] = statuses
        result['rate_scales'] = (
            [dict(d) for d in self.rate_scales]
            if isinstance(self.rate_scales, list) else dict(self.rate_scales))
        result['external_checks'] = [chk(self, result)
                                     for chk in self.acceptance_checks]
        return result


def condition_number_1(M, lu=None):
    """Estimate of the 1-norm condition number ||M||_1 ||M^-1||_1 from the
    LU factorization of M (scipy.linalg.lu_factor; computed here when not
    given) by LAPACK dgecon (Hager-Higham estimator of ||M^-1||_1).  The
    estimate is a lower bound of the exact value and usually within a
    factor of a few of it (tests/test_condition_estimate compares it with
    numpy.linalg.cond(M, 1) on the measured matrices); no inverse is
    formed.  An exactly singular factorization gives inf."""
    from scipy.linalg import lapack
    if lu is None:
        lu = scipy.linalg.lu_factor(M)
    anorm = float(np.max(np.sum(np.abs(M), axis=0)))
    rcond, info = lapack.dgecon(lu[0], anorm, norm='1')
    if info != 0:
        raise ValueError('dgecon failed (info %d)' % info)
    return float('inf') if rcond == 0.0 else 1.0/float(rcond)


def outer_residual(prev, new):
    """Non-cancelling outer residual: for every family (a seed type over
    the nodes, an ion density, n_e, a level population, ...) the max-norm
    change divided by that family's max-norm, the scale floored at 1e-8 of
    the largest family max of the same kind (prefix before ':').
    Returns dict(max=..., by_family={...})."""
    if prev is None:
        return dict(max=np.inf, by_family={})
    kind_max = {}
    for k, v in new.items():
        kd = k.split(':')[0]
        kind_max[kd] = max(kind_max.get(kd, 0.0),
                           float(np.max(np.abs(v))) if np.size(v) else 0.0)
    by = {}
    for k, v in new.items():
        p = prev.get(k, np.zeros_like(v))
        sc = max(float(np.max(np.abs(v))) if np.size(v) else 0.0,
                 float(np.max(np.abs(p))) if np.size(p) else 0.0,
                 1e-8*kind_max[k.split(':')[0]], 1e-300)
        by[k] = float(np.max(np.abs(np.asarray(v) - np.asarray(p))))/sc
    return dict(max=max(by.values()) if by else 0.0, by_family=by)
