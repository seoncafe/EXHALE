"""The ion-chemistry reaction set the column executes: the active rows of
data_collection/shared_rates.combined_reaction_set (KIDA rows, the generic
mutual-neutralization estimates, the wind's definitions 'wind:' and the
published non-wind rows 'lit:'), bound to pinned digests, as Codex
Reaction records, with the ONE rate evaluator and the rate-status and
three-body checks the column acceptance calls.

 - KIDA rows and estimates: the records of codex_ion_kinetics.
   reaction_subset.read_subset (the estimates matched by their file line:
   shared_rates names them kida_subset:ESTIMATE_MN:file_line_<n>, the
   reader estimate_MN:<reactants> with source_line n); evaluated by
   ion_reactions.coefficient.
 - 'wind:' rows: law 'wind', wind_molecular_rates.rate_coefficient (the
   wind's value at T); 'lit:' rows: law 'lit',
   the published coefficient selected in shared_rates.EVAL.  Their published range is not
   enforced by Tmin_K/Tmax_K (set wide); range_status reports it, and the
   acceptance records every status other than 'inside'.
 - Three-body rows (order 3, cm^6 s^-1) carry the collider 'M' as a
   reactant and a product: species 'M' (charge 0, no nuclei); its density
   is the total neutral density of the node (the column driver supplies
   it), entering once by mass action.
"""
from collections import Counter
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
from . import ion_reactions as ir            # noqa: E402
from . import reaction_subset as rsub        # noqa: E402
from . import shared_rates as sr             # noqa: E402
from . import subset_species as ss           # noqa: E402
from . import wind_molecular_rates as wm     # noqa: E402

COLLIDER = 'M'
# the binding digests of the closed KIDA extraction v2 (codex_ion_kinetics/
# CLOSED_V2_HANDOFF.txt, 2026-11-18), in the argument order of load():
# extraction, shared table, active set (697 rows, 59 species and M)
CLOSED_V2_DIGESTS = (
    'e7877590a2ab2d950bcbf4ea9d57c023b63084273d7a92fcb18187a6e4e171fa',
    '9f7ec80b80e9cbda332af6b1c47fcbb68e9ac9597abba59e10f267f8f24e4359',
    '543e59fa532a92e3583e673e033076300eb6d038055ce75d8ed190eacc678eb9')


def species():
    """Codex's species table plus the three-body collider M."""
    sp = dict(ss.SPECIES)
    sp[COLLIDER] = ir.Species(0, {})
    return sp


def load(expected_kida_sha256, expected_shared_sha256,
         expected_active_sha256):
    """(reactions, record): Reaction records of the active set and the
    combined_reaction_set record (digests) with 'executed_identifiers',
    the complete identifier set the column must execute.  All three
    digests are bound (CLOSED_V2_DIGESTS)."""
    rec = sr.combined_reaction_set(expected_kida_sha256,
                                   expected_shared_sha256)
    if rec['active_sha256'] != expected_active_sha256:
        raise ValueError('active reaction set digest %s differs from the'
                         ' pinned %s' % (rec['active_sha256'],
                                         expected_active_sha256))
    sub = rsub.read_subset(sr.KIDA, expected_sha256=expected_kida_sha256)
    by_id = {r.identifier: r for r in sub.reactions}
    by_line = {r.source_line: r for r in sub.reactions
               if r.identifier.startswith('estimate_MN:')}
    out = []
    for row in rec['active']:
        src = row['source']
        if src == 'kida':
            out.append(by_id[row['id']])
        elif src == 'estimate':
            line = int(row['id'].rsplit('_', 1)[1])
            out.append(by_line[line])
        elif src in ('wind', 'lit'):
            out.append(ir.Reaction(
                row['id'], dict(Counter(row['reactants'])),
                dict(Counter(row['products'])), src, (), 1.0, 1.0e9,
                '%s (%s)' % (row.get('function', ''), src), 1))
        else:
            raise ValueError('unknown row source %s' % src)
    # the identifiers the column executes, one for each active row (the
    # estimates under the reader's names)
    rec = dict(rec, executed_identifiers=[r.identifier for r in out])
    if len(set(rec['executed_identifiers'])) != len(rec['active']):
        raise ValueError('active rows and executed records differ')
    return out, rec


def parent_ion_channels(sp=None):
    """{neutral: (cation, ())}: the non-dissociative photoionisation
    channel of every neutral of the species table whose parent cation
    (name + '+', same nuclei) is in the table: with the closed extraction
    v2 this includes CO -> CO+, N2 -> N2+, CO2 -> CO2+ and HCN -> HCN+.
    Dissociative channels (H2 -> H+ + H, CH4 -> CH3+ + H, ...) are not
    separated by this map."""
    sp = species() if sp is None else sp
    out = {}
    for s, v in sp.items():
        if v.charge != 0 or s == COLLIDER:
            continue
        ion = sp.get(s + '+')
        if ion is not None and ion.charge == 1 and ion.elements == v.elements:
            out[s] = (s + '+', ())
    return out


def neutrals_without_cation(sp=None):
    """Neutrals of the species table without a parent cation in it."""
    sp = species() if sp is None else sp
    with_ion = parent_ion_channels(sp)
    return sorted(s for s, v in sp.items()
                  if v.charge == 0 and s != COLLIDER and s not in with_ion)


def rate_coefficient(rx, T, photochemical_rates=None):
    """The unscaled coefficient of any record of the set (cm^3 s^-1, or
    cm^6 s^-1 for order 3)."""
    if rx.law == 'wind':
        return wm.rate_coefficient(rx.identifier, T)[0]
    if rx.law == 'lit':
        return sr.EVAL[rx.identifier].rate_coefficient(rx.identifier, T)[0]
    return ir.coefficient(rx, T, photochemical_rates)


def rate_status(rx, T):
    if rx.law == 'wind':
        return wm.range_status(rx.identifier, T)
    if rx.law == 'lit':
        return sr.EVAL[rx.identifier].range_status(rx.identifier, T)
    # Includes the actual-temperature KIDA extrapolations in the column record.
    return ir.temperature_fit_status(rx, T)


def literature_sensitivity(case, temperatures):
    """Column constructor arguments for a named measured-rate sensitivity.

    The same physical temperature determines the coefficient ratio and the
    applicability of the selected source. Each level receives its own scales.
    """
    if case not in sr.measured.SENSITIVITY_CASES:
        raise ValueError('Unknown literature sensitivity case %r' % case)
    scales = [sr.measured.sensitivity_rate_scales(case, T) for T in temperatures]
    if not scales:
        raise ValueError('A literature sensitivity requires column temperatures')
    affected = set(scales[0])

    def status(rx, T):
        if rx.identifier in affected:
            return sr.measured.sensitivity_range_status(case, rx.identifier, T)
        return rate_status(rx, T)

    return dict(rate_scales=scales, rate_status=status)


def three_body_check(column, result):
    """The shared-rate module's He+ + H2 three-body guard at every node:
    k3 n_M / k(R17) of the wind (hep_h2_three_body_ratio), n_M the total
    neutral density, and the three-body rows executed."""
    rows = [rx.identifier for rx in column.reactions
            if COLLIDER in rx.reactants]
    ratios = []
    for j in range(column.nz):
        nM = sum(v for k, v in column.n[j].items() if k != COLLIDER)
        ratios.append(wm.hep_h2_three_body_ratio(float(column.T[j]), nM))
    return dict(check='He+ + H2 three-body', three_body_rows=rows,
                k3nM_over_R17=ratios)
