"""Read the installed lower-column reaction tables with source authentication.

Wind coefficients use the same definitions as the wind; the remaining KIDA
reactions and adopted literature rates retain their stated validity rules.
The canonical active-set digest excludes source locations and includes all
reaction identifiers, reactants, products, orders, and units.
"""
import hashlib
import math
import os
import re
import sys
from collections import Counter

MODULE_DIR = os.path.dirname(os.path.abspath(__file__))
HERE = os.path.join(MODULE_DIR, 'data')
ROOT = MODULE_DIR
from . import wind_molecular_rates as w            # noqa: E402
from . import measured_ion_rates as measured
from . import published_ion_rates as pub           # noqa: E402

# Replacement membership belongs to the adopted column extraction, rather
# than to the wind coefficient evaluator. Keep its original rows unchanged.
CLOSED_REPLACEMENTS = {
    'wind:mol_rates:rk_R11_H3p_H': [5017],
    'wind:mol_rates:rk_R14_H2_edis': [5252],
    'wind:mol_rates:rk_R9_H2p_H': [5780],
    'wind:charge_exchange:he_h_cx_rates(B2,radiative)': [5828],
    'wind:charge_exchange:he_h_cx_rates(B2,nonradiative)': [5828],
    'wind:mol_rates:rk_R10_Hp_H2v4': [6891],
    'wind:mol_rates:rk_R7_H3p_dr_3H': [7422],
    'wind:mol_rates:rk_R6_H3p_dr_H2': [7423],
}
WIND_ROWS = [dict(r, policy='wind value',
                  replaces=list(r['replaces'])
                  + CLOSED_REPLACEMENTS.get(r['id'], [])) for r in w.ROWS]
ALL_ROWS = WIND_ROWS + pub.ROWS + measured.ROWS
EVAL = {row['id']: module for module in (w, pub, measured) for row in module.ROWS}
PREFIXES = ('wind:', 'lit:')
# Rows that are separate PROCESSES of one stoichiometric reaction and are
# kept apart on purpose (radiative and dielectronic recombination;
# radiative and non-radiative charge transfer): the only rows allowed to
# share a reaction identity.
SAME_REACTION_PROCESSES = [
    {'wind:Cool_coeff:rr_badnell@alphaB_HeII_new',
     'wind:Cool_coeff:dr_HeII_badnell'},
    {'wind:Cool_coeff:alpha_rr_metal(CI)',
     'wind:Cool_coeff:alpha_dr_metal(CI)'},
    {'wind:charge_exchange:he_h_cx_rates(B2,radiative)',
     'wind:charge_exchange:he_h_cx_rates(B2,nonradiative)'},
]

KIDA = os.path.join(HERE, 'closed_subset_v2', 'kida_subset_closed_v2.txt')
THERMO = os.path.join(HERE, 'thermochemistry_0K.txt')
MECH = os.path.join(HERE, 'zahnle_HHeNOC_rxns.yaml')
MODULE = w.__file__
PUB_MODULE = pub.__file__
OUT = os.path.join(HERE, 'shared_rates.txt')
T_TABLE = (100.0, 300.0, 1000.0, 1500.0)
NOT_SPECIES = ('e-', 'Photon', 'M')
# KIDA name -> Photochem mechanism name (thermochemistry_0K.txt footer)
NAME_MAP = {'H2CCO': 'CH2CO', 'CCH': 'C2H'}


def _codex_species():
    """Elemental inventories and charges of the column's species, from
    codex_ion_kinetics/subset_species.py (read only)."""
    from . import subset_species
    return {k: (dict(v.elements), v.charge)
            for k, v in subset_species.SPECIES.items()}


def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def _side(text):
    return [NAME_MAP.get(x.strip(), x.strip()) for x in text.split(' + ')]


def read_kida(path=KIDA):
    """KIDA rows {line: dict} and estimate rows [dict] of the extraction,
    names mapped to the mechanism names."""
    rows, est = {}, []
    for i, L in enumerate(open(path), 1):
        m = re.match(r'^\s*(\d+) \| (.*?) -> (.*?)\s*\| (.*?) \|\s*(\d+) \|'
                     r'\s*(\d+)\s+(\d+) \| (\d) ', L)
        if m:
            n = int(m.group(1))
            if n in rows:
                raise ValueError('KIDA line %d twice in the extraction' % n)
            rows[n] = dict(reactants=_side(m.group(2)),
                           products=_side(m.group(3)),
                           abg=[float(x) for x in m.group(4).split()],
                           Tmin=float(m.group(6)), Tmax=float(m.group(7)),
                           formula=int(m.group(8)))
            continue
        if L.startswith('ESTIMATE_'):
            f = [x.strip() for x in L.split('|')]
            reac, prod = f[1].split(' -> ')
            est.append(dict(id='kida_subset:%s:file_line_%d' % (f[0], i),
                            reactants=_side(reac), products=_side(prod),
                            text=L.rstrip('\n')))
    return rows, est


def kida_value(row, T):
    """KIDA formula 3 (Kooij), 4 (ionpol1), 5 (ionpol2), the forms of
    codex_ion_kinetics/ion_reactions.py; for comparison only."""
    a, b, g = row['abg']
    if row['formula'] == 3:
        return a*(T/300.0)**b*math.exp(-g/T)
    if row['formula'] == 4:
        return a*b*(0.62 + 0.4767*g*math.sqrt(300.0/T))
    if row['formula'] == 5:
        return a*b*(1.0 + 0.0967*g*math.sqrt(300.0/T)
                    + g*g*300.0/(10.526*T))
    raise ValueError('KIDA formula %d' % row['formula'])


def mechanism_species(path=MECH):
    import yaml
    return [s['name'] for s in yaml.safe_load(open(path))['species']]


def thermo_species(path=THERMO):
    out = []
    for L in open(path):
        if not L.startswith('#') and len(L.split('|')) == 7:
            out.append(L.split('|')[0].strip())
    return out


def balanced(reac, prod, comp):
    def tot(side):
        el, q = Counter(), 0
        for s in side:
            if s in ('Photon', 'M'):
                continue
            e, c = comp[s]
            el.update(e)
            q += c
        return +el, q
    return tot(reac) == tot(prod)


def _key(reac, prod):
    """Reaction identity: reactants and products as multisets without the
    photon and the third body, and the reaction order (a third body M
    makes it order 3)."""
    strip = lambda side: tuple(sorted(x for x in side
                                      if x not in ('Photon', 'M')))
    order = len(strip(reac)) + (1 if 'M' in reac else 0)
    return strip(reac), strip(prod), order


def _check_replacements(wind_rows, kida, est):
    """The replacement rules shared by the generator and the reader."""
    bad = []
    ids = [r['id'] for r in wind_rows]
    for d in sorted(set(i for i in ids if ids.count(i) > 1)):
        bad.append('duplicate wind id %s' % d)
    by_line = {}
    for r in wind_rows:
        for n in r['replaces']:
            if n not in kida:
                bad.append('%s: replaced KIDA line %d not in the pinned '
                           'extraction' % (r['id'], n))
                continue
            if Counter(kida[n]['reactants']) != Counter(
                    x for x in r['reactants'] if x != 'M'):
                bad.append('%s: reactants differ from KIDA line %d'
                           % (r['id'], n))
            by_line.setdefault(n, []).append(r)
    for n, rs in by_line.items():
        if len(set(tuple(sorted(r['reactants'])) for r in rs)) > 1:
            bad.append('KIDA line %d replaced by rows of different '
                       'reactants' % n)
    wind_keys = {}
    for r in wind_rows:
        k = _key(r['reactants'], r['products'])
        if k in wind_keys and {wind_keys[k], r['id']} not in \
                SAME_REACTION_PROCESSES:
            bad.append('%s and %s are the same reaction' % (wind_keys[k],
                                                            r['id']))
        wind_keys[k] = r['id']
    for n, k in kida.items():
        key = _key(k['reactants'], k['products'])
        if key in wind_keys and n not in by_line:
            bad.append('KIDA line %d stays active with the same reaction as '
                       '%s' % (n, wind_keys[key]))
    for e in est:
        key = _key(e['reactants'], e['products'])
        if key in wind_keys:
            bad.append('%s duplicates %s' % (e['id'], wind_keys[key]))
    return by_line, bad


def check_rows(kida, est):
    """Generator checks; refuse (ValueError) on any failure."""
    mech = set(mechanism_species())
    thermo = set(thermo_species())
    comp = _codex_species()
    lines, bad = [], []
    for r in ALL_ROWS:
        rid = r['id']
        if 'path' in r and r['quote'] not in open(r['path']).read():
            bad.append('%s: quoted reaction text not in %s' % (rid, r['path']))
        sp = set(r['reactants'] + r['products']) - set(NOT_SPECIES)
        missing = [s for s in sp if s not in comp]
        if missing:
            bad.append('%s: no composition for %s' % (rid, missing))
            continue
        if not balanced(r['reactants'], r['products'], comp):
            bad.append('%s: atoms or charge not balanced' % rid)
        for s in sp:
            if s not in thermo:
                bad.append('%s: %s not in thermochemistry_0K.txt' % (rid, s))
            if comp[s][1] == 0 and s not in mech:
                bad.append('%s: neutral %s not in the Photochem mechanism'
                           % (rid, s))
        lines.append('%-52s balance ok; species ok' % rid)
    _, bad2 = _check_replacements(ALL_ROWS, kida, est)
    bad += bad2
    if bad:
        raise ValueError('wind-rate checks failed:\n  ' + '\n  '.join(bad))
    lines.append('replacement rules ok: every replaced line present with '
                 'the same reactants; no active KIDA or estimate row '
                 'duplicates a wind row')
    return lines


# ---- the binding reader ---------------------------------------------------

def read_shared(path, expected_sha256):
    """Rows of shared_rates.txt, bound to its digest and to the source
    digests its header records."""
    raw = open(path, 'rb').read()
    if hashlib.sha256(raw).hexdigest() != expected_sha256:
        raise ValueError('shared_rates.txt does not have the pinned digest')
    rows, sources = [], {}
    for L in raw.decode().splitlines():
        m = re.match(r'^# source sha256 ([0-9a-f]{64})  (\S+)$', L)
        if m:
            sources[os.path.normpath(os.path.join(MODULE_DIR, m.group(2)))] = m.group(1)
            continue
        if not L.startswith(PREFIXES):
            continue
        f = [x.strip() for x in L.split('|')]
        if len(f) != 10:
            raise ValueError('malformed rate row: %s' % L)
        reac, prod = f[1].split(' -> ')
        rows.append(dict(id=f[0], reactants=reac.split(' + '),
                         products=prod.split(' + '), order=int(f[2]),
                         units=f[3], function=f[4], source=f[5],
                         range_K=f[6], policy=f[7],
                         replaces=[int(x) for x in f[8].split(',')
                                   if x != 'none']))
    for p, h in sources.items():
        if sha(os.path.join(MODULE_DIR, p)) != h:
            raise ValueError('source %s changed since shared_rates.txt was '
                             'written; regenerate it' % p)
    if not sources:
        raise ValueError('shared_rates.txt records no source digests')
    for r in rows:
        if r['id'] not in EVAL:
            raise ValueError('%s has no rate function' % r['id'])
        e = EVAL[r['id']].BY_ID[r['id']]
        if (r['order'], r['units'], r['policy']) != (e['order'], e['units'],
                                                     e.get('policy', 'wind value')):
            raise ValueError('%s: order/units/range policy differ from the '
                             'evaluator' % r['id'])
        if Counter(r['reactants']) != Counter(e['reactants']) or \
                Counter(r['products']) != Counter(e['products']):
            raise ValueError('%s: reaction differs from the evaluator'
                             % r['id'])
    return rows, sources


def combined_reaction_set(expected_kida_sha256, expected_shared_sha256,
                          kida_path=KIDA, shared_path=OUT):
    """dict(active=[rows to execute], replaced=[inactive KIDA rows with the
    wind ids replacing them], active_sha256, kida_sha256, shared_sha256).
    Active rows: source 'kida' (id kida2024:L<line>), 'estimate' (the
    ESTIMATE rows of the closed v2 extraction, kept), 'wind' (rate from
    wind_molecular_rates.rate_coefficient(id, T)) and 'lit' (published
    non-wind rates, published_ion_rates.rate_coefficient(id, T))."""
    if sha(kida_path) != expected_kida_sha256:
        raise ValueError('KIDA extraction does not have the pinned digest')
    kida, est = read_kida(kida_path)
    shared, _ = read_shared(shared_path, expected_shared_sha256)
    by_line, bad = _check_replacements(shared, kida, est)
    if bad:
        raise ValueError('replacement set refused:\n  ' + '\n  '.join(bad))
    active, replaced = [], []
    for n, k in kida.items():
        row = dict(k, id='kida2024:L%d' % n, source='kida', order=2,
                   units='cm^3 s^-1')
        if n in by_line:
            row['replaced_by'] = [r['id'] for r in by_line[n]]
            replaced.append(row)
        else:
            active.append(row)
    for e in est:
        active.append(dict(e, source='estimate', order=2, units='cm^3 s^-1'))
    for s in shared:
        active.append(dict(s, source=s['id'].split(':')[0]))
    ids = [r['id'] for r in active]
    if len(ids) != len(set(ids)):
        raise ValueError('duplicate ids in the active set')
    comp = _codex_species()
    for r in active:
        for s in r['reactants'] + r['products']:
            if s not in NOT_SPECIES and s not in comp:
                raise ValueError('%s: species %s unknown' % (r['id'], s))
        if not balanced(r['reactants'], r['products'], comp):
            raise ValueError('%s: atoms or charge not balanced' % r['id'])
    canon = '\n'.join('%s|%s|%s|%d|%s' % (
        r['id'], ' + '.join(sorted(r['reactants'])),
        ' + '.join(sorted(r['products'])), r['order'], r['units'])
        for r in sorted(active, key=lambda r: r['id']))
    inactive_canon = '\n'.join('%s|%s|%s|%d|%s|%s' % (
        r['id'], ' + '.join(sorted(r['reactants'])),
        ' + '.join(sorted(r['products'])), r['order'], r['units'],
        ','.join(sorted(r['replaced_by'])))
        for r in sorted(replaced, key=lambda r: r['id']))
    return dict(active=active, replaced=replaced,
                inactive_sha256=hashlib.sha256(inactive_canon.encode()).hexdigest(),
                active_sha256=hashlib.sha256(canon.encode()).hexdigest(),
                kida_sha256=expected_kida_sha256,
                shared_sha256=expected_shared_sha256)


