"""Data of the He+ chain (model B, DESIGN rev8), read from the files of
the installed data/ and data/references/ directories, each
value with its source.  Nothing here is a default: a missing species or
level raises KeyError, which the callers turn into a refusal.
"""
import csv
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'data')
REF = os.path.join(DATA, 'references')

K_B_EV = 8.617333262e-5          # eV/K (CODATA 2018)
HC_EV_NM = 1239.841984           # eV nm (CODATA 2018)
EV_ERG = 1.602176634e-12         # erg/eV
KJMOL_PER_EV = 96.48533212       # kJ/mol per eV (CODATA 2018)


THERMO_0K = os.path.join(DATA, 'thermochemistry_0K.txt')
# the additions merged with the adopted table, each bound to its digest:
# the closed KIDA extraction v2 (2026-11-18), and the mechanism gases
# without a row (v2: 12 rows, v3: 34 rows, 2026-11-19; with them every
# gas of the neutral mechanism has a 0 K row); all ATcT v1.228
THERMO_0K_ADDITIONS = (
    os.path.join(DATA, 'closed_subset_v2', 'thermochemistry_0K_additions.txt'),
    os.path.join(DATA, 'thermochemistry_additions_v2',
                 'thermochemistry_0K_additions_v2.txt'),
    os.path.join(DATA, 'thermochemistry_additions_v3',
                 'thermochemistry_0K_additions_v3.txt'))
THERMO_0K_SHA256 = \
    'fc1695cb31a7a09587b2d36d4b9fabd5e0413bf4d7c0598207567a028d0df2bd'
THERMO_0K_ADDITIONS_SHA256 = (
    '46579f4f0f8be92aa7e2600aa91b34a8d86c66ef0fbed1033823c02eab61ff32',
    '5da16064d4be8bc44f039d81f4ff20d7417efd29601733a4d946a4d13d4e966c',
    '78755ff8094b2d297c3558c8982567d2ed2bf98903c74b7e3cfae36e48ca0d76')


def read_bound_bytes(path, expected_sha256, what='data file'):
    """The bytes of a digest-bound file, read once and hashed; the caller
    parses these same bytes."""
    import hashlib
    with open(path, 'rb') as f:
        raw = f.read()
    got = hashlib.sha256(raw).hexdigest()
    if got != expected_sha256:
        raise ValueError('%s %s has digest %s, not the pinned %s'
                         % (what, path, got, expected_sha256))
    return raw


def _thermo_rows(path, text=None):
    """{species: (row fields)} of an ATcT 0 K table (7 fields; the JANAF
    cross-check rows of thermochemistry_0K.txt have 6 and are skipped);
    parsed from `text` when given (the bound bytes)."""
    rows = {}
    lines = open(path).read().splitlines() if text is None else \
        text.splitlines()
    for line in lines:
        if line.startswith('#') or '|' not in line:
            continue
        f = tuple(x.strip() for x in line.split('|'))
        if len(f) != 7:
            continue
        if f[0] in rows:
            raise ValueError('%s twice in %s' % (f[0], path))
        rows[f[0]] = f
    return rows


def _merged_thermo_rows(path, additions, expected_sha256,
                        expected_additions_sha256):
    """{species: row fields} of the adopted 0 K table merged by species with
    the additions (one path or a sequence, with one digest or a sequence of
    the same length), every file bound to its digest, the rows present in
    more than one file required identical."""
    if isinstance(additions, str):
        additions = (additions,)
        expected_additions_sha256 = (expected_additions_sha256,)
    if len(additions) != len(expected_additions_sha256):
        raise ValueError('one digest for each additions file')
    text = read_bound_bytes(path, expected_sha256,
                            '0 K enthalpy table').decode()
    rows = _thermo_rows(path, text)
    origin = dict.fromkeys(rows, path)
    for add, sha in zip(additions, expected_additions_sha256):
        text_add = read_bound_bytes(add, sha, '0 K enthalpy table').decode()
        for s, f in _thermo_rows(add, text_add).items():
            if s in rows and rows[s] != f:
                raise ValueError('0 K enthalpy of %s differs between %s and'
                                 ' %s' % (s, origin[s], add))
            rows[s] = f
            origin.setdefault(s, add)
    return rows


def atct_formulas_0K(path=THERMO_0K, additions=THERMO_0K_ADDITIONS,
                     expected_sha256=THERMO_0K_SHA256,
                     expected_additions_sha256=THERMO_0K_ADDITIONS_SHA256):
    """{species (KIDA name): ATcT formula} of the same merged table, e.g.
    'HCCH (g)', '[CO]+ (g)'; the charge of a species is the sign that ends
    its formula before ' (g)'."""
    return {s: f[1] for s, f in _merged_thermo_rows(
        path, additions, expected_sha256, expected_additions_sha256).items()}


def enthalpies_of_formation_0K(path=THERMO_0K, additions=THERMO_0K_ADDITIONS,
                               expected_sha256=THERMO_0K_SHA256,
                               expected_additions_sha256=(
                                   THERMO_0K_ADDITIONS_SHA256)):
    """{species (KIDA or mechanism name): dfH(0 K) [eV]}: the adopted
    table thermochemistry_0K.txt (ATcT v1.228) merged by species with the
    additions THERMO_0K_ADDITIONS (closed-v2, v2, v3; same source and
    version).  Every file is bound to its digest; a species present in
    more than one must have identical rows (formula, ATcT id, values),
    else the read refuses.  HNC is in both tables as a reference
    enthalpy only: it is not a species of the reaction set (a KIDA product
    HNC is carried as HCN, column_ion_chain_heating.HNC_AS_HCN_REACTIONS).
    The free electron and the photon are 0 at 0 K."""
    rows = _merged_thermo_rows(path, additions, expected_sha256,
                               expected_additions_sha256)
    h = {'e-': 0.0, 'Photon': 0.0}
    for s, f in rows.items():
        h[s] = float(f[6])
    return h


# The Photochem mechanism of the column (the lower_atmosphere_profile.dat
# headers name zahnle_HHeNOC_rxns.yaml sha256 2335eb58...; the shared table
# data_collection/shared_rates.txt, bound by its own digest, records this
# file and digest as one of its sources).
MECHANISM = os.path.join(DATA, 'zahnle_HHeNOC_rxns.yaml')
MECHANISM_SHA256 = \
    '2335eb58fe430e3bcb76814ac9be0f73624f215ec5b360ab6ab56e60471766b8'


def mechanism_neutral_composition(path=MECHANISM,
                                  expected_sha256=MECHANISM_SHA256):
    """{species: {element: count}} of the gas species of the bound Photochem
    mechanism (its 'species' list; the condensed 'particles' excluded).
    Photochem species are neutral: the list has no charge field, every
    composition uses only the mechanism's atoms, and no name carries a
    charge sign (all checked, else the read refuses)."""
    import yaml
    d = yaml.safe_load(read_bound_bytes(path, expected_sha256, 'mechanism'))
    atoms = {a['name'] for a in d['atoms']}
    out = {}
    for sp in d['species']:
        name, comp = sp['name'], dict(sp['composition'])
        if set(sp) - {'name', 'composition', 'thermo', 'note'} or \
                '+' in name or '-' in name or not comp or \
                not set(comp) <= atoms or \
                any(type(n) is not int or n <= 0 for n in comp.values()):
            raise ValueError('mechanism species %s is not a neutral of the'
                             ' atoms %s' % (name, sorted(atoms)))
        if name in out:
            raise ValueError('%s twice in the mechanism' % name)
        out[name] = comp
    return out


# Data files read by the driver's modules, pinned (checked by
# check_pinned_files at every driver construction).  The EXHALE Fortran
# sources read by wind_molecular_rates / wind_helium_rates are bound by
# the shared table's source digests (column_reaction_set.load); the
# reaction extraction, the 0 K tables and the mechanism by their own
# readers above.
PINNED_FILES = {
    os.path.normpath(os.path.join(HERE, 'data/references/ATcT_1.228/atct_v1.228_main_table.html')): '0e41bca4d80cdfa1ef8e8dfbfc427172f1d194b0e507d164d26af6314c46dbbf',
    os.path.normpath(os.path.join(HERE, 'data/references/nist_asd/He_I_lines_500_21000A.csv')): '5cc1a820691b5c59fff195e28f7b916a826acb93f7a1201fe4cd857557a7ad80',
    os.path.join(DATA, 'penning_adopted.txt'): '418be0124a521dc2d867a183b5d7b4b2974ab01a0ff45e59d456eebe97661ad5',
    os.path.normpath(os.path.join(HERE, 'data/references/NORAD_HeI_Nahar2010/he1.px.ls.txt')): '8ee47074a6ad2af98ae7e21d4c7464f8b2c89d286c2f2c0163d8fef243ebd552',
    os.path.normpath(os.path.join(HERE, 'data/references/garcia_munoz_2025_network/SI_networkfile.txt')): '707a63cd35c1afb4a670de023399c8fe72d93fc265eea505627e4c8096b548f4',
}
def check_pinned_files(pinned=None):
    """Refuse when a pinned data file differs from its digest: the bytes
    are read and hashed at every call (no cache)."""
    for path, want in (PINNED_FILES if pinned is None else pinned).items():
        read_bound_bytes(path, want)


def kida_to_mechanism_names(path=THERMO_0K):
    """{KIDA name: Photochem mechanism name} where they differ."""
    for line in open(path):
        if line.startswith('# KIDA name -> Photochem mechanism name:'):
            pairs = line.split(':', 1)[1].split(',')
            return dict(tuple(x.strip() for x in p.split('->')) for p in pairs)
    return {}


# The (level, partner) pairs whose quenching products are not carried
# (products_dropped): He(2^3S, 2^1S, 2^1P) + C2H2 (C2H2+ outside the ion
# set; 2^3S Ueno et al. 1980, adopted; 2^1S, 2^1P ESTIMATE rows,
# penning_missing_partners/RATES.txt).  The accounting written and tested
# for all three: the adopted assumption is Penning ionization (f_ion = 1),
# He* + C2H2 -> He(ground) + C2H2+ + e, so the level returns to GROUND He
# (singlet-to-triplet conversion is an electron collision, a separate
# channel of the level calculation); the level's own excitation energy
# (E(2^3S), E(2^1S), E(2^1P)) is the named term dropped_quench, booked once
# (column_ion_chain_heating._level_channel), and the column summary keeps
# the events by level with that level's energy and loss.  The same
# accounting holds for the trace partners whose parent cation is not in
# the ion set (penning_trace_partners/RATES.txt): NO+, O2+, N2O+, C2H4+, C2H6+, CH3OH+, H2CO+, C3H6+, C3H4+
# (27 pairs below, each tested in tests/test_penning_trace_partners.py).
# Parent absence is not fragment absence: for 2^3S + O2 Bolden et al. 1970
# list O+ + O, and O+ is in the model, yet that branch is dropped too in
# this approximation (the event share of every dropped pair is reported,
# result 'dropped_quench').  Another pair needs its own product accounting
# before it is added here.
PRODUCTS_DROPPED_PAIRS = frozenset(
    {(lev, 'C2H2') for lev in ('2^3S', '2^1S', '2^1P')}
    | {(lev, p) for lev in ('2^3S', '2^1S', '2^1P')
       for p in ('O2', 'NO', 'N2O', 'C2H6', 'C2H4', 'CH3OH', 'C3H6', 'C3H4',
                 'H2CO')})


def check_penning_row(row):
    """products_dropped must be a bool and True only for an authorized
    (level, partner) pair (PRODUCTS_DROPPED_PAIRS); for a table read from
    the file and for one passed to the driver directly."""
    pd = row.get('products_dropped', False)
    if not isinstance(pd, (bool, np.bool_)):
        raise ValueError('products_dropped of %s + %s is %r, not a bool'
                         % (row.get('level'), row.get('partner'), pd))
    if pd and (row.get('level'), row.get('partner')) not in \
            PRODUCTS_DROPPED_PAIRS:
        raise ValueError('products_dropped is not authorized for %s + %s'
                         ' (only %s)' % (row.get('level'), row.get('partner'),
                                         sorted(PRODUCTS_DROPPED_PAIRS)))
    return bool(pd)


def penning_rate_table(path=os.path.join(DATA, 'penning_adopted.txt')):
    """[(level, partner, form, params, uncertainty, flag, line,
    products_dropped)] of penning_adopted.txt (the user-adopted values).
    flag: 'measured' or 'ESTIMATE', optionally ',products_dropped' (the
    products of the quenching are not carried: He(2^3S) + C2H2, C2H2+
    outside the ion set); any other flag token refuses."""
    rows = []
    for line in open(path):
        if line.startswith('#') or '|' not in line:
            continue
        f = [x.strip() for x in line.split('|')]
        tokens = [t.strip() for t in f[5].split(',')]
        if tokens[0] not in ('measured', 'ESTIMATE') or \
                set(tokens[1:]) - {'products_dropped'}:
            raise ValueError('Penning table flag %r' % f[5])
        rows.append(dict(level=f[0], partner=f[1], form=f[2],
                         params=[float(x) for x in f[3].split()],
                         uncertainty=f[4], flag=tokens[0], line=int(f[6]),
                         products_dropped='products_dropped' in tokens[1:]))
        check_penning_row(rows[-1])
    return rows


def penning_rate_coefficient(row, T):
    """k [cm^3/s] of one adopted row at gas temperature T [K]."""
    if row['form'] == 'CONST':
        return row['params'][0]
    if row['form'] == 'L74':
        dE, scale = row['params']
        Tc = min(max(float(T), 273.0), 900.0)
        return scale*1.9e-9*np.exp(-dE/0.057 - dE/(K_B_EV*Tc))
    raise ValueError('unknown Penning form %r' % row['form'])


# Source status of the L74 (temperature-law) rows of He(2^3S): what the
# temperature dependence rests on (Codex review of the trace partners,
# 2026-11-19).  O2 and CO2: measured over 300-900 K (Lindinger et al. 1974
# Table III(a)); NO, N2O, C2H6: normalization measurement-based, activation
# energy predicted (Table III(b)), the room-temperature constant is the
# named sensitivity case i_trace_room_temperature_constant.
L74_SOURCES = {
    'CO2': ('Lindinger et al. 1974, Table III(a), p. 2894', 'measured'),
    'O2': ('Lindinger et al. 1974, Table III(a), p. 2894', 'measured'),
    'NO': ('Lindinger et al. 1974, Table III(b) predicted dE; normalization'
           ' Ueno et al. 1980 / Schmeltekopf & Fehsenfeld 1970',
           'estimated (predicted activation energy)'),
    'N2O': ('Lindinger et al. 1974, Table III(b) predicted dE; normalization'
            ' Ueno et al. 1980 / Schmeltekopf & Fehsenfeld 1970',
            'estimated (predicted activation energy)'),
    'C2H6': ('Lindinger et al. 1974, Table III(b) predicted dE;'
             ' normalization Ueno et al. 1980 / Schmeltekopf & Fehsenfeld'
             ' 1970', 'estimated (predicted activation energy)'),
}


def penning_source_status(row, T):
    """Source applicability of a He(2^3S) temperature-law row (L74_SOURCES:
    CO2, O2, NO, N2O, C2H6), including the adopted L74 clamp, which starts
    below the measured 300 K edge; None for the other rows."""
    if row['level'] != '2^3S' or row['partner'] not in L74_SOURCES:
        return None
    if isinstance(T, (bool, np.bool_)) or not isinstance(T, (int, float, np.integer, np.floating)):
        raise ValueError('Invalid temperature for the %s triplet rate'
                         % row['partner'])
    T = float(T)
    if not np.isfinite(T) or T <= 0:
        raise ValueError('Invalid temperature for the %s triplet rate'
                         % row['partner'])
    source, tdep = L74_SOURCES[row['partner']]
    limits = (300.0, 900.0) if row['form'] == 'L74' else (300.0, 300.0)
    return dict(partner=row['partner'], source=source,
                temperature_dependence=tdep,
                measured_range_K=(300.0, 900.0) if tdep == 'measured'
                else (300.0, 300.0),
                selected_range_K=limits,
                temperature_K=T,
                evaluation_temperature_K=(min(max(T, 273.0), 900.0)
                                          if row['form'] == 'L74' else 300.0),
                status=('inside' if limits[0] <= T <= limits[1]
                        else 'outside stated range'),
                form=row['form'], parameters=tuple(row['params']))


# He I radiative data, NIST ASD export references/nist_asd/
# He_I_lines_500_21000A.csv (Ritz vacuum wavelength in Angstrom, Aki s^-1):
NIST_HE = os.path.join(REF, 'nist_asd', 'He_I_lines_500_21000A.csv')
HE_LINES = {   # name: (Ritz vacuum wavelength [A] as in the file)
    'He_2_1P_1_1S': '584.334366',     # 58.4 nm resonance line
    'He_2_3S_1_1S': '625.563117',     # M1 decay of 2^3S
    'He_2_1P_2_1S': '20586.90463',    # 2.06 um branch
}


def _clean(x):
    return x.replace('=', '').replace('"', '').strip('[]')


def helium_radiative_data(path=NIST_HE):
    """{line: dict(A [s^-1], E_upper [eV], E_lower [eV], wavelength_nm)}"""
    out = {}
    with open(path) as f:
        rd = csv.DictReader(f)
        for r in rd:
            wl = _clean(r['ritz_wl_vac(A)'])
            for name, w in HE_LINES.items():
                if wl == w:
                    out[name] = dict(A=float(_clean(r['Aki(s^-1)'])),
                                     E_upper=float(_clean(r['Ek(eV)'])),
                                     E_lower=float(_clean(r['Ei(eV)'])),
                                     wavelength_nm=float(w)/10.0)
    missing = set(HE_LINES) - set(out)
    if missing:
        raise KeyError('He I lines not found in %s: %s' % (path, missing))
    return out


# He(2^1S) two-photon decay: Drake 1986, Phys. Rev. A 34, 2871
# (references/Drake_1986PhysRevA_34_2871.pdf), Table V, length-gauge column
# dA/dy [s^-1] against y, the fraction of the 1s2s 1S - 1s2 1S energy
# carried by one photon (symmetric about 0.5); total rate 51.02 s^-1 (text
# under Table V).  Transcribed by hand; the OCR "133.S08" at y = 0.325 is
# 133.508 (velocity column 133.500).  y = 0 is the limit 0.
TWO_PHOTON_Y = np.array([0.0, 0.025, 0.05, 0.075, 0.1, 0.125, 0.15, 0.175,
                         0.2, 0.225, 0.25, 0.275, 0.3, 0.325, 0.35, 0.375,
                         0.4, 0.425, 0.45, 0.475, 0.5])
TWO_PHOTON_DADY = np.array([0.0, 7.736, 25.158, 43.302, 59.693, 73.920,
                            86.112, 96.523, 105.407, 112.986, 119.447,
                            124.942, 129.596, 133.508, 136.760, 139.416,
                            141.525, 143.128, 144.253, 144.921, 145.142])
TWO_PHOTON_TOTAL = 51.02     # s^-1, Drake 1986


def two_photon_spectrum(nbins=40):
    """(photon energy fractions y [bin centres], photons per decay in each
    bin) over 0 < y < 1, from Table V mirrored about 0.5; sums to 2."""
    y = np.r_[TWO_PHOTON_Y, 1.0 - TWO_PHOTON_Y[-2::-1]]
    d = np.r_[TWO_PHOTON_DADY, TWO_PHOTON_DADY[-2::-1]]
    edges = np.linspace(0.0, 1.0, nbins + 1)
    fine = np.linspace(0.0, 1.0, 4001)
    dfine = np.interp(fine, y, d)
    cum = np.concatenate([[0.0], np.cumsum(0.5*(dfine[1:] + dfine[:-1])
                                           * np.diff(fine))])
    per_bin = np.diff(np.interp(edges, fine, cum))/TWO_PHOTON_TOTAL
    return 0.5*(edges[1:] + edges[:-1]), per_bin


def photoabsorption_tables(species, data_dir):
    """{channel: (wavelength nm, cross section cm^2)} of Photochem's table
    for a species (photoabsorption, photoionisation, photodissociation, the
    F3 channels); None when the species has no table."""
    import h5py
    path = os.path.join(data_dir, 'xsections', species + '.h5')
    if not os.path.exists(path):
        return None
    out = {}
    with h5py.File(path, 'r') as h:
        wl = np.array(h['wavelengths'], dtype=float)
        for k in ('photoabsorption', 'photoionisation', 'photodissociation'):
            if k in h:
                out[k] = (wl, np.array(h[k], dtype=float))
    return out
