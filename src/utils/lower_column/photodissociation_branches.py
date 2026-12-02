"""F3 channels of the column's absorbers for the photons the column itself
emits (DESIGN rev8 B3a, F3): photoionisation, photodissociation split
into the quantum-yield branches of the Photochem data 0.3.4 cross-section
files ('photodissociation-qy' groups), and unassigned absorption.

Product energies at the 0 K reference: ATcT v1.228 (the adopted
thermochemistry_0K.txt merged with closed_subset_v2/
thermochemistry_0K_additions.txt, data_tables.enthalpies_of_formation_0K),
and for the electronically excited products of
the branches the ATcT state rows read here from the same ATcT main table
by their ATcT identifiers:
  O1D   O (g, singlet)   17778-80-2*2
  1CH2  CH2 (g, singlet) 2465-56-7*2
  N2D   N (g, doublet)   17778-88-0*2 (the lowest doublet, 2D: 229.976
        kJ/mol = 2.3835 eV above the quartet ground state)
(Both tables are pinned by their digests and are not edited.)
A product without a 0 K enthalpy refuses when its branch is used.

Energy of one photodissociation in branch b at photon energy E:
  E = dH0_b (chemical, through the neutral tendencies) + excess,
  excess = E - dH0_b: the energy of product internal excitation and
  fragment motion, whose partition is not decided (DESIGN rev8 B3): a
  named ledger term, never heat.
"""

from pathlib import Path
import html
import os
import re

import numpy as np

from . import data_tables as dt

ATCT_HTML = str(Path(__file__).resolve().parent / 'data/references/ATcT_1.228/atct_v1.228_main_table.html')
EXCITED_PRODUCT_IDS = {'O1D': '17778-80-2*2', '1CH2': '2465-56-7*2',
                       'N2D': '17778-88-0*2'}
STATE_ELEMENTS = {'O1D': {'O': 1}, '1CH2': {'C': 1, 'H': 2},
                  'N2D': {'N': 1}}


def atct_0K_by_id(ident, path=ATCT_HTML):
    """dfH(0 K) [eV] of the ATcT row with this identifier."""
    t = open(path).read()
    for r in re.findall(r'<tr[^>]*>(.*?)</tr>', t, re.S):
        if ident not in r:
            continue
        c = {k.replace('bkg', ''): re.sub(r'\s+', ' ', html.unescape(
            re.sub(r'<[^>]+>', '', v))).strip()
            for k, v in re.findall(r'<td[^>]*class="?(\w+)"?[^>]*>(.*?)</td>',
                                   r, re.S)}
        ids = [v for v in c.values() if v == ident]
        if ids and 'DHf0' in c:
            return float(c['DHf0'])/dt.KJMOL_PER_EV
    raise KeyError('ATcT identifier %s not found' % ident)


_H0 = None


def enthalpies_0K():
    """The adopted 0 K table plus the excited branch products [eV], under
    both the KIDA and the Photochem mechanism names."""
    global _H0
    if _H0 is None:
        h = dt.enthalpies_of_formation_0K()
        # a species under its KIDA and its mechanism name, and an excited
        # product with its own row: the values must agree (the rows give
        # 6 decimals of an eV: 5e-7 eV)
        for k, v in dt.kida_to_mechanism_names().items():
            if k in h:
                if v in h and abs(h[v] - h[k]) > 5e-7:
                    raise ValueError('0 K enthalpy of %s (%r) differs from'
                                     ' that of %s (%r)' % (v, h[v], k, h[k]))
                h.setdefault(v, h[k])
        for name, ident in EXCITED_PRODUCT_IDS.items():
            v = atct_0K_by_id(ident)
            if name in h and abs(h[name] - v) > 5e-7:
                raise ValueError('0 K enthalpy of %s: row %r, ATcT %s %r'
                                 % (name, h[name], ident, v))
            h.setdefault(name, v)
        _H0 = h
    return dict(_H0)


def elements(name):
    """{element: count} of a neutral or singly charged species name."""
    if name in STATE_ELEMENTS:
        return dict(STATE_ELEMENTS[name])
    core = name.rstrip('+-')
    if core == 'e':
        return {}
    out = {}
    for el, cnt in re.findall(r'(He|[A-Z][a-z]?)(\d*)', core):
        out[el] = out.get(el, 0) + (int(cnt) if cnt else 1)
    if ''.join(re.findall(r'(?:He|[A-Z][a-z]?)\d*', core)) != core:
        raise KeyError('cannot parse the formula of %s' % name)
    return out


def f3_tables(species, data_dir):
    """dict(wl, absorption, ionisation, dissociation, branches={name:
    (products tuple, wl, qy)}) of Photochem's cross-section file, or
    None when the species has no file."""
    import h5py
    path = os.path.join(data_dir, 'xsections', species + '.h5')
    if not os.path.exists(path):
        return None
    with h5py.File(path, 'r') as h:
        wl = np.array(h['wavelengths'], dtype=float)
        out = dict(wl=wl,
                   absorption=np.array(h['photoabsorption'], dtype=float),
                   ionisation=np.array(h['photoionisation'], dtype=float)
                   if 'photoionisation' in h else np.zeros_like(wl),
                   dissociation=np.array(h['photodissociation'], dtype=float)
                   if 'photodissociation' in h else np.zeros_like(wl),
                   branches={})
        if 'photodissociation-qy' in h:
            g = h['photodissociation-qy']
            qwl = np.array(g['wavelengths'], dtype=float)
            for k in g.keys():
                if k == 'wavelengths':
                    continue
                lhs, rhs = k.split('=>')
                prods = tuple(x.strip() for x in rhs.split(' + '))
                out['branches'][k] = (prods, qwl,
                                      np.array(g[k], dtype=float))
    out['species'] = species
    return out


def _interp(wl, y, lam):
    return float(np.interp(lam, wl, y, left=0.0, right=0.0))


def channel_split(tab, E_eV):
    """Cross sections [cm^2] at photon energy E: dict(absorption,
    ionisation, dissociation, branches={name: (products, sigma)},
    unassigned)."""
    lam = dt.HC_EV_NM/E_eV
    a = _interp(tab['wl'], tab['absorption'], lam)
    i = _interp(tab['wl'], tab['ionisation'], lam)
    d = _interp(tab['wl'], tab['dissociation'], lam)
    br = {}
    qsum = 0.0
    for k, (prods, qwl, qy) in tab['branches'].items():
        q = float(np.interp(lam, qwl, qy, left=qy[0], right=qy[-1]))
        if q > 0.0 and d > 0.0:
            br[k] = (prods, d*q)
            qsum += q
    if d > 0.0 and not tab['branches']:
        assigned_d = 0.0
    else:
        assigned_d = d*min(qsum, 1.0)
        if qsum > 1.0:
            br = {k: (p, s/qsum) for k, (p, s) in br.items()}
    over = i + assigned_d - a
    if over > 0.0:
        # the channel tables exceed the absorption (interpolation between
        # their grids): the channels are scaled to the absorption so that
        # one absorbed photon makes one event; the excess is returned
        f = a/(i + assigned_d)
        i *= f
        br = {k: (p, s*f) for k, (p, s) in br.items()}
        assigned_d *= f
    return dict(absorption=a, ionisation=i, dissociation=d, branches=br,
                unassigned=max(a - i - assigned_d, 0.0),
                overassigned=max(over, 0.0))


def branch_energy(species, products, h0=None):
    """dH0 [eV] of species -> products at 0 K."""
    h = h0 if h0 is not None else enthalpies_0K()
    missing = [s for s in (species,) + tuple(products) if s not in h]
    if missing:
        raise KeyError('no 0 K enthalpy for %s' % missing)
    return sum(h[p] for p in products) - h[species]
