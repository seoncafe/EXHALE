#!/usr/bin/env python3
"""Photoionization cross sections of neutral atoms, every shell, from
Verner's analytic fits, and the photoabsorption of a molecule in the
independent-atom approximation.

Fits: Verner, Ferland, Korista & Yakovlev 1996, ApJ 465, 487 (outer shells
of the Opacity Project elements) and Verner & Yakovlev 1995, A&AS 109, 125
(inner shells), evaluated exactly as the authors' routine phfit2.f
(version 2, 1996) does; the parameters are parsed from that file
(references/verner_photo/phfit2.f, the author's distribution, the same file
src/utils/metal_photoion_table.py reads for cross_sec.f90).  One shell per
call of `shell_cross_section`; the photoabsorption of the neutral atom is
the sum over its occupied shells.

Independent-atom approximation: a molecule's photoabsorption cross section
is the sum of the atomic cross sections of its atoms.  It holds where the
photon energy lies well above the valence (molecular-orbital) structure and
away from the near-edge structure of an inner-shell threshold; there the
cross section is atomic to the accuracy the comparison with Photochem's
CH4 table states (MEASURED, 0.3.4 table over 5.7-20 nm: independent-atom /
table 0.80-1.22, ratio of the band integrals 1.06; 0.82 at the table's
5.7 nm start).  Within NEAR_EDGE_EV of photochem_to_lower_profile.py (30
eV) above an inner-shell threshold (C 1s 291 eV, N 1s 404.8 eV, O 1s
538.0 eV in these fits) the molecular near-edge resonances are not
represented: the adapter records the absorbed energy in that range.
The adapter uses it only where Photochem's table does not reach (CH4 below
5.7 nm; the free atoms N and O between their table's end and their
ionization threshold), never in place of a table.
"""
import os
import re

import numpy as np

L_SHELL = (0, 0, 1, 0, 1, 2, 0)                    # 1s 2s 2p 3s 3p 3d 4s
NINN = (0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 3, 3, 3, 3, 3, 3, 3, 3,
        5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5)
NTOT = (1, 1, 2, 2, 3, 3, 3, 3, 3, 3, 4, 4, 5, 5, 5, 5, 5, 5,
        6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 7, 7)
SHELL_NAME = ('1s', '2s', '2p', '3s', '3p', '3d', '4s')
ATOMIC_NUMBER = dict(H=1, He=2, C=6, N=7, O=8)
MB = 1.0e-18                                        # cm^2 per Mb
HC_EV_NM = 1239.841984
# Atoms of the column's absorbers (the formula of each Photochem species;
# a free atom is its own single atom).
MOLECULE_ATOMS = dict(H2=dict(H=2), CH4=dict(C=1, H=4), NH3=dict(N=1, H=3),
                      H2O=dict(O=1, H=2), CO=dict(C=1, O=1),
                      CO2=dict(C=1, O=2), N2=dict(N=2), HCN=dict(H=1, C=1, N=1),
                      C2H2=dict(C=2, H=2), CH3OH=dict(C=1, H=4, O=1),
                      C2H4=dict(C=2, H=4), H=dict(H=1), He=dict(He=1),
                      C=dict(C=1), N=dict(N=1), O=dict(O=1))

_PH1 = {}
_PH2 = {}


def _reference_file():
    """The adopted Verner parameter file, installed with the column data."""
    return os.path.join(os.path.dirname(__file__), 'lower_column', 'data', 'phfit2.f')


def _load():
    if _PH1:
        return
    path = _reference_file()
    stmt = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line[:1] in ('*', 'c', 'C') or not line.strip():
                continue
            if len(line) > 5 and line[5] not in (' ', '\t') and stmt:
                stmt[-1] += line[6:]
            else:
                stmt.append(line)
    for s in stmt:
        m = re.match(r'\s*DATA\s*\(PH1\(I,\s*(\d+),\s*(\d+),\s*(\d+)\),I=1,6\)'
                     r'\s*/(.*)/', s.strip())
        if m:
            _PH1[tuple(int(m.group(k)) for k in (1, 2, 3))] = \
                [float(v) for v in m.group(4).split(',')]
            continue
        m = re.match(r'\s*DATA\s*\(PH2\(I,\s*(\d+),\s*(\d+)\),I=1,7\)'
                     r'\s*/(.*)/', s.strip())
        if m:
            _PH2[(int(m.group(1)), int(m.group(2)))] = \
                [float(v) for v in m.group(3).split(',')]
    if not _PH1 or not _PH2:
        raise SystemExit('REFUSED: no PH1/PH2 data in %s' % path)


def shell_threshold(nz, ne, shell):
    """Threshold [eV] of a shell (phfit2 PH1 field 1)."""
    _load()
    return _PH1[(nz, ne, shell)][0]


def shell_cross_section(nz, ne, shell, E):
    """phfit2(nz, ne, is, e) [cm^2] for photon energies E [eV] (array)."""
    _load()
    E = np.asarray(E, dtype=float)
    s = np.zeros_like(E)
    nout = NTOT[ne - 1]
    if nz == ne and nz > 18:
        nout = 7
    if nz == ne + 1 and nz in (20, 21, 22, 25, 26):
        nout = 7
    if shell > nout or (nz, ne, shell) not in _PH1:
        return s
    p = _PH1[(nz, ne, shell)]
    on = E >= p[0]
    nint = NINN[ne - 1]
    if nz in (15, 17, 19) or (nz > 20 and nz != 26):
        einn = 0.0
    elif ne < 3:
        einn = 1.0e30
    else:
        einn = _PH1[(nz, ne, nint)][0]
    if shell < nout and shell > nint:
        on &= E >= einn
    use1 = (shell <= nint) | (E >= einn)
    # 1995 form
    p1 = -p[4]
    y = E/p[1]
    q = -0.5*p1 - L_SHELL[shell - 1] - 5.5
    a = p[2]*((y - 1.0)**2 + p[5]**2)
    b = np.sqrt(y/p[3]) + 1.0
    s1 = a*y**q*b**p1
    # 1996 form
    if (nz, ne) in _PH2:
        r = _PH2[(nz, ne)]
        p1b = -r[3]
        qb = -0.5*p1b - 5.5
        x = E/r[0] - r[5]
        zz = np.sqrt(x*x + r[6]**2)
        ab = r[1]*((x - 1.0)**2 + r[4]**2)
        bb = 1.0 + np.sqrt(zz/r[2])
        s2 = ab*zz**qb*bb**p1b
    else:
        s2 = s1
    s = np.where(on, np.where(use1, s1, s2), 0.0)
    return s*MB


def shell_thresholds(atoms):
    """Thresholds [eV] of every occupied shell of the atoms (keys)."""
    _load()
    out = []
    for atom in atoms:
        nz = ATOMIC_NUMBER.get(atom)
        if nz is None:
            continue
        for sh in range(1, 8):
            p = _PH1.get((nz, nz, sh))
            if p is not None and p[2] != 0.0:
                out.append(p[0])
    return out


def atom_shells(atom, E):
    """[(shell name, threshold [eV], cross section [cm^2] on E)] of a
    neutral atom, the shells that hold electrons in its ground state."""
    _load()
    nz = ATOMIC_NUMBER[atom]
    out = []
    for sh in range(1, 8):
        p = _PH1.get((nz, nz, sh))
        if p is None or p[2] == 0.0:            # no electrons in the shell
            continue
        sig = shell_cross_section(nz, nz, sh, E)
        out.append(('%s %s' % (atom, SHELL_NAME[sh - 1]),
                    shell_threshold(nz, nz, sh), sig))
    return out


def molecule_shells(species, E, atoms=None):
    """[(label, threshold [eV], cross section [cm^2])] of a molecule in the
    independent-atom approximation: every shell of every atom, each counted
    as many times as the atom occurs; `atoms` {element: count} gives the
    formula (default MOLECULE_ATOMS); None for a species without a formula
    or with an atom outside ATOMIC_NUMBER."""
    _load()
    atoms = MOLECULE_ATOMS.get(species) if atoms is None else atoms
    if not atoms or any(a not in ATOMIC_NUMBER for a in atoms):
        return None
    out = []
    for atom, k in sorted(atoms.items()):
        for label, th, sig in atom_shells(atom, E):
            out.append((label, th, k*sig))
    return out
