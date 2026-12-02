"""Write docs/jfnk_march_comparison_6d.ipynb: the JFNK-route k=0 wind and the
last marching state of the section 6(d) LHS 1140 b He/H 1000 validation.

Run from EXHALE_v1.30/docs:  python3 make_jfnk_march_comparison_notebook.py
"""
import nbformat as nbf

cells = []
md = lambda s: cells.append(nbf.v4.new_markdown_cell(s))
code = lambda s: cells.append(nbf.v4.new_code_cell(s))

md("""# JFNK and marching winds on the same thermally coupled lower column

LHS 1140 b, deep He/H = 1000, EXHALE v1.30 installed path, closure iteration k = 0.

Both cases consume the same published lower column (thermal fingerprint `34b55e14`):

* **JFNK route**: stationary Newton solve, `info = 0`, certified on all cells.
* **Marching route**: time-explicit march stopped at the budget of 8 flow-crossing
  times (8.005 tau, 364 chunks); verdict NOT ACCEPTED, the band of T and rho in the last
  three crossing times exceeds 0.004 dex near the base (r < 1.23 R_p).

The notebook overlays the two wind states, shows their differences, the spread of the
marching state over its last three crossing times, and the resolved mass fluxes.""")

code("""%matplotlib inline
import os, sys, glob, re
import numpy as np
import matplotlib.pyplot as plt

ROOT = os.path.abspath('..')                      # EXHALE_v1.30
sys.path.insert(0, os.path.join(ROOT, 'examples'))
import exhale_io as io

RUN = os.path.join(ROOT, 'scratch_wind_face_coupling_20261117', 'run_6d_v130_20261121')
JFNK = os.path.join(RUN, 'jfnk', 'k00', 'output')
MARCH = os.path.join(RUN, 'march', 'k00', 'march_run')
LAST = os.path.join(MARCH, 'snapshots', 'c0364')   # final committed chunk
for p in (JFNK, LAST):
    assert os.path.isfile(os.path.join(p, 'Hydro_ioniz.txt')), p
plt.rcParams.update({'figure.dpi': 110, 'axes.grid': True, 'grid.alpha': 0.3})""")

md("## 1. Load the two final states")
code("""hj = io.load_hydro(os.path.join(JFNK, 'Hydro_ioniz.txt'))
hm = io.load_hydro(os.path.join(LAST, 'Hydro_ioniz.txt'))
rj, ij = io.load_ions(os.path.join(JFNK, 'Ion_species.txt'))
rm, im = io.load_ions(os.path.join(LAST, 'Ion_species.txt'))
assert np.allclose(hj['r'], hm['r']), 'the two winds must share the radial grid'
r = hj['r']
print('cells', r.size, ' r =', r[0], '..', r[-1], 'R_p')
for name, path in (('JFNK', JFNK), ('march', LAST)):
    with open(os.path.join(path, 'Hydro_ioniz.txt')) as f:
        print(name, [l.strip() for l in f if l.startswith('# coupling')][0])""")

md("## 2. Resolved mass fluxes (steady far-field window, `EXHALE_resolved.out`)")
code("""def resolved(path):
    out = {}
    with open(os.path.join(path, 'EXHALE_resolved.out')) as f:
        for line in f:
            w = line.split()
            if len(w) >= 2 and w[0].startswith('steady_') and w[0].endswith('_median'):
                out[w[0][7:-7]] = float(w[1])
    return out
fj, fm = resolved(JFNK), resolved(LAST)
print(f"{'quantity':10s} {'JFNK [g/s]':>14s} {'march [g/s]':>14s} {'march/JFNK-1':>13s}")
for k in ('F_H', 'F_He', 'Mdot'):
    print(f"{k:10s} {fj[k]:14.6e} {fm[k]:14.6e} {fm[k]/fj[k]-1:13.4%}")""")

md("""## 3. Profiles: T, mass density, velocity, Mach number

Mach number uses the isothermal-sound-speed proxy `sqrt(p/rho)`; it serves only to compare
the two states.""")
code("""mH = 1.6735575e-24
def mach(h):
    return np.abs(h['v']) / np.sqrt(h['p'] / (h['n'] * mH))
fig, ax = plt.subplots(2, 2, figsize=(11, 7), sharex=True)
for h, lab, ls in ((hj, 'JFNK', '-'), (hm, 'march (8.0 tau)', '--')):
    ax[0, 0].plot(r, h['T'], ls, label=lab)
    ax[0, 1].semilogy(r, h['n'], ls, label=lab)
    ax[1, 0].semilogy(r, np.abs(h['v']), ls, label=lab)
    ax[1, 1].semilogy(r, mach(h), ls, label=lab)
for a, yl in zip(ax.flat, ['T [K]', 'rho / m_H [cm$^{-3}$]', '|v| [cm/s]', 'Mach (isothermal proxy)']):
    a.set_ylabel(yl); a.set_xscale('log')
for a in ax[1]:
    a.set_xlabel('r [R_p]')
ax[0, 0].legend()
fig.tight_layout()""")

md("## 4. Differences, march minus JFNK")
code("""dlogT = np.log10(hm['T'] / hj['T'])
dlogn = np.log10(hm['n'] / hj['n'])
dv = (hm['v'] - hj['v']) / np.maximum(np.abs(hj['v']), 1e-30)
fig, ax = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
ax[0].plot(r, dlogT); ax[0].set_ylabel('dlog T [dex]')
ax[1].plot(r, dlogn); ax[1].set_ylabel('dlog rho [dex]')
ax[2].plot(r, dv);    ax[2].set_ylabel('dv / |v_JFNK|')
for a in ax[:2]:
    a.axhspan(-0.004, 0.004, color='green', alpha=0.12, label='acceptance band 0.004 dex')
ax[0].legend(); ax[2].set_xlabel('r [R_p]'); ax[2].set_xscale('log')
fig.tight_layout()
for name, d in (('dlog T', dlogT), ('dlog rho', dlogn), ('dv/|v|', dv)):
    k = np.argmax(np.abs(d))
    print(f"{name:8s} max |diff| = {abs(d[k]):.4e} at r = {r[k]:.5f} R_p")""")

md("""## 5. Spread of the marching state over its last three crossing times

Every fourth committed chunk inside the acceptance window (t >= 1.8165e6 s) is loaded;
the shaded envelope is its min..max, the JFNK state is overlaid.""")
code("""t_win = 1.816527e6
chunks = []
for d in sorted(glob.glob(os.path.join(MARCH, 'snapshots', 'c[0-9][0-9][0-9][0-9]'))):
    with open(os.path.join(d, 'Hydro_ioniz.txt')) as f:
        m = re.search(r't_phys=([0-9.Ee+-]+)', ''.join(l for l in f if l.startswith('#')))
    if m and float(m.group(1)) >= t_win:
        chunks.append(d)
chunks = chunks[::4] + ([chunks[-1]] if chunks and chunks[-1] not in chunks[::4] else [])
H = [io.load_hydro(os.path.join(d, 'Hydro_ioniz.txt')) for d in chunks]
print(len(chunks), 'march states in the window')
T = np.array([h['T'] for h in H]); N = np.array([h['n'] for h in H])
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
for a, arr, ref, yl in ((ax[0], T, hj['T'], 'T [K]'), (ax[1], N, hj['n'], 'rho / m_H [cm$^{-3}$]')):
    a.fill_between(r, arr.min(0), arr.max(0), alpha=0.35, label='march window min..max')
    a.plot(r, arr[-1], 'C0--', lw=1, label='march last')
    a.plot(r, ref, 'k-', lw=1, label='JFNK')
    a.set_xscale('log'); a.set_xlim(1.0, 1.3); a.set_xlabel('r [R_p]'); a.set_ylabel(yl)
ax[1].set_yscale('log'); ax[0].legend()
fig.tight_layout()
band_T = np.log10(T.max(0) / T.min(0)); band_n = np.log10(N.max(0) / N.min(0))
print(f"window band (sampled): T {band_T.max():.4e} dex, rho {band_n.max():.4e} dex")
print("JFNK inside the march envelope:",
      f"T {np.mean((hj['T'] >= T.min(0)) & (hj['T'] <= T.max(0))):.1%} of cells,",
      f"rho {np.mean((hj['n'] >= N.min(0)) & (hj['n'] <= N.max(0))):.1%} of cells")""")

md("## 6. Composition: H I, H2 and He ionization")
code("""def frac(ion, a, b):
    return ion[a] / (ion[a] + ion[b])
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
for ion, lab, ls in ((ij, 'JFNK', '-'), (im, 'march', '--')):
    ax[0].semilogy(r, ion['HI'], ls, label=lab)
    ax[1].semilogy(r, np.maximum(ion['H2'], 1e-30), ls, label=lab)
    ax[2].semilogy(r, frac(ion, 'HeII', 'HeI'), ls, label=lab)
for a, yl in zip(ax, ['HI', 'H2', 'HeII / (HeI + HeII)']):
    a.set_xscale('log'); a.set_xlabel('r [R_p]'); a.set_ylabel(yl)
ax[0].legend(); fig.tight_layout()""")

md("""## 7. Reading the comparison

* The JFNK state is a certified stationary solution; the march is a trajectory that has not
  reached the 1% band near the base within 8 crossing times.
* Compare section 4 with the green band: differences outside it near the base belong to the
  march's slow relaxation, differences in the flow region measure the agreement of the two
  routes on the same column.
* The resolved mass fluxes (section 2) are measured in the steady far-field window of each
  state.""")

nb = nbf.v4.new_notebook(cells=cells, metadata={'kernelspec': {
    'name': 'python3', 'display_name': 'Python 3', 'language': 'python'}})
nbf.write(nb, 'jfnk_march_comparison_6d.ipynb')
print('wrote jfnk_march_comparison_6d.ipynb')
