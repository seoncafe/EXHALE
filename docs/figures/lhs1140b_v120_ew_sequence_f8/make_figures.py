#!/usr/bin/env python3
"""Figures, tables and quoted values of docs/lhs1140b_v120_ew_sequence_f8.tex.

Reads only the retained packet
    LHS1140b/models/ew_sequence_f8_mocafe_20261204/
(state.json, journal.txt, the solved k01 states and reference/section210_*.txt),
the reference SED LHS1140b/sed/lhs1140_sed_gj1132_at_b.txt (for the s = 1 band
fluxes) and examples/exhale_io.py (the reader of EXHALE output files).

Writes into this directory:
    flux_vs_heh.pdf        F_EUV(100-911 A) and F_XUV(13.6 eV-1.24 keV) vs He/H, right axis s
    ew_f_mdot_vs_heh.pdf   window EW, kernel FWHM f and Mdot vs He/H
    profiles_T_v_rho.pdf   T, v, rho vs r of every accepted model
    species.pdf            number densities vs r of every accepted model
    table_models.tex, table_flags.tex, values.tex (macros quoted in the text)

Run from anywhere:  MPLBACKEND=Agg python3 make_figures.py
"""
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import cm, colors, ticker

HERE = Path(__file__).resolve().parent
V = HERE.parents[2]                       # EXHALE_v1.20
P = V / 'LHS1140b/models/ew_sequence_f8_mocafe_20261204'
SED = V / 'LHS1140b/sed/lhs1140_sed_gj1132_at_b.txt'
sys.path.insert(0, str(V / 'examples'))
import exhale_io as aio                   # noqa: E402

plt.rcParams.update({
    'text.usetex': True, 'font.family': 'serif', 'font.size': 10,
    'axes.linewidth': 0.8, 'xtick.direction': 'in', 'ytick.direction': 'in',
    'xtick.top': True, 'ytick.right': True, 'legend.frameon': False,
    'savefig.bbox': 'tight',
})
C_NEW = '#1f5fa8'      # this sequence
C_OLD = '#c0392b'      # section 210
C_REF = '0.45'         # observation, reference levels
R_NOMINAL_RJ = 0.157692     # 'Planet radius [R_J]' of the template input
HC_EV_A = 12398.419843320026


# ----------------------------------------------------------------------------- data
def read_table(path):
    rows, names = [], None
    for line in Path(path).read_text().splitlines():
        if line.startswith('#') or not line.strip():
            continue
        if names is None:
            names = line.split()
            continue
        rows.append(dict(zip(names, line.split())))
    return rows


state = json.loads((P / 'state.json').read_text())
acc = sorted(state['accepted'], key=lambda a: -a['heh'])
EW_OBS = state['observed_ew']
SIG = state['observed_sigma']
old = {float(r['heh']): r for r in read_table(P / 'reference/section210_models.txt')}
assert len(acc) == 31 and len(old) == 31
for a in acc:
    assert a['heh'] in old, a['heh']
    assert a['cert_reason'] == 'certified_all_cells'

heh = np.array([a['heh'] for a in acc])
s = np.array([a['scale'] for a in acc])
feuv = np.array([a['F_EUV_100_911'] for a in acc])
fxuv = np.array([a['F_XUV_13p6_1240eV'] for a in acc])
f_kms = np.array([a['fwhm_kms'] for a in acc])
ew = np.array([a['ew'] for a in acc])
ew0 = np.array([a['ew0'] for a in acc])
tcol = np.array([a['column_max_temperature_final_K'] for a in acc])
tcol_any = np.array([a['column_max_temperature_all_iterations_K'] for a in acc])
flag = np.array([a['column_above_validated_temperature_final'] for a in acc])
flag_any = np.array([a['column_above_validated_temperature_any_iteration'] for a in acc])
o_s = np.array([float(old[h]['scale']) for h in heh])
o_ew = np.array([float(old[h]['ew']) for h in heh])
o_feuv = np.array([float(old[h]['F_EUV_100_911']) for h in heh])
o_fxuv = np.array([float(old[h]['F_XUV_13p6_1240eV']) for h in heh])
o_f = np.array([float(old[h]['fwhm_kms']) for h in heh])
o_tcol = np.array([float(old[h]['column_max_temperature_K']) for h in heh])
o_bin = [old[h]['binary_sha256'][:8] for h in heh]

# s = 1 band fluxes of the reference SED, with the band rule of the driver
# (build_scaled_spectrum_text: trapezoid on the SED samples plus the
# interpolated band edges).  Both bands lie below 911.75 A, so F = s F(s = 1).
wl, fl = np.loadtxt(SED).T


def band(lo, hi):
    inside = (wl > lo) & (wl < hi)
    x = np.r_[lo, wl[inside], hi]
    return float(np.trapz(np.interp(x, wl, fl), x))


feuv1 = band(100.0, 911.0)
fxuv1 = band(HC_EV_A / 1240.0, HC_EV_A / 13.6)
lin_euv = np.max(np.abs(feuv / (s * feuv1) - 1))
lin_xuv = np.max(np.abs(fxuv / (s * fxuv1) - 1))

# solved states
models = []
for a in acc:
    d = Path(a['solved'])
    run = aio.load_run(str(d / 'output'), str(d / 'input.inp'), adv=False)
    r0 = run.inp['Rp_RJ'] * aio.RJ
    mdot_c = 4 * np.pi * run.n * aio.mu * run.v * (run.r * r0) ** 2
    win = run.r >= 2.0                       # the steady window of the code (r >= 2 R0)
    med = float(np.median(mdot_c[win]))
    hist = [l.split() for l in (Path(a['directory']) / 'closure_history.txt').read_text().splitlines()
            if l.strip() and not l.startswith('#')]
    models.append(dict(
        run=run, r0_rp=run.inp['Rp_RJ'] / R_NOMINAL_RJ,
        mdot=med, mdot_spread=float(np.max(np.abs(mdot_c[win] / med - 1))),
        mdot_outer=float(mdot_c[-1]),
        mdot_face=float(run.resolved['steady_Mdot_median']),
        mdot_face_spread=float(run.resolved['steady_Mdot_spread']),
        n_v_nonpos=int(np.sum(run.v <= 0)),
        tmax_wind=float(run.T.max()), tmin_wind=float(run.T.min()),
        n_below={k: int(np.sum(run.T < k)) for k in (273.0, 300.0, 700.0, 900.0)},
        heh_base=float(run.resolved['HeH_number_ratio']),
        closure_iters=len(hist)))
mdot = np.array([m['mdot'] for m in models])

# 1200 K lines of the journal
jflags = re.findall(r'Column exceeds the cold-column validation range: maximum over the coupling '
                    r'iterations ([0-9.]+) K, final column ([0-9.]+) K', (P / 'journal.txt').read_text())

# ----------------------------------------------------------------------------- checks
dz = (ew - EW_OBS) / SIG
d_ew = ew - o_ew
d_ew_rel = d_ew / o_ew
assert np.all(np.abs(ew - EW_OBS) <= SIG / 5), 'EW gate'
assert np.array_equal(s, o_s) and np.array_equal(feuv, o_feuv) and np.array_equal(fxuv, o_fxuv)
assert len(jflags) == int(flag.sum()) == int(flag_any.sum())
inserted = [a['heh'] for a in acc if a['inserted']]

# ----------------------------------------------------------------------------- values.tex
def num(x, nd):
    return f'{x:.{nd}f}'


def sci(x, nd=2):
    m, e = f'{x:.{nd}e}'.split('e')
    return f'{m}\\times10^{{{int(e)}}}'


tr = sorted(state['trials'], key=lambda t: t['number'])
vals = {
    'NAccepted': str(len(acc)), 'NTrials': str(len(tr)),
    'NInserted': str(len(inserted)),
    'EWobs': num(EW_OBS, 6), 'EWsig': num(SIG, 6), 'EWgate': num(SIG / 5, 6),
    'MaxAbsDz': num(np.max(np.abs(dz)), 3),
    'MaxAbsDEW': sci(np.max(np.abs(d_ew)), 1),
    'MaxAbsDEWrel': sci(np.max(np.abs(d_ew_rel)), 1),
    'MaxAbsDEWrelHeH': (lambda h: f'10^{{{math.log10(h):.2g}}}' if h >= 1e3 else f'{h:.4g}')(
        heh[np.argmax(np.abs(d_ew_rel))]),
    'DEWpilotHigh': sci(d_ew_rel[0], 1), 'DEWpilotLow': sci(d_ew_rel[-1], 1),
    'MaxDf': '0' if np.max(np.abs(f_kms - o_f)) == 0 else sci(np.max(np.abs(f_kms - o_f)), 1),
    'FEUVone': num(feuv1, 3), 'FXUVone': num(fxuv1, 3),
    'LinBand': sci(max(lin_euv, lin_xuv), 0),
    'Smin': num(s.min(), 4), 'Smax': num(s.max(), 4),
    'FEUVmin': num(feuv.min(), 2), 'FEUVmax': num(feuv.max(), 1),
    'FXUVmin': num(fxuv.min(), 2), 'FXUVmax': num(fxuv.max(), 1),
    'Fmin': num(f_kms.min(), 2), 'Fmax': num(f_kms.max(), 2),
    'MdotHigh': sci(mdot[0]), 'MdotLow': sci(mdot[-1]),
    'MdotMaxSpread': sci(max(m['mdot_spread'] for m in models), 1),
    'MdotFaceMaxSpread': sci(max(m['mdot_face_spread'] for m in models), 1),
    'MdotFaceMaxDiff': sci(max(abs(m['mdot'] / m['mdot_face'] - 1) for m in models), 1),
    'MdotOuterMaxDiff': sci(max(abs(m['mdot_outer'] / m['mdot'] - 1) for m in models), 1),
    'RzeroMin': num(min(m['r0_rp'] for m in models), 4),
    'RzeroMax': num(max(m['r0_rp'] for m in models), 4),
    'TwindMaxHigh': f"{max(m['tmax_wind'] for m in models):.0f}",
    'TwindMaxLow': f"{models[-1]['tmax_wind']:.0f}",
    'TwindMin': num(min(m['tmin_wind'] for m in models), 1),
    'NBelowTwoSevenThree': str(sum(m['n_below'][273.0] > 0 for m in models)),
    'HeHBelowTwoSevenThree': f"{max(a['heh'] for a, m in zip(acc, models) if m['n_below'][273.0] > 0):.4g}",
    'NBelowThreeHundred': str(sum(m['n_below'][300.0] > 0 for m in models)),
    'HeHBelowThreeHundred': f"{max(a['heh'] for a, m in zip(acc, models) if m['n_below'][300.0] > 0):.4g}",
    'MaxCellsBelowNineHundred': str(max(m['n_below'][900.0] for m in models)),
    'NAboveNineHundred': str(sum(m['n_below'][900.0] == 0 for m in models)),
    'TcolMin': num(tcol.min(), 1), 'TcolMax': num(tcol.max(), 1),
    'MaxDTcol': num(np.max(np.abs(tcol - o_tcol)), 2),
    'NFlag': str(int(flag.sum())),
    'NVnonpos': str(sum(m['n_v_nonpos'] for m in models)),
    'ClosureItMin': str(min(m['closure_iters'] for m in models)),
    'ClosureItMax': str(max(m['closure_iters'] for m in models)),
    'TrialZeroStatus': tr[0]['status'],
    'FirstAlloc': tr[1]['allocated'][:16].replace('T', ' '),
    'LastCommit': max(t.get('committed', '') for t in tr)[:16].replace('T', ' '),
    'StartAlloc': tr[0]['allocated'][:16].replace('T', ' '),
}
with open(HERE / 'values.tex', 'w') as fh:
    fh.write('% generated by make_figures.py; do not edit\n')
    for k, v in vals.items():
        fh.write(f'\\newcommand{{\\v{k}}}{{{v}}}\n')

# ----------------------------------------------------------------------------- tables
with open(HERE / 'table_models.tex', 'w') as fh:
    fh.write('% generated by make_figures.py; do not edit\n')
    for i, (a, m) in enumerate(zip(acc, models)):
        mark = r'$^{p}$' if a['pilot'] else ''
        mark += r'$^{\ast}$' if a['inserted'] else ''
        cert = 'all cells' if a['cert_reason'] == 'certified_all_cells' else a['cert_reason']
        tc = f"{tcol[i]:.1f}" + (r'$^{\dagger}$' if flag[i] else '')
        fh.write(f"{a['heh']:.6g}{mark} & {s[i]:.6f} & {feuv[i]:.3f} & {fxuv[i]:.3f} & {f_kms[i]:.3f} & "
                 f"{ew[i]:.5f} & {dz[i]:+.3f} & {d_ew_rel[i]*1e6:+.1f} & {m['mdot']/1e8:.4f} & {tc} & "
                 f"{cert} \\\\\n")

with open(HERE / 'table_flags.tex', 'w') as fh:
    fh.write('% generated by make_figures.py; do not edit\n')
    jfin = [float(x[1]) for x in jflags]
    jany = [float(x[0]) for x in jflags]
    for i, a in enumerate(acc):
        if not flag[i]:
            continue
        k = int(np.argmin(np.abs(np.array(jfin) - tcol[i])))
        fh.write(f"{a['heh']:.4g} & {Path(a['directory']).name.replace('_', chr(92) + '_')} & "
                 f"{tcol_any[i]:.2f} & {tcol[i]:.2f} & {jany[k]:.1f} / {jfin[k]:.1f} & {o_tcol[i]:.2f} \\\\\n")
journal_vals = sorted(float(x[1]) for x in jflags)
assert np.allclose(sorted(np.round(tcol[flag], 1)), journal_vals)


# ----------------------------------------------------------------------------- figures
def heh_axis(ax):
    ax.set_xscale('log')
    ax.set_xlim(0.06, 1.7e5)
    ax.set_xticks([1e-1, 1, 10, 1e2, 1e3, 1e4, 1e5])


# Figure: band fluxes vs He/H, right axis s (as F/F(s = 1))
fig, axs = plt.subplots(2, 1, figsize=(6.4, 6.6), sharex=True)
for ax, F, Fo, F1, lab, nm in [
        (axs[0], feuv, o_feuv, feuv1, r'$F_{\rm EUV}(100$--$911$\,\AA$)$', 'EUV'),
        (axs[1], fxuv, o_fxuv, fxuv1, r'$F_{\rm XUV}(13.6$\,eV--$1.24$\,keV$)$', 'XUV')]:
    ax.plot(heh, F, '-', color=C_NEW, lw=1.5, zorder=2)
    ax.plot(heh, F, 'o', color=C_NEW, ms=5, mec='white', mew=0.6, zorder=3,
            label=r'this rerun (joined rate, mocafe)')
    ax.plot(heh, Fo, 's', mfc='none', mec=C_OLD, ms=8, mew=1.0, zorder=4,
            label=r'section 210 (lart1/lart2)')
    ax.axhline(F1, ls=':', color=C_REF, lw=1.2, label=r'GJ\,1132 proxy ($s=1$)')
    ax.set_yscale('log')
    ax.set_ylabel(lab + r' [erg\,cm$^{-2}$\,s$^{-1}$]')
    heh_axis(ax)
    lo, hi = F1 * 0.7, F.max() * 1.4
    ax.set_ylim(lo, hi)
    sec = ax.twinx()
    sec.set_yscale('log')
    sec.set_ylim(lo / F1, hi / F1)
    sec.set_ylabel(r'$s = F/F(s{=}1)$')
    sec.tick_params(direction='in', which='both')
    for a_ in (ax, sec):
        a_.yaxis.set_minor_formatter(ticker.NullFormatter())
axs[0].legend(loc='upper right', fontsize=9)
axs[1].set_xlabel(r'deep He/H (number ratio)')
fig.savefig(HERE / 'flux_vs_heh.pdf')
plt.close(fig)

# Figure: EW, f, Mdot vs He/H
fig, axs = plt.subplots(3, 1, figsize=(6.4, 8.0), sharex=True)
ax = axs[0]
ax.axhspan(EW_OBS - SIG, EW_OBS + SIG, color='0.92', lw=0, label=r'observed EW $\pm1\sigma$')
ax.axhspan(EW_OBS - SIG / 5, EW_OBS + SIG / 5, color='0.78', lw=0, label=r'acceptance gate $\pm\sigma/5$')
ax.axhline(EW_OBS, color=C_REF, lw=0.8)
ax.plot(heh, ew, 'o', color=C_NEW, ms=5, mec='white', mew=0.6, label='this rerun', zorder=3)
ax.plot(heh, o_ew, 's', mfc='none', mec=C_OLD, ms=8, mew=1.0, label='section 210', zorder=4)
ax.set_ylabel(r'window EW [\%\,\AA]')
ax.set_ylim(EW_OBS - 1.25 * SIG, EW_OBS + 1.6 * SIG)
ax.legend(loc='upper center', ncol=2, fontsize=8.5)
ax = axs[1]
ax.plot(heh, f_kms, '-o', color=C_NEW, ms=5, mec='white', mew=0.6, lw=1.5, label='this rerun')
ax.plot(heh, o_f, 's', mfc='none', mec=C_OLD, ms=8, mew=1.0, label='section 210')
ax.set_ylabel(r'kernel FWHM $f$ [km\,s$^{-1}$]')
ax = axs[2]
ax.plot(heh, mdot, '-o', color=C_NEW, ms=5, mec='white', mew=0.6, lw=1.5)
ax.set_yscale('log')
ax.set_ylabel(r'$\dot M = 4\pi r^2\rho v$ [g\,s$^{-1}$]')
ax.set_xlabel(r'deep He/H (number ratio)')
for ax in axs:
    heh_axis(ax)
fig.savefig(HERE / 'ew_f_mdot_vs_heh.pdf')
plt.close(fig)

# color sequence by log10 He/H
norm = colors.Normalize(vmin=-1, vmax=5)
cmap = plt.get_cmap('viridis')


def colorbar(fig, axs):
    sm = cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=axs, shrink=0.9, pad=0.02, aspect=40)
    cb.set_label(r'$\log_{10}$ deep He/H')


def zaxis(m):
    return m['run'].r * m['r0_rp'] - 1.0       # (r - R_p)/R_p with the nominal R_p


fig, axs = plt.subplots(3, 1, figsize=(6.4, 8.6), sharex=True)
for a, m in zip(acc, models):
    c = cmap(norm(math.log10(a['heh'])))
    z, run = zaxis(m), m['run']
    axs[0].plot(z, run.T, color=c, lw=0.9)
    v = np.where(run.v > 0, run.v / 1e5, np.nan)
    axs[1].plot(z, v, color=c, lw=0.9)
    axs[2].plot(z, run.n * aio.mu, color=c, lw=0.9)
axs[0].set_ylabel(r'$T$ [K]')
axs[1].set_ylabel(r'$v$ [km\,s$^{-1}$]')
axs[1].set_yscale('log')
axs[2].set_ylabel(r'$\rho$ [g\,cm$^{-3}$]')
axs[2].set_yscale('log')
axs[2].set_xscale('log')
axs[2].set_xlabel(r'$(r - R_{\rm p})/R_{\rm p}$, $R_{\rm p} = 0.157692\,R_{\rm J}$')
colorbar(fig, axs)
fig.savefig(HERE / 'profiles_T_v_rho.pdf')
plt.close(fig)

SPECIES = [('HI', r'H\,{\sc i}'), ('HII', r'H$^+$'), ('H2', r'H$_2$'),
           ('HeI', r'He\,{\sc i} (all levels)'), ('HeII', r'He$^+$'), ('HeITR', r'He($2^3$S)'),
           ('H2p', r'H$_2^+$'), ('H3p', r'H$_3^+$'), ('HeHp', r'HeH$^+$'),
           ('OI', r'O\,{\sc i}'), ('OII', r'O$^+$'), ('CI', r'C\,{\sc i}'),
           ('CII', r'C$^+$'), ('NI', r'N\,{\sc i}'), ('NII', r'N$^+$')]
fig, axs = plt.subplots(5, 3, figsize=(7.4, 10.4), sharex=True)
for (key, lab), ax in zip(SPECIES, axs.flat):
    for a, m in zip(acc, models):
        c = cmap(norm(math.log10(a['heh'])))
        n = np.where(m['run'].ion[key] > 0, m['run'].ion[key], np.nan)
        ax.plot(zaxis(m), n, color=c, lw=0.7)
    ax.set_yscale('log')
    ax.set_xscale('log')
    ymax = np.nanmax([np.nanmax(m['run'].ion[key]) for m in models])
    ax.set_ylim(ymax * 1e-12, ymax * 5)
    ax.text(0.95, 0.92, lab, transform=ax.transAxes, ha='right', va='top', fontsize=9,
            bbox=dict(fc='white', ec='none', pad=1.0, alpha=0.85))
for ax in axs[:, 0]:
    ax.set_ylabel(r'$n$ [cm$^{-3}$]')
for ax in axs[-1, :]:
    ax.set_xlabel(r'$(r - R_{\rm p})/R_{\rm p}$')
colorbar(fig, axs)
fig.savefig(HERE / 'species.pdf')
plt.close(fig)

# console summary (numbers quoted in the report come from values.tex)
for k, v in vals.items():
    print(f'{k:20s} {v}')
print('inserted', inserted)
print('binaries of section 210:', sorted(set(o_bin)))
for a, m in zip(acc, models):
    print(f"{a['heh']:12.6g} s={a['scale']:.6f} Mdot={m['mdot']:.4e} face={m['mdot_face']:.4e} "
          f"spread={m['mdot_spread']:.1e} R0/Rp={m['r0_rp']:.4f} HeH_base={m['heh_base']:.5g} "
          f"Twind={m['tmax_wind']:.0f} it={m['closure_iters']}")
