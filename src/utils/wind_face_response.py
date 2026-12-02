#!/usr/bin/env python3
"""The stellar radiation that crosses the wind above the matching face, and
the record of the lower column's response to it.

One definition of the attenuation by the wind, used by the adapter
(photochem_to_lower_profile.py: the spectrum Photochem and the climate
model take, and the X-ray/EUV deposition in the column) and by the closure
(element_flux_closure.py: the produced and the consumed face compared on
one response).

What is attenuated: the wind's continuum optical depth of the face file
(`tau_total`, 0.85-120.1 nm: H I, He I singlet, He II and He 2^3S
continua, the H2 continuum, the photoionized metal stages and Thomson
scattering by the free electrons, as the producer states) at each beam's
own slant, and the H2 Lyman and Werner lines of the face file's H2 layers,
line by line (h2_lyman_werner_line_depth).  What is NOT attenuated: H I
Lyman alpha (above the face file's 120.1 nm end; user decision of design
rev4), the H I Lyman-series lines below it (not in the face file), the He I
resonance lines (58.4 nm, 53.7 nm; not in the face file) and the absorbers
the face file's `not_included` line names.  `attenuation_statement` says
this for a given face.

The response record (`write_response_record`, wind_face_response.npz):
numeric and Unicode arrays only, loadable with numpy.load(...,
allow_pickle=False); its arrays are listed in RESPONSE_RECORD_ARRAYS.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lower_profile_schema as sch                       # noqa: E402

WIND_FACE_TAU_FORMAT = 'EXHALE wind_face_optical_depth 1'
# The face file's long-wavelength end: the wind exports its absorption below
# 120.1 nm (the start of band B2 of oxygen_rates.f90, which closes the
# Lyman-Werner band of lyman_werner.f90 at 1201 A); Lyman alpha is above it.
WIND_FACE_TAU_LAMBDA_MAX_NM = 120.1
# The H2 Lyman and Werner lines, the band the line list of
# h2_shielding_lbl/lbl.py is built over [A].
H2_LW_LINES_A = (911.75, 1201.0)
H2_LW_LINE_GRID_POINTS = 400000         # frequency samples over that band
H2_LW_LINE_KEEP_FRACTION = 1.0 - 1.0e-6
# h c [erg nm]: photons per erg at wavelength lambda [nm] = lambda/HC_ERG_NM
HC_ERG_NM = 6.62607015e-27*2.99792458e10*1.0e7

# The H2 line depth of a face, by the face file's sha256: computing it takes
# minutes (MEASURED: > 2 min for the seven layers of the He/H 1000 seed
# face), and every beam and every caller of one run uses the same face.
_LINE_DEPTH = {}


def read_wind_face_optical_depth(path):
    """The wind's radial optical depth at the matching face: bins
    lambda_lo..lambda_hi [nm] ascending and contiguous, the continuum depth
    tau_cont of each (the file's third column, tau_total), and from the
    header the dayside dilution, the radial H2 layers (N_H2 [cm^-2], T [K])
    whose Lyman and Werner lines the reader evaluates at its own slant, and
    the provenance. Dilution must be finite in (0, 1] and the face radius
    finite and positive; binding to a wind state is checked by the closure."""
    head, rows, layers = {}, [], []
    with open(path) as fh:
        first = fh.readline().strip()
        if first != '# ' + WIND_FACE_TAU_FORMAT:
            sch.refuse('%s is not a %s file (first line %r)'
                       % (path, WIND_FACE_TAU_FORMAT, first))
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith('#'):
                t = s[1:].split()
                if len(t) >= 2 and t[0] == 'lyman_werner_lines':
                    kv = dict(zip(t[2::2], t[3::2]))
                    layers.append((float(kv['N_H2_cm2']), float(kv['T_H2_K'])))
                elif len(t) >= 2:
                    if t[0] in ('face_radius_cm', 'dayside_dilution') and t[0] in head:
                        sch.refuse('%s: duplicate geometry header %s' % (path, t[0]))
                    head[t[0]] = ' '.join(t[1:])
                continue
            rows.append([float(v) for v in s.split()[:3]])
    a = np.array(rows, dtype=float)
    if a.ndim != 2 or a.shape[0] < 2 or a.shape[1] < 3:
        sch.refuse('%s carries fewer than two bins' % path)
    lo, hi, tau = a[:, 0], a[:, 1], a[:, 2]
    if np.any(hi <= lo) or np.any(np.abs(lo[1:] - hi[:-1]) > 1e-6*hi[:-1]):
        sch.refuse('%s: the bins are not ascending and contiguous' % path)
    if not np.all(np.isfinite(tau)) or np.any(tau < 0.0):
        sch.refuse('%s: a negative or non-finite optical depth' % path)
    if hi[-1] > WIND_FACE_TAU_LAMBDA_MAX_NM*(1.0 + 1e-6):
        sch.refuse('%s reaches %.4f nm, beyond the %.1f nm the face file'
                   ' covers' % (path, hi[-1], WIND_FACE_TAU_LAMBDA_MAX_NM))
    for k in ('dayside_dilution', 'face_radius_cm', 'path'):
        if k not in head:
            sch.refuse('%s: the header does not state %s' % (path, k))
    if not head['path'].startswith('radial'):
        sch.refuse('%s: path %r; the reader applies its own slant to a'
                   ' radial depth only' % (path, head['path']))
    try:
        dilution = float(head['dayside_dilution'])
        radius = float(head['face_radius_cm'])
    except ValueError:
        sch.refuse('%s: dayside_dilution and face_radius_cm must be numeric' % path)
    if not np.isfinite(dilution) or not 0.0 < dilution <= 1.0:
        sch.refuse('%s: dayside_dilution must be finite and in (0, 1]' % path)
    if not np.isfinite(radius) or radius <= 0.0:
        sch.refuse('%s: face_radius_cm must be finite and positive' % path)
    return dict(lo=lo, hi=hi, tau=tau, layers=layers, header=head,
                dilution=dilution,
                producer=head.get('producer', 'unknown'),
                sha=sch.sha256_file(path), path=path)


def h2_lyman_werner_line_depth(layers, nu_pts=H2_LW_LINE_GRID_POINTS,
                               keep_frac=H2_LW_LINE_KEEP_FRACTION):
    """(nu [Hz] ascending, radial optical depth of the H2 Lyman and Werner
    lines) of the wind's H2 layers [(N_H2, T)], line by line: the Abgrall,
    Roueff & Drira (2000) line list and level data as
    h2_shielding_lbl/lbl.py reads them, LTE populations of the ground state
    at each layer's T, Voigt lines of each layer's Doppler width.  The
    lines carrying all but 1e-6 of sum(x f) are kept (MEASURED on the k05
    column: band transmission 0.7800 with them, 0.7797 at 1e-7 and twice the
    samples).  A layer's population at one T is the approximation; the
    face file states the column split into its temperature layers."""
    from h2_shielding_lbl import lbl
    nu = np.linspace(lbl.CLIGHT/(H2_LW_LINES_A[1]*1e-8),
                     lbl.CLIGHT/(H2_LW_LINES_A[0]*1e-8), int(nu_pts))
    tau = np.zeros_like(nu)
    for N, T in layers:
        if N <= 0.0:
            continue
        ll = lbl.build_linelist(T, *H2_LW_LINES_A)
        w0 = ll['xl']*ll['f']
        order = np.argsort(w0)[::-1]
        c = np.cumsum(w0[order])/w0.sum()
        keep = order[:int(np.searchsorted(c, keep_frac) + 1)]
        nu0, f, xl, Gam = (ll[k][keep] for k in ('nu0', 'f', 'xl', 'Gam'))
        dnuD = nu0*np.sqrt(2.0*lbl.KB*T/lbl.M_H2)/lbl.CLIGHT
        a = Gam/(4.0*np.pi*dnuD)
        for i in range(nu0.size):
            tau += N*lbl.PI_E2_MC*f[i]*xl[i]*lbl._profiles(
                nu, nu0[i], dnuD[i], a[i], Gam[i], 300.0)
    return nu, tau


def face_line_depth(face):
    """The H2 line depth of a face (None without H2 layers), computed once
    for each face file (by its sha256)."""
    if not face['layers']:
        return None
    key = face.get('sha')
    if key is None:
        return h2_lyman_werner_line_depth(face['layers'])
    if key not in _LINE_DEPTH:
        _LINE_DEPTH[key] = h2_lyman_werner_line_depth(face['layers'])
    return _LINE_DEPTH[key]


def sample_cells(wl):
    """Edges [nm] of the cells that hold the spectrum's samples (the
    midpoints between samples)."""
    wl = np.asarray(wl, dtype=float)
    return np.concatenate([[wl[0] - 0.5*(wl[1] - wl[0])],
                           0.5*(wl[1:] + wl[:-1]),
                           [wl[-1] + 0.5*(wl[-1] - wl[-2])]])


def beam_transmission(wl, face, mu, line_depth=None):
    """Fraction [B, L] of the stellar flux at each sample wl [nm] that
    crosses the wind along each beam of direction cosine mu[b]:
        t_b = exp(-tau_cont/mu_b) <exp(-tau_lines/mu_b)>_cell .
    tau_cont is the depth of the face bin holding the sample; the line
    transmission is averaged over the sample's cell for a flux density flat
    in wavelength there (weight c/nu^2 on the frequency samples), the part
    of the cell outside the line band transmitting 1.  At and above the last
    face bin's upper edge the transmission is 1; a sample below the first
    bin is refused.  `line_depth` is (nu, tau) of h2_lyman_werner_line_depth,
    or None (no H2 lines)."""
    wl = np.asarray(wl, dtype=float)
    mu = np.atleast_1d(np.asarray(mu, dtype=float))
    if np.any(mu <= 0.0) or not np.all(np.isfinite(mu)):
        raise ValueError('direction cosines must be positive')
    covered = wl < face['hi'][-1]
    if np.any(wl[covered] < face['lo'][0]):
        sch.refuse('the spectrum starts at %.4f nm, below the first bin of'
                   ' the wind\'s face file (%.4f nm)'
                   % (wl.min(), face['lo'][0]))
    idx = np.clip(np.searchsorted(face['lo'], wl, side='right') - 1, 0,
                  face['lo'].size - 1)
    tau_c = np.where(covered, face['tau'][idx], 0.0)
    edges = sample_cells(wl)
    if line_depth is not None:
        nu, tl = line_depth
        lam_nm = 2.99792458e17/nu
        cell = np.searchsorted(edges, lam_nm, side='right') - 1
        ok = (cell >= 0) & (cell < wl.size)
        wq = 1.0/nu[ok]**2
        dlam = np.abs(np.gradient(lam_nm))[ok]
        den = np.bincount(cell[ok], wq, minlength=wl.size)
        # the covered share of each cell, from the samples' own widths
        cov = np.minimum(np.bincount(cell[ok], dlam, minlength=wl.size)
                         / np.diff(edges), 1.0)
    out = np.empty((mu.size, wl.size))
    for b, m in enumerate(mu):
        t = np.exp(-tau_c/m)
        if line_depth is not None:
            num = np.bincount(cell[ok], wq*np.exp(-tl[ok]/m),
                              minlength=wl.size)
            tline = np.where(den > 0.0, num/np.where(den > 0.0, den, 1.0), 1.0)
            t = t*(cov*tline + (1.0 - cov))
        out[b] = t
    return out


def transmitted_energy_flux(face_path, wavelength_nm, incident_energy_flux,
                            beam_mu):
    """[B, L] energy flux density [erg cm^-2 s^-1 nm^-1, per unit area
    normal to the beam] of the stellar spectrum after the wind of the face
    file `face_path` (a path, or a face read by
    read_wind_face_optical_depth), along each beam of direction cosine
    beam_mu[b]: incident_energy_flux[L] (unattenuated, at the planet) times
    beam_transmission with the face's continuum and H2 Lyman-Werner lines.
    H I Lyman alpha is not attenuated (above the face file's end).  The
    adapter forms every attenuated spectrum it uses with this function."""
    face = (face_path if isinstance(face_path, dict)
            else read_wind_face_optical_depth(face_path))
    F = np.asarray(incident_energy_flux, dtype=float)
    wl = np.asarray(wavelength_nm, dtype=float)
    if F.shape != wl.shape or wl.ndim != 1:
        raise ValueError('wavelength and incident flux must be one array'
                         ' each, of one length')
    if not np.all(np.isfinite(F)) or np.any(F < 0.0):
        sch.refuse('the incident spectrum holds a negative or non-finite'
                   ' flux density')
    return F[None, :]*beam_transmission(wl, face, beam_mu,
                                        face_line_depth(face))


def attenuation_statement(face):
    """The value of the profile header key `stellar_flux_attenuation`:
    what the column's stellar spectrum was attenuated by, or that it was
    not."""
    if face is None:
        return ('none; no wind face file: the column takes the stellar'
                ' spectrum unattenuated by the wind')
    fmt = WIND_FACE_TAU_FORMAT.split()[-1]
    # the face file's `not_included` items other than the two this reader
    # treats itself (Lyman alpha: not attenuated; the H2 Lyman-Werner lines:
    # attenuated line by line from the file's layers)
    items = [t.strip() for t in
             face['header'].get('not_included', 'not stated').split(';')]
    rest = [t for t in items if t and not t.startswith('H I Lyman alpha')
            and not t.startswith('H2 Lyman-Werner lines')]
    return ('wind_face %s format %s; attenuated: continuum %.2f-%.2f nm'
            ' (tau_total of the face file), H2 Lyman-Werner lines (%d'
            ' layers, line by line); not attenuated: H I Lyman alpha, H I'
            ' Lyman-series lines below 120.1 nm, He I resonance lines;'
            ' absorbers without wind opacity in the face file: %s'
            % (face['sha'], fmt, face['lo'][0], face['hi'][-1],
               len(face['layers']), '; '.join(rest) if rest else 'none'))


# --------------------------------------------------------------------------
# THE RESPONSE RECORD (user-approved file, 2026-11-17), written by the
# adapter in its iteration directory for every column solved under a face
# file with the transmitted X-ray/EUV deposition.
RESPONSE_RECORD_NAME = 'wind_face_response.npz'
# The absorbers of the column's X-ray/EUV deposition (Photochem species
# names, each with a photochem_clima_data cross-section file holding
# photoabsorption, photoionisation and photodissociation), and the rows of
# the response the adapter owes for them, in the record's order:
#   'heat'                   the column's direct heat deposited below the
#                            climate model's first edge [erg cm^-2 s^-1];
#                            weights in nm (row x flux density summed over
#                            beams and samples);
#   'photodissociation:<s>'  the rate coefficient J of the absorber's
#   'photoionization:<s>'    photodissociation / photoionisation channel at
#                            the column top (the matching face) from the
#                            samples below 120.1 nm [s^-1]; weights
#                            beam x sigma lambda/(h c) x cell width, in
#                            cm^2 erg^-1 nm (design rev3 R1).
# The free atoms (He, H, C, N, O) have no photodissociation channel.
DEPOSITION_ABSORBERS = ('He', 'H2', 'H', 'CH4', 'NH3', 'H2O', 'CO', 'CO2',
                        'N2', 'HCN', 'C2H2', 'C', 'N', 'O', 'C2H4')
REQUIRED_RESPONSE_NAMES = (
    ('heat',)
    + tuple('photodissociation:' + s for s in
            ('H2O', 'CH4', 'NH3', 'H2', 'CO', 'CO2', 'N2', 'HCN', 'C2H2',
             'C2H4'))
    + tuple('photoionization:' + s for s in DEPOSITION_ABSORBERS))
RESPONSE_RECORD_FORMAT = 1
RESPONSE_RECORD_ARRAYS = (
    'format_version', 'consumed_face_sha256', 'lower_profile_solution_id',
    'stellar_spectrum_sha256', 'wavelength_nm', 'incident_energy_flux',
    'beam_mu', 'beam_weights', 'beam_model', 'consumed_energy_flux',
    'response_names', 'response_units', 'response_weights',
    'response_consumed_value', 'required_channels')


def response_values(weights, energy_flux):
    """sum over beams and wavelengths of weights[R, B, L] times
    energy_flux[B, L]: the responses [R] of the frozen column."""
    return np.einsum('rbl,bl->r', np.asarray(weights, dtype=float),
                     np.asarray(energy_flux, dtype=float))


def write_response_record(directory, rec):
    """`wind_face_response.npz` in the adapter's iteration directory from
    the dict `rec`; numeric and Unicode arrays only (numpy.load(...,
    allow_pickle=False)).  The 15 arrays (B beams, L samples, R rows):
      format_version            int, RESPONSE_RECORD_FORMAT (1)
      consumed_face_sha256      str, sha256 of the face file the column
                                consumed
      lower_profile_solution_id str, solution_id of the profile written
      stellar_spectrum_sha256   str, sha256 of the --stellar-flux file
      wavelength_nm [L]         the spectrum's samples below 120.1 nm [nm]
      incident_energy_flux [L]  unattenuated stellar flux density at the
                                planet [erg cm^-2 s^-1 nm^-1]
      beam_mu [B]               direction cosines of the beams
      beam_weights [B]          beam fractions (energy per unit horizontal
                                area sum beam_weights mu F); already in the
                                response weights
      beam_model [B]            'climate' or 'photochem': the model taking
                                that beam
      consumed_energy_flux [B, L] flux density after the wind, normal to
                                the beam, before beam weights [erg cm^-2
                                s^-1 nm^-1] (transmitted_energy_flux)
      response_names [R]        REQUIRED_RESPONSE_NAMES
      response_units [R]        the physical unit of each row's value
      response_weights [R, B, L] fixed from the consumed column, including
                                the cell width and the beam weights: 'heat'
                                in nm (value in erg cm^-2 s^-1), the
                                photodissociation and photoionization rows
                                in cm^2 erg^-1 nm (value: the rate
                                coefficient at the column top, s^-1)
      response_consumed_value [R] the column's own values; equal to
                                sum_bl W[r,b,l] consumed_energy_flux[b,l]
                                to 1e-10 (checked before writing)
      required_channels [R]     REQUIRED_RESPONSE_NAMES
    Refuses a missing key, rows other than REQUIRED_RESPONSE_NAMES, a
    non-finite or negative weight, an all-zero row, disagreeing shapes, or
    weights that do not reproduce response_consumed_value.  Returns the
    path."""
    missing = [k for k in RESPONSE_RECORD_ARRAYS if k not in rec]
    if missing:
        sch.refuse('the response record misses %s' % ', '.join(missing))
    W = np.asarray(rec['response_weights'], dtype=float)
    F = np.asarray(rec['consumed_energy_flux'], dtype=float)
    R, B, L = W.shape
    if tuple(np.asarray(rec['response_names']).tolist()) != \
            REQUIRED_RESPONSE_NAMES:
        sch.refuse('the response rows are not REQUIRED_RESPONSE_NAMES')
    if F.shape != (B, L) or len(rec['wavelength_nm']) != L or \
            len(rec['beam_mu']) != B or len(rec['response_names']) != R:
        sch.refuse('the response record\'s arrays disagree in shape')
    if not np.all(np.isfinite(W)) or np.any(W < 0.0):
        sch.refuse('a negative or non-finite response weight')
    if tuple(np.asarray(rec['required_channels']).tolist()) != \
            REQUIRED_RESPONSE_NAMES:
        sch.refuse('required_channels is not REQUIRED_RESPONSE_NAMES')
    own = np.asarray(rec['response_consumed_value'], dtype=float)
    got = response_values(W, F)
    if own.shape != (R,) or not np.all(
            np.abs(got - own) <= 1.0e-10*np.abs(own)):
        sch.refuse('the response weights do not reproduce'
                   ' response_consumed_value to 1e-10')
    zero = [n for n, w in zip(rec['response_names'], W) if not np.any(w > 0)]
    if zero:
        sch.refuse('response rows with all weights zero: %s' % ', '.join(zero))
    out = {}
    for k in RESPONSE_RECORD_ARRAYS:
        v = np.asarray(rec[k])
        if v.dtype.kind not in 'iuf' + 'U':
            v = v.astype(str)
        out[k] = v
    path = os.path.join(directory, RESPONSE_RECORD_NAME)
    np.savez(path, **out)
    # read back as the closure reads it
    with np.load(path, allow_pickle=False) as chk:
        if sorted(chk.files) != sorted(RESPONSE_RECORD_ARRAYS):
            sch.refuse('%s does not read back with its arrays' % path)
    return path
