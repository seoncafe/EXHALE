"""Mapping of a strict ion-driver result to the full native grid, with the
exact native shapes enforced before assignment (no NumPy broadcasting of a
scalar or a short array into a column).  Import-neutral: the driver's
digest function is passed in."""
import numpy as np

CANCELLATION_UNCERTAINTY = 64.*np.finfo(float).eps   # the driver's export factor (step 2e)
EPS = np.finfo(float).eps
FIELDS = ('tendency', 'loss_frequency', 'production', 'loss', 'tendency_cancellation_uncertainty')


def full_grid(result, names, nz, state_identity, sha):
    """Strict result -> (tendency, frequency, production, loss, cancellation
    uncertainty) [nz, nq] (the checks of d2_pair.neutral_pair.source_on_grid,
    plus the exact and uncertainty requirements of strict use)."""
    d = result['digests']
    if d['strict'] is not True or d['spencer_fano']['step_eV'] != 0.2 or d['state'] != state_identity:
        raise ValueError('not a strict 0.2 eV result of this state')
    if d.get('exact') is not True:      # the step-2g driver marks every exact result
        raise ValueError('not an exact result')
    if 'tendency_cancellation_uncertainty' not in result:
        raise ValueError('strict result without tendency_cancellation_uncertainty')
    order = result['tendency_species']
    if len(set(order)) != len(order) or not set(order).issubset(names):
        raise ValueError('driver species not unique or not in the native species')
    for f in FIELDS:
        if set(result[f]) != set(order):
            raise ValueError(f'inconsistent species in {f}')
    if sha(order, np.stack([np.asarray(result['tendency'][s]) for s in order])) != result['tendency_digest']:
        raise ValueError('tendency digest mismatch')
    out = {k: np.zeros((nz, len(names))) for k in FIELDS}
    for s in order:
        j = names.index(s)
        for k in FIELDS:
            v = np.asarray(result[k][s])
            if v.shape != (nz,) or v.dtype.kind != 'f':
                raise ValueError(f'{k}[{s}] has shape {v.shape} and type {v.dtype}, expected '
                                 f'({nz},) float')
            out[k][:, j] = v
    t = out['tendency']
    t[t == 0.] = 0.
    return t, out['loss_frequency'], out['production'], out['loss'], out[FIELDS[-1]]


def _exact_float(a, shape, name):
    a = np.asarray(a)
    if a.shape != shape or a.dtype.kind != 'f':
        raise ValueError(f'{name} has shape {a.shape} and type {a.dtype}, expected {shape} float')
    a = a.astype(np.float64, copy=True)
    if not np.isfinite(a).all():
        raise ValueError(f'{name} not finite')
    return a


def check_refresh_arrays(tendency, production, loss, uncertainty, nz, nq, require_uncertainty):
    """The one validation of a refresh's source arrays (live refresh and
    offline recheck): exact shapes (nz, nq) and float type before use, all
    finite, production, loss and uncertainty nonnegative, tendency equal to
    production - loss within 1e-10 max(P, L), and a supplied uncertainty
    equal to 64 eps (P + L) of the same refresh (4 eps relative), exactly zero
    at zero gross.  Returns (tendency, pair) with pair = [P + L, U] of shape
    (2, nz, nq) (U zero when not supplied and not required), or (tendency,
    None) without production and loss."""
    t = _exact_float(tendency, (nz, nq), 'tendency')
    if production is None and loss is None:
        if uncertainty is not None or require_uncertainty:
            raise ValueError('a cancellation uncertainty needs production and loss')
        return t, None
    P = _exact_float(production, (nz, nq), 'production')
    L = _exact_float(loss, (nz, nq), 'loss')
    if np.any(P < 0) or np.any(L < 0):
        raise ValueError('negative production or loss')
    if np.any(np.abs(P - L - t) > 1e-10*np.maximum(P, L)):
        raise ValueError('tendency differs from production minus loss')
    expected = CANCELLATION_UNCERTAINTY*(P + L)
    if uncertainty is None:
        if require_uncertainty:
            raise ValueError('strict use: no cancellation uncertainty')
        U = np.zeros((nz, nq))
    else:
        U = _exact_float(uncertainty, (nz, nq), 'cancellation uncertainty')
        if np.any(U < 0):
            raise ValueError('negative cancellation uncertainty')
        if np.any(np.abs(U - expected) > 4.*EPS*expected) or np.any(U[expected == 0.] != 0.):
            raise ValueError('cancellation uncertainty differs from 64 eps (P + L) of the same '
                             'refresh')
    return t, np.stack([P + L, U])

import re
from pathlib import Path
HEX64 = re.compile(r'^[0-9a-f]{64}$')

class Unbound(ValueError):
    pass

def valid_digest(x):
    return isinstance(x, str) and bool(HEX64.match(x))

def select_confirmation_refreshes(entries, conf):
    """The candidate and final refresh entries of a confirmation, by the
    refresh counts recorded at their call sites (a net source hash cannot
    identify a refresh: two refreshes can share it with different gross
    rates and inputs); each entry's source hash and chemistry-state hash
    must equal the confirmation's held/fresh hashes and start/final state
    hashes."""
    ci, fi = conf.get('candidate_refresh_count'), conf.get('final_refresh_count')
    if not (isinstance(ci, int) and isinstance(fi, int) and 1 <= ci < fi <= len(entries)):
        raise Unbound(f'confirmation refresh counts {ci}, {fi} invalid for {len(entries)} refreshes')
    ce, fe = entries[ci - 1], entries[fi - 1]
    if ce['source_hash'] != conf['held_hash'] or fe['source_hash'] != conf['fresh_hash']:
        raise Unbound('refresh source hashes differ from the confirmation record')
    if ce.get('chemistry_state_hash') != conf['start_state'] or \
            fe.get('chemistry_state_hash') != conf['final_state']:
        raise Unbound('refresh chemistry-state hashes differ from the confirmation record')
    return ci, ce, fi, fe

def sha_file(path):
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

RESTART_IDENTITY = (('refresh_index', 'last_accepted_refresh_index'),
                    ('source_hash', 'last_accepted_refresh_source_hash'),
                    ('chemistry_state_hash', 'last_accepted_refresh_chemistry_state_hash'),
                    ('state_digest', 'last_accepted_refresh_state_digest'),
                    ('ne_in_hash', 'last_accepted_refresh_ne_in_hash'))

def restart_identity_mismatch(z, obj, manifest):
    """Reasons why a saved ion restart state cannot be tied to the archive's
    last accepted refresh (Codex r8): the restart file's refresh index,
    source hash, chemistry-state hash, solved native-state digest, electron
    input digest and driver manifest must all be present and equal to the
    archive's last accepted refresh (whose source hash must be the accepted
    fresh source's) and to the manifest in use; an empty list reuses it."""
    reasons = []
    if not isinstance(obj, dict) or 'restart' not in obj:
        return ['the restart file is not an identified record']
    for key, zkey in RESTART_IDENTITY:
        if key not in obj or obj[key] is None:
            reasons.append(f'restart file lacks {key}')
        elif zkey not in z.files:
            reasons.append(f'archive lacks {zkey}')
        elif str(obj[key]) != str(z[zkey]):
            reasons.append(f'{key} differs ({obj[key]} against {z[zkey]})')
    if 'last_accepted_fresh_hash' not in z.files or 'last_accepted_refresh_source_hash' not in z.files \
            or str(z['last_accepted_fresh_hash']) != str(z['last_accepted_refresh_source_hash']):
        reasons.append('the archive\'s last accepted refresh is not its accepted fresh source')
    if obj.get('manifest') is None:
        reasons.append('restart file lacks manifest')
    elif obj['manifest'] != manifest:
        reasons.append(f'restart manifest {obj["manifest"]} differs from the driver in use')
    return reasons
