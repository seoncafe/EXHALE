"""In-memory D2 measurement at one fixed temperature iterate."""
from pathlib import Path
from collections import deque
import math
import sys
import time
import numpy as np

from .neutral_chemical_heat import applied_source_hash


def array(value, shape, name):
    a = np.asarray(value)
    if a.dtype.kind not in 'fiu' or a.shape != shape:
        raise ValueError('Invalid type or shape for '+name)
    a = a.astype(np.float64, copy=False)
    if not np.isfinite(a).all():
        raise ValueError('Nonfinite '+name)
    return a


# These two archived column drivers predate approximate Spencer-Fano reuse.
EXACT_ONLY_DRIVERS = frozenset({
    '9b48a06ea66d116b9b6acc9d38b7f96941044f72c6240f2827e3877aee36eeb6',
    'a9eb6228182d0f3ccafd835b9e5d419fefeabb4330b83d9ede253c445e8c314e',
})


def source_on_grid(state, result, species, edges, temperature, state_hash):
    """Map the strict driver result to the full native species and layer order."""
    from .native_grid_ion_chain import _sha, state_digest
    identity = result['digests']
    degradation = identity['spencer_fano']
    legacy = 'exact' not in identity and identity.get('driver') in EXACT_ONLY_DRIVERS
    if (identity.get('strict') is not True
            or identity.get('exact', legacy) is not True
            or identity.get('validity_strict', legacy) is not True
            or (not legacy and 'predictor' not in result)
            or result.get('predictor') is not None
            or degradation.get('exact', legacy) is not True
            or degradation.get('step_eV') != 0.2
            or identity.get('state') != state_hash or state_digest(state) != state_hash):
        raise ValueError('Invalid strict ion-source identity')
    if not legacy:
        ne = array(result.get('electron_density_input'), (len(edges)-1,), 'electron density input')
        if (not np.array_equal(ne, state['electron_density'])
                or identity.get('electron_density_input') != _sha(ne)):
            raise ValueError('Invalid strict electron-density input')
    prediction = degradation.get('predictor')
    if prediction is not None and (not isinstance(prediction, dict)
                                   or prediction.get('reused_layers') != []):
        raise ValueError('Invalid strict Spencer-Fano reuse record')
    nz = len(edges)-1
    if (not np.array_equal(edges, state['z_edges']) or
            not np.array_equal(temperature, state['T']) or
            not np.array_equal(temperature, result['T']) or
            not np.array_equal(np.diff(edges),result['dz'])):
        raise ValueError('Ion grid or temperature mismatch')
    order = result['tendency_species']
    if len(set(species)) != len(species) or len(set(order)) != len(order):
        raise ValueError('Duplicate species')
    if not order or not set(order).issubset(species):
        raise ValueError('Unmapped ion-driver species')
    for field in ('production','loss','loss_frequency','tendency'):
        if set(result[field]) != set(order):
            raise ValueError('Inconsistent species in '+field)
    mapped = np.zeros((nz,len(species)))
    frequency = np.zeros_like(mapped)
    for name in order:
        p,l,k,t = [array(result[f][name],(nz,),f) for f in
                   ('production','loss','loss_frequency','tendency')]
        if np.any(p<0) or np.any(l<0) or np.any(k<0):
            raise ValueError('Negative ion production, loss or frequency')
        if np.any(abs((p-l)-t)>1e-10*np.maximum(p,l)):
            raise ValueError('Inconsistent ion tendency for '+name)
        j = species.index(name)
        mapped[:,j],frequency[:,j] = t,k
    if _sha(order,np.stack([result['tendency'][name] for name in order])) != result['tendency_digest']:
        raise ValueError('Ion-driver tendency digest mismatch')
    mapped[mapped == 0.] = 0.  # Native process totals use positive zero.
    return mapped,frequency


def pair_heat(common, control, forced):
    """Positive D2 power heats the gas. h0 is erg/molecule on the common grid."""
    dz = np.asarray(common['dz'])
    sto = np.asarray(common['stoich'])
    nz = len(dz)
    nr,ns = sto.shape
    dz = array(dz,(nz,),'dz')
    sto = array(sto,(nr,ns),'stoichiometry')
    if np.any(dz<=0): raise ValueError('Nonpositive layer width')
    h0 = array(common['h0'],(ns,),'0 K enthalpies')
    photon = np.asarray(common['photon'])
    ids = np.asarray(common['photonums'])-1
    if (photon.dtype!=bool or photon.shape!=(nr,) or ids.dtype.kind not in 'iu'
            or not np.array_equal(np.sort(ids),np.flatnonzero(photon))):
        raise ValueError('Invalid photolysis indices')
    if np.any(common['radiative']):
        raise ValueError('Radiative neutral reactions require a layer emission balance')
    C,F = [array(s['signed'],(nz,nr),'events') for s in (control,forced)]
    net = F-C
    for f,r in common['pairs']:
        if not np.array_equal(sto[f],-sto[r]) or photon[f] or photon[r]:
            raise ValueError('Invalid reverse pair')
        net[:,f] -= net[:,r]
        net[:,r] = 0.
    U,V = [array(s['uv'],(nz,len(ids)),'UV events') for s in (control,forced)]
    dh = np.array([math.fsum(row*h0) for row in sto])
    release = np.array([-math.fsum(row[~photon]*dh[~photon]) for row in net])
    storage = np.array([math.fsum(row*dh[ids]) for row in V-U])
    power = release-storage
    for a in (release,storage,power):
        if not np.isfinite(a).all(): raise ValueError('Nonfinite heat difference')
    return dict(release=release,storage_uv=storage,neutral_heat=power,
                column=math.fsum(power*dz))


def source_confirmation(common, held, final, tolerance):
    """DESIGN_rev8 B6 adopts the closure flux tolerance for the final refresh."""
    if isinstance(tolerance,(bool,np.bool_)) or not isinstance(tolerance,(float,int,np.floating,np.integer)):
        raise ValueError('Invalid confirmation tolerance')
    if not np.isfinite(tolerance) or not 0 <= tolerance < 1:
        raise ValueError('Invalid confirmation tolerance')
    species = common['species']
    dz = array(common['dz'],(len(common['dz']),),'layer width')
    if np.any(dz <= 0):
        raise ValueError('Nonpositive layer width')
    h = array(common['h0'],(len(species),),'formation enthalpy')
    shape = (len(dz),len(species))
    held = array(held,shape,'held source')
    final = array(final,shape,'refreshed source')
    records = {}
    for i,name in enumerate(species):
        a,b = held[:,i],final[:,i]
        scale = max(math.fsum(dz*abs(a)), math.fsum(dz*abs(b)))
        difference = math.fsum(dz*abs(a-b))
        relative = difference/scale if scale else 0.
        if relative > tolerance:
            raise ValueError(f'{name} confirmation difference {relative:g} exceeds {tolerance:g}')
        records[name] = dict(held_enthalpy=h[i]*math.fsum(dz*a),
                             final_enthalpy=h[i]*math.fsum(dz*b),
                             absolute_enthalpy_difference=abs(h[i])*difference,
                             absolute_tendency_difference=difference, relative=relative,
                             gross_held_enthalpy=abs(h[i])*math.fsum(dz*abs(a)),
                             gross_final_enthalpy=abs(h[i])*math.fsum(dz*abs(b)))
    for stage in ('held','final'):
        key = 'gross_'+stage+'_enthalpy'
        total = math.fsum(r[key] for r in records.values())
        for r in records.values():
            r[stage+'_enthalpy_share'] = r[key]/total if total else 0.
    for r in records.values():
        r['above_1e_minus_3'] = max(r['held_enthalpy_share'],r['final_enthalpy_share']) > 1e-3
    return records


def run_pair(common, restore, solve_control, solve_forced, native_state, ion_solve, measure,
             *, confirmation_tolerance=0.05):
    """Run independent columns. B6 owns refresh scheduling, rollback and convergence.

    restore() constructs a fresh identical column. measure(pc) supplies signed,
    uv, custom (the native RHS callback readback), and conditions (a digest
    of the held inputs). solve_forced(pc,refresh) returns the final imposed
    source hash after its B6 confirmation. refresh(pc) returns full-grid
    tendency, loss frequency and applied_source_hash. No feedback write.
    """
    from .native_grid_ion_chain import state_digest
    start = time.monotonic()
    pc = restore()
    forced_pc = restore()
    if forced_pc is pc:
        raise ValueError('Control and forced column share an instance')
    if not np.array_equal(pc.wrk.usol,forced_pc.wrk.usol):
        raise ValueError('Initial neutral states differ')
    solve_control(pc)
    control = measure(pc)
    expected = (len(common['dz']),len(common['species']))
    if np.any(array(control['custom'],expected,'control custom tendency')):
        raise ValueError('Control has a custom source')
    control_elapsed = time.monotonic()-start
    history = deque(maxlen=2)
    refresh_count = 0
    def refresh(column):
        nonlocal refresh_count
        state = native_state(column)
        if column is not forced_pc:
            raise ValueError('Refresh used a different column')
        identity = state_digest(state)
        result = ion_solve(state,strict=True,sf_step=0.2)
        if identity != state_digest(state):
            raise ValueError('Ion driver mutated input state')
        tendency,frequency = source_on_grid(state,result,common['species'],
                            common['edges'],common['temperature'],identity)
        digest = applied_source_hash(tendency)
        history.append((identity,digest,tendency.copy()))
        refresh_count += 1
        return tendency,frequency,digest
    applied = solve_forced(forced_pc,refresh)
    forced = measure(forced_pc)
    if len(history)<2 or applied != history[-2][1]:
        raise ValueError('Missing refreshed ion source')
    if history[-1][0] != state_digest(native_state(forced_pc)):
        raise ValueError('Missing refresh at final forced state')
    held, final = history[-2][2],history[-1][2]
    confirmation = source_confirmation(common,held,final,confirmation_tolerance)
    readback=array(forced['custom'],expected,'forced custom tendency')
    if applied_source_hash(readback)!=applied:
        raise ValueError('Applied source differs from the native RHS readback')
    if not (control['conditions']==forced['conditions']==common['conditions']):
        raise ValueError('Pair conditions differ')
    values=pair_heat(common,control,forced)
    return dict(**values,applied_source_hash=applied,refreshes=refresh_count,
                confirmation=confirmation,confirmation_tolerance=confirmation_tolerance,
                control_seconds=control_elapsed,total_seconds=time.monotonic()-start)
