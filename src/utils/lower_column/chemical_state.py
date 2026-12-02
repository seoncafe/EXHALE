"""Signed native chemistry diagnostics and material transport in cm units."""
import math
import numpy as np

from . import neutral_chemical_heat as neutral


def equilibrium_reference(pc):
    """Capture the complete elemental prescription used for deep equilibrium.

    ``model_state`` omits this ChemEquiAnalysis reference vector. It is part
    of the physical composition even when metallicity and C/O are unity.
    """
    names = tuple(str(name) for name in pc.gdat.gas.atoms_names)
    values = np.array(pc.gdat.gas.molfracs_atoms_sun, dtype=float, copy=True)
    if (not names or len(set(names)) != len(names) or values.shape != (len(names),)
            or not np.all(np.isfinite(values)) or np.any(values < 0)
            or not np.isclose(np.sum(values), 1., rtol=0., atol=1e-12)):
        raise ValueError('Invalid equilibrium elemental reference')
    return dict(equilibrium_atom_names=np.array(names),
                equilibrium_reference_abundances=values)


def restore_equilibrium_reference(pc, reference):
    """Restore by atom name and verify the calculator's complete reference."""
    names = tuple(str(name) for name in reference['equilibrium_atom_names'])
    values = np.array(reference['equilibrium_reference_abundances'], dtype=float, copy=True)
    actual_names = tuple(str(name) for name in pc.gdat.gas.atoms_names)
    if (len(set(names)) != len(names) or set(names) != set(actual_names)
            or values.shape != (len(names),) or not np.all(np.isfinite(values))
            or np.any(values < 0) or not np.isclose(values.sum(), 1., rtol=0., atol=1e-12)):
        raise ValueError('Equilibrium elemental reference differs from active atoms')
    indexed = dict(zip(names, values))
    expected = np.array([indexed[name] for name in actual_names])
    pc.gdat.gas.molfracs_atoms_sun = expected
    actual = equilibrium_reference(pc)
    if not np.array_equal(actual['equilibrium_reference_abundances'], expected):
        raise ValueError('Restored equilibrium elemental reference differs')


def equilibrium_reference_identity(pc):
    """Name-ordered physical identity independent of native atom ordering."""
    reference = equilibrium_reference(pc)
    return dict(sorted((str(name), float(value)) for name, value in zip(
        reference['equilibrium_atom_names'], reference['equilibrium_reference_abundances'])))


def native_events(pc, state, mechanism):
    names = list(pc.dat.species_names[:-2])
    pc.production_and_loss(names[0], state)
    density = pc.wrk.densities.T[:, :-1]
    if not np.isfinite(density).all():
        raise ValueError('Nonfinite prepared material density')
    # clip_usol in the native RHS retains the sign of tiny densities.
    # Keep the actual mass-action result separately from the spectrum
    # of nonnegative physical event counts used by the ion model.
    eqs = list(pc.dat.reaction_equations)
    order = neutral.mechanism_equation_order(mechanism)
    events, stoich, photon, radiative, pairs = neutral.reaction_events(
        eqs, order, names, abs(density), pc.wrk.rx_rates)
    physical = events.copy()
    signed = events.copy()
    negative = density < 0
    for j, eq in enumerate(eqs):
        lhs, _ = neutral._sides(eq, '=>')
        for species, count in lhs.items():
            if species in ('hv', 'M'):
                continue
            where = negative[:, names.index(species)]
            physical[where,j] = 0
            if count % 2:
                signed[where,j] *= -1
    return names, (physical, stoich, photon, radiative, pairs), signed


def process_budget(pc, state, species):
    nz = len(pc.var.z)
    dims = (nz, len(species))
    net = np.empty(dims)
    proc = {name:np.zeros(dims) for name in (
        'rainout','condensation','evaporation','custom rate','hydrogen escape',
        'vertical transport','lower boundary flux','upper boundary flux','distributed source')}
    for i, sp in enumerate(species):
        pl = pc.production_and_loss(sp, state)
        net[:,i] = pl.net
        for sign, labels, array in ((1,pl.production_rx,pl.production),(-1,pl.loss_rx,pl.loss)):
            for j,label in enumerate(labels):
                if label in proc:
                    proc[label][:,i] += sign*array[:,j]
                elif '=>' not in label:
                    raise ValueError('Unknown Photochem process ' + label)
    if not np.isfinite(net).all():
        raise ValueError('Nonfinite native species residual')
    dz = pc.var.dz
    # The transport operator has zero exterior face flux. External boundary
    # exchange, including the fixed-pressure constraint, is a separate RHS.
    internal = np.vstack([np.zeros(dims[1]), -np.cumsum(proc['vertical transport']*dz[:,None],axis=0)])
    scale = np.sum(abs(proc['vertical transport'])*dz[:,None],axis=0)
    boundary = internal.copy()
    boundary[0] = proc['lower boundary flux'][0]*dz[0]
    boundary[-1] = -proc['upper boundary flux'][-1]*dz[-1]
    return dict(rhs_reported=net, face_flux=boundary,
                internal_flux_top_roundoff=internal[-1], transport_gross=scale,
                **{'process_'+k.replace(' ','_'):v for k,v in proc.items()})


def snapshot(pc, mech, edge):
    """Reaction identities and the live gas-giant state at this boundary."""
    from pathlib import Path
    import yaml
    mechanism = yaml.safe_load(Path(mech).read_bytes())
    u = pc.wrk.usol.copy()
    names, (_, stoich, photon, radiative, pairs), _ = native_events(pc, u, mechanism)
    result = dict(species=np.array(names), stoich=stoich, photon=photon, radiative=radiative,
                  pairs=np.array(pairs,dtype=int), photonums=pc.dat.photonums,
                  equations=np.array(pc.dat.reaction_equations), climate_edge_nm=edge,
                  mechanism=mechanism, atoms=pc.dat.atoms_names, composition=pc.dat.species_composition,
                  wavl=pc.dat.wavl, diurnal_fac=pc.var.diurnal_fac,
                  photon_scale_factor=pc.var.photon_scale_factor, usol=u)
    for group, fields in pc.model_state().to_dict().items():
        if group in ('gas_giant','photochem'):
            for key,value in fields.items():
                if isinstance(value,dict):
                    for sp,v in value.items():
                        result[f'state_{group}_{key}_{sp}'] = np.asarray(v)
                else:
                    result[f'state_{group}_{key}'] = np.asarray(value)
    result.update(equilibrium_reference(pc))
    return result


def measurement(s, pc):
    """Signed gas events, above-edge photolysis, native RHS and boundary fluxes."""
    from pathlib import Path
    from .photolysis_rates import photolysis_bands, divide_crossing_bin
    state = pc.wrk.usol.copy()
    names, _, signed = native_events(pc,state,s['mechanism'])
    processes = process_budget(pc,state,names)
    spec = dict(s, amean=pc.wrk.amean_grd, photon_flux=pc.var.photon_flux, prates=pc.wrk.prates)
    bands, _ = photolysis_bands(spec,Path(s['data_dir'])/'xsections')
    uv = divide_crossing_bin(spec,bands,s['stellar_path'])[1]
    parents = [names.index(s['equations'][i-1].split(' + ')[0]) for i in s['photonums']]
    uv *= pc.wrk.densities[parents].T
    return dict(usol=state,total=pc.wrk.density.copy(),signed=signed,uv=uv,**processes)


def runtime(pc,args,mech,thermo,data_dir,stellar_path,climate):
    """Restore the live control of this trial in a new dedicated native atmosphere."""
    from pathlib import Path
    from types import SimpleNamespace
    from photochem.extensions.gasgiants import EvoAtmosphereGasGiant
    import photochem_clima_data
    from . import atmospheric_transport
    from .atmospheric_boundaries import imposed_boundaries
    from .ionizing_radiation import TrialRadiation
    import photochem_to_lower_profile as ad

    state = pc.model_state()
    # The adapter attaches retry provenance outside GasGiantState. Capture an
    # owned sequence so every restored column retains the original solve record.
    retries = list(ad.steady_state_retries(pc))
    reference = equilibrium_reference(pc)
    bc = imposed_boundaries(pc)
    fields = {k:getattr(pc.var,k) for k in
              ('photon_scale_factor','diurnal_fac','atol','rtol','nsteps_before_conv_check')}
    # Task A's run_frozen_ion_state capped max_dt so Photochem could test history before its equilibrium_time cutoff.
    strict_max_dt = min(pc.var.max_dt, 1e12)
    target_pressure = pc.var.toa_pressure_maintenance.target_pressure
    data = Path(data_dir or Path(photochem_clima_data.__file__).parent/'data')
    s = snapshot(pc,mech,climate['shortwave_first_edge_nm'])
    s.update(data_dir=data, stellar_path=Path(stellar_path), dz=pc.var.dz, z=pc.var.z,
             planet_mass=pc.dat.planet_mass, planet_radius=pc.dat.planet_radius,
             atoms=np.array(pc.dat.atoms_names))
    source = ad.FACE_RADIATION
    irradiation = TrialRadiation.from_adapter(args,data,stellar_path,climate,
            source['face'],source['geometry'],source['wl'],source['F0'])
    def restore():
        fresh = EvoAtmosphereGasGiant(str(mech),str(stellar_path),pc.dat.planet_mass,
             pc.gdat.planet_radius,nz=pc.var.nz,P_ref=pc.gdat.P_ref,
             solar_zenith_angle=args.zenith,thermo_file=str(thermo),data_dir=str(data))
        fresh.var.max_dt = strict_max_dt
        restore_equilibrium_reference(fresh, reference)
        fresh.initialize_from_state(state)
        restore_equilibrium_reference(fresh, reference)
        for name,value in fields.items():
            setattr(fresh.var,name,value)
        fresh.steady_state_retries = list(retries)
        fresh.gdat.verbose = False
        fresh.var.toa_pressure_maintenance.target_pressure = target_pressure
        fresh.var.toa_pressure_maintenance.enabled = False
        for i,name in enumerate(fresh.dat.species_names[:fresh.dat.nq]):
            if bc['upper_type'][i] == 2:
                fresh.set_upper_bc(name,bc_type='flux',flux=float(bc['upper_flux'][i]))
        actual = imposed_boundaries(fresh)
        for k,value in actual.items():
            if not np.array_equal(value,bc[k]):
                raise ValueError('Restored imposed boundary differs: '+k)
        return fresh
    return SimpleNamespace(snapshot=s,restore=restore,measurement=measurement,
                           extract=atmospheric_transport,native_state=irradiation.native_state)
