"""Ionizing stellar radiation in the current chemistry state."""
import numpy as np
import photochem_to_lower_profile as ad
from .thermal_fixed_point import FatalEvaluationError


def current_species_densities(pc, abundances):
    # The reaction budget prepares algebraic short-lived gases as well as the
    # evolved species. The selected gas only identifies the returned budget.
    pc.production_and_loss(pc.dat.species_names[pc.dat.np], abundances)
    if not np.array_equal(pc.wrk.usol, abundances):
        raise FatalEvaluationError('Preparation changed the live abundances')
    return pc.wrk.densities.T[:, :-1]


def live_radiation(pc, trial, diagnostics=None):
    names = list(pc.dat.species_names[:-2])
    current = dict(species=names, atoms=pc.dat.atoms_names, composition=pc.dat.species_composition,
                   planet_radius=pc.dat.planet_radius, planet_mass=pc.dat.planet_mass,
                   climate_edge_nm=trial.edge,
                   wavl=pc.dat.wavl, photon_flux=pc.var.photon_flux, diurnal_fac=pc.var.diurnal_fac,
                   photon_scale_factor=pc.var.photon_scale_factor, atol=pc.var.atol)
    for key in ('z', 'dz', 'temperature', 'edd'):
        current[key] = getattr(pc.var,key)
    abundances = pc.wrk.usol.copy()
    if not np.isfinite(abundances).all():
        raise FatalEvaluationError('Nonfinite live Photochem abundance')
    density = current_species_densities(pc, abundances)
    total = pc.wrk.density
    actinic = pc.wrk.amean_grd
    if not (np.all(np.isfinite(density)) and np.all(np.isfinite(total) & (total > 0))
            and np.all(np.isfinite(actinic) & (actinic >= 0))):
        raise FatalEvaluationError('Invalid prepared radiation or densities')
    current.update(density=density, total_density=total, pressure_hydro=pc.wrk.pressure_hydro,
                   amean=actinic)
    sol = pc.return_atmosphere(include_deep_atmosphere=False)
    counts = ad.species_element_counts(pc)
    particles = set(names[:pc.dat.np])
    mixes,tables = ad.survey_species(sol, counts, particles, len(total), trial.data_dir, pc.var.atol)
    wl, incident = trial.wl, trial.incident
    select = trial.response['beam_model'] == 'climate'
    mu, weights = trial.response['beam_mu'][select], trial.response['beam_weights'][select]
    flux = trial.beam_flux[select]
    edge = float(current['climate_edge_nm'])
    z = current['z']
    survey = ad.absorbed_energy_by_species(z,total,mixes,tables,counts,wl,flux,mu,weights,
                                          edge,set(ad.XRAY_COLUMN_ABSORBERS))
    excluded = ad.excluded_absorber_share(survey)
    mix = {k: sol[k] for k in ad.XRAY_COLUMN_ABSORBERS if k in sol and k in counts}
    eta = ad.photoelectron_heat_share(mix['He'][-1],mix['H2'][-1],mix['H'][-1],
                                      current['temperature'][-1],ad.HC_EV_NM/wl.min()+1)
    q_abs, _, record = ad.xray_deposit_in_column(z,total,mix,wl,flux,mu,weights,eta,
                      data_dir=trial.data_dir,deposit_edge_nm=edge,spectral_events=True)
    lo,hi,spectra = record['native_events']
    current.update(interval_lo_nm=lo,interval_hi_nm=hi,q_abs=q_abs)
    for (sp,channel,index,_),rate in spectra.items():
        if channel == 'ionization':
            current[f'radiation_{sp}_ionization_{index}'] = rate
    if diagnostics is not None:
        diagnostics.update(q_abs=q_abs.copy(), excluded_absorber_share=excluded,
                           ionizing_energy_unit='eV', ledger_closure=record['ledger_closure'])
    return current
