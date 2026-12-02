"""Native inputs to the step-2 fixed-state solver, bottom layer first.

Return photon counts and their first energy moments without merging native
altitude layers. Use the local photoabsorption solution below Clima's edge
and Photochem's actinic field above it. Electron density sets the caller's Spencer-Fano input.
"""
from pathlib import Path
import numpy as np
from .stellar_deposition import live_radiation
from dataclasses import dataclass
from types import MappingProxyType
import photochem_to_lower_profile as ad
from .photolysis_rates import bin_average
from .thermal_fixed_point import FatalEvaluationError

ENERGY_BINS = np.geomspace(10.,1500.,49)


def vertical_transport_time(z, pressure, kzz, mass_loss_rate, radius, mass_density):
    """Transport time [s] of each layer, the shorter of eddy mixing over a
    pressure scale height, H^2/K_zz, and advection by the escape flow over
    it, H/v.  H = -1/(d ln p/dz) on the layer grid; v = Mdot/(4 pi r^2 rho),
    the radial speed that carries the total escape rate Mdot [g/s] through
    the sphere of radius r [cm] at mass density rho [g cm^-3]."""
    scale_height = -1./np.gradient(np.log(pressure), z)
    velocity = mass_loss_rate/(4*np.pi*radius*radius*mass_density)
    return np.minimum(scale_height*scale_height/kzz, scale_height/velocity)


def layer_photons(s, response, data_dir, wavelengths, stellar_path):
    lo, hi = s['interval_lo_nm'], s['interval_hi_nm']
    mid = (lo+hi)/2
    wl = response['wavelength_nm']
    grid = ad.sample_cells(wavelengths)
    parent = np.searchsorted(grid,mid)-1
    edge = float(s['climate_edge_nm'])
    thick = np.zeros((len(s['z']), len(lo)))
    names = list(s['species'])
    for sp in ad.XRAY_COLUMN_ABSORBERS:
        if sp not in names:
            continue
        tab = ad.channel_cross_sections(sp, data_dir)
        ch = ad.absorber_channels(sp,tab,mid,lo,hi,edge,
                 hold_max=float(np.max(np.diff(grid)[:len(wl)])))
        thick += (np.maximum(s['density'][:,names.index(sp)],0)*s['dz'])[:,None]*ch['absorption']
    above = np.vstack([np.cumsum(thick[::-1],axis=0)[-2::-1],np.zeros(len(lo))])
    flux = np.zeros_like(thick)
    for b in np.flatnonzero(response['beam_model']=='climate'):
        mu = response['beam_mu'][b]
        tau = thick/mu
        mean = np.divide(-np.expm1(-tau),tau,out=np.ones_like(tau),where=tau>0)
        flux += response['beam_weights'][b]*np.exp(-above/mu)*mean*response['consumed_energy_flux'][b,parent]
    low = hi<=edge
    photons = flux[:,low]*((hi-lo)*mid/ad.HC_ERG_NM)[low]
    # Check the independent reconstruction against all absorbed energy.
    q = (flux[:,low]*((hi-lo)[low])*thick[:,low]).sum(axis=1)/s['dz']
    if not np.allclose(q, s['q_abs'],rtol=1e-9, atol=1e-50):
        raise FatalEvaluationError('Layer radiation disagrees with adapter deposition')
    wav = s['wavl']
    high = (wav[1:]>edge) & (wav[:-1]<370.)
    # The short native bin crossing the edge keeps its native photon energy.
    # Split its contribution with the spectrum the Photochem solver read.
    lo2,hi2 = np.maximum(wav[:-1][high],edge),np.minimum(wav[1:][high],370.)
    full = s['photon_flux'][high]
    star = np.loadtxt(stellar_path,skiprows=1)
    fractions = np.ones_like(full)
    for j,(a,b,u,v) in enumerate(zip(wav[:-1][high],wav[1:][high],lo2,hi2)):
        if (u,v)!=(a,b):
            knots=np.unique([a,u,v,b])
            energy = bin_average(knots,star[:,0],star[:,1])*np.diff(knots)
            fractions[j] = energy[(knots[:-1]>=u)&(knots[1:]<=v)].sum()/energy.sum() if energy.sum() else 0.
    high_flux = s['amean'][:,high]*(full*fractions*s['diurnal_fac']*s['photon_scale_factor'])
    return dict(lambda_lo=np.r_[lo[low],lo2],lambda_hi=np.r_[hi[low],hi2],
                photon_flux=np.column_stack([photons,high_flux]))



@dataclass(frozen=True)
class TrialRadiation:
    wl: np.ndarray
    incident: np.ndarray
    beam_flux: np.ndarray
    response: object
    face: object
    data_dir: Path
    stellar_path: Path
    edge: float
    phi_h: float
    phi_he: float

    @classmethod
    def from_adapter(cls,args,data_dir,stellar_path,climate,face,geometry,wl,F0):
        def fixed(value):
            a = np.array(value,copy=True)
            a.setflags(write=False)
            return a
        select = wl < ad.WIND_FACE_TAU_LAMBDA_MAX_NM
        models = ['climate','photochem']
        mu = fixed(np.concatenate([geometry[m+'_mu'] for m in models]))
        flux = fixed(ad.wfr.transmitted_energy_flux(face,wl,F0,mu))
        response = MappingProxyType(dict(wavelength_nm=fixed(wl[select]),beam_mu=mu,
            beam_model=fixed([m for m in models for _ in geometry[m+'_mu']]),
            beam_weights=fixed(np.concatenate([geometry[m+'_beam'] for m in models])),
            consumed_energy_flux=fixed(flux[:,select])))
        return cls(fixed(wl),fixed(F0),flux,response,
            MappingProxyType({k:fixed(face[k]) for k in ('hi','lo','tau')}),
            Path(data_dir),Path(stellar_path),float(climate['shortwave_first_edge_nm']),
            float(args.trial_flux_H),float(args.trial_flux_He))

    def native_state(self,pc,start=0,*,electron_density=None,diagnostics=None,trial=None):
        s = live_radiation(pc,self,diagnostics)
        if trial is not None:
            trial.radiation_reference(pc,s)
        if type(start) is not int or not 0 <= start < len(s['z']):
            raise FatalEvaluationError('Invalid first ion layer')
        local_flux = layer_photons(s,self.response,self.data_dir,self.wl,self.stellar_path)
        face = self.face
        E=ad.HC_EV_NM/((s['interval_lo_nm']+s['interval_hi_nm'])*.5)
        i=np.searchsorted(ENERGY_BINS,E,side='right')-1
        stellar={}
        for name in s:
            if not (name.startswith('radiation_') and '_ionization_' in name and not name.endswith('_binding_eV')):
                continue
            sp=name.split('_')[1]
            rate=s[name][start:]
            if np.any(rate[:,(i<0)|(i>=48)]):
                raise FatalEvaluationError('Absorbed photons outside energy groups')
            dest=stellar.setdefault(sp,{k:np.zeros((rate.shape[0],48)) for k in ('rate','energy')})
            for b in np.unique(i[(i>=0)&(i<48)]):
                dest['rate'][:,b]+=rate[:,i==b].sum(axis=1)
                dest['energy'][:,b]+=(rate[:,i==b]*E[i==b]).sum(axis=1)
        mechanism_species=list(s['species'])
        den=s['density']
        nz=len(den)
        densities={}
        for j,name in enumerate(mechanism_species):
            if name.endswith('aer'):
                continue
            if np.any(den[:,j] < -s['atol']*s['total_density']):
                raise FatalEvaluationError('Gas density below the solver tolerance '+name)
            densities[name]=np.maximum(0.,den[start:,j])
        # Compute gas mass directly from the captured elemental inventory.
        masses=np.array([ad.sch.ATOMIC_WEIGHT[a] for a in s['atoms']])
        mol_mass=masses @ s['composition'][:,:len(mechanism_species)]
        gas=np.array([not n.endswith('aer') for n in mechanism_species])
        rho=den[:,gas] @ mol_mass[gas] * ad.sch.MAMU
        r=s['planet_radius']+s['z']
        mdot = self.phi_h + self.phi_he
        if not np.isfinite(mdot) or mdot <= 0:
            raise FatalEvaluationError('Expected positive total escape rate for this column')
        time=vertical_transport_time(s['z'],s['pressure_hydro'],s['edd'],mdot,r,rho)
        dz=s['dz']
        ne = np.zeros(nz) if electron_density is None else np.asarray(electron_density)
        if ne.dtype.kind not in 'fiu' or ne.shape != (nz,) or not np.all(np.isfinite(ne) & (ne >= 0)):
            raise FatalEvaluationError('Expected finite nonnegative electron densities on the full grid')
        if not np.all(np.isfinite(time) & (time > 0)):
            raise FatalEvaluationError('Invalid native transport time')
        return dict(z_edges=np.r_[s['z']-.5*dz,s['z'][-1]+.5*dz[-1]][start:],
                    T=s['temperature'][start:],neutral_densities=densities,
                    transport_time=time[start:],stellar_ionization=stellar,
                    electron_density=ne[start:].astype(float, copy=True),wind_tau=dict(lambda_lo=face['lo'],lambda_hi=face['hi'],tau=face['tau']),
                    level_flux=dict(local_flux,photon_flux=local_flux['photon_flux'][start:]))
