"""SUPERSEDED by column_ion_chain_heating.py (direct linear solve of the
photon recycling, non-local 58.4 nm transfer, the review corrections);
kept only for tests/test_column_ion_chain_heating.py, which checks that
the new driver reproduces this fixed point in the pure-He case.

Model B on a column (DESIGN rev8): the heat, ion sources and neutral
tendencies of the photons the wind transmits, with the photons the column
itself emits transferred and re-absorbed.

Per node: B1 (photoelectron yields) -> B5 (He excitation fates, Penning
ions) -> B2 (ion kinetics, Codex's solver; the stand-in until it arrives)
-> B3 (Hess heat at 0 K, emitted photons) ; then B3a transfers the emitted
photons over the column and the absorbed ones are new injections at their
nodes.  The outer iteration (B2 <-> B3a) is a numerical iteration (no
contraction claimed): it stops when the injected photon rates change by
less than `tol` of the primary injection, else it refuses.

Local ledger at every node [eV cm^-3 s^-1]:
  absorbed photon power (stellar + column photons)
    = direct heat + chain heat + He-excitation heat
      + photon power emitted at the node (all of it)
      + 0 K enthalpy change of the neutrals
      + other excitation energy recorded (H, H2 electronic)
      + record closure and threshold offsets (listed)
and over the column the emitted minus absorbed photon power equals the
three boundary terms (to the wind, to space, to the bottom).
"""
import numpy as np

from . import data_tables as dt
from . import photoelectron_yields as b1
from . import reaction_energy as b3
from . import slab_photon_transfer as b3a
from . import helium_excitation as b5


def _add(d, k, v):
    d[k] = d.get(k, 0.0) + v


class ColumnHeIonChain:
    """Inputs (bottom to top, one value per layer):
    dz [cm], n [{species: cm^-3}], T [K];
    absorbers: {species: (wavelength nm, photoabsorption, photoionisation)}
      cross sections [cm^2] used for the column's own photons;
    primary_ion: {absorber: (ion, fragments)} of the photoionisation
      channel (non-dissociative unless F3 data say otherwise);
    tau_wind(E_eV): optical depth of the wind above the face;
    electron_quenching, photoionization_excited: B5 inputs (explicit);
    solve_ion_kinetics, species, reactions, photochemical_rates: B2.
    """

    def __init__(self, dz, n, T, absorbers, primary_ion, tau_wind,
                 electron_quenching, photoionization_excited,
                 solve_ion_kinetics, species, reactions,
                 photochemical_rates=None, sf_solutions=None,
                 penning_ionization_fraction=1.0, strict=True):
        self.dz = np.asarray(dz, dtype=float)
        self.n = n
        self.T = np.asarray(T, dtype=float)
        self.absorbers = absorbers
        self.primary_ion = primary_ion
        self.tau_wind = tau_wind
        self.eq = electron_quenching
        self.pi_exc = photoionization_excited
        self.solve = solve_ion_kinetics
        self.species = species
        self.reactions = reactions
        self.pr = photochemical_rates or {}
        self.sf = sf_solutions
        self.f_ion = penning_ionization_fraction
        self.strict = strict
        self.h0 = dt.enthalpies_of_formation_0K()
        self.rx_energy = {r['id']: r for r in reactions}
        self.nz = self.dz.size

    # --- opacity of the column's own photons --------------------------
    def kappa(self, E_eV):
        """{absorber: kappa [cm^-1] per layer} at photon energy E."""
        lam = dt.HC_EV_NM/E_eV
        out = {}
        for sp, (wl, s_abs, s_ion) in self.absorbers.items():
            sig = float(np.interp(lam, wl, s_abs, left=0.0, right=0.0))
            out[sp] = np.array([self.n[j].get(sp, 0.0) for j in
                                range(self.nz)])*sig
        return out

    def ionization_share(self, sp, E_eV):
        wl, s_abs, s_ion = self.absorbers[sp]
        lam = dt.HC_EV_NM/E_eV
        a = float(np.interp(lam, wl, s_abs, left=0.0, right=0.0))
        i = float(np.interp(lam, wl, s_ion, left=0.0, right=0.0))
        return i/a if a > 0.0 else 0.0

    # --- one node ------------------------------------------------------
    def node_injections(self, j, photons):
        """B1 + B5 at node j for absorbed photons [(absorber, E, rate)].
        Returns sources, neutral changes, heat and ledger terms."""
        L = dict(absorbed=0.0, direct_heat=0.0, chemical=0.0,
                 other_excitation=0.0, closure=0.0, threshold_offset=0.0,
                 photodissociation_or_unassigned=0.0)
        cat, an, neu, he = {}, {}, {}, {}
        sol = self.sf[j]
        for sp, E, rate in photons:
            L['absorbed'] += rate*E
            f_i = self.ionization_share(sp, E)
            if f_i < 1.0:
                # photodissociation / unassigned channel: Photochem's own
                # photolysis (B6), not this ledger's heat
                L['photodissociation_or_unassigned'] += rate*(1.0 - f_i)*E
            r_i = rate*f_i
            if r_i == 0.0:
                continue
            ion, frags = self.primary_ion[sp]
            y = b1.yields_per_photon(sol, E, sp, ion, frags, self.h0)
            for k, v in y['cations'].items():
                _add(cat, k, r_i*v)
            for k, v in y['anions'].items():
                _add(an, k, r_i*v)
            for k, v in y['neutrals'].items():
                _add(neu, k, r_i*v)
            for k, v in y['he_levels'].items():
                _add(he, k, r_i*v)
            L['direct_heat'] += r_i*y['direct_heat']
            L['chemical'] += r_i*y['W_prim'] + r_i*y['ionization_energy'] \
                + r_i*y['chemical_energy'] + r_i*y['threshold_offset']
            exc = y['excitation_energy']
            L['other_excitation'] += r_i*(exc['E_exc_H'] +
                                          exc['E_exc_H2_singlet'] +
                                          exc['E_exc_H2_triplet_bound'] +
                                          exc['E_exc_H_from_H2'])
            L['he_excitation_record'] = L.get('he_excitation_record', 0.0) + \
                r_i*(exc['E_exc_He_singlet'] + exc['E_exc_He_triplet'] +
                     exc['E_He23S_out'])
            L['closure'] += r_i*y['closure']*max(y['E_pe'], 0.0)
        return cat, an, neu, he, L


def he_level_production(he_counts):
    """B5 level production [cm^-3 s^-1] from the Spencer-Fano counts:
    every triplet cascades to 2^3S; singlet n >= 3 routed with 2^1P
    (resonance line, stated approximation of helium_excitation)."""
    return {'2^3S': he_counts.get('N_He_2_3S', 0.0)
            + he_counts.get('N_He_2_3P', 0.0)
            + he_counts.get('N_He_triplet_n3plus', 0.0),
            '2^1S': he_counts.get('N_He_2_1S', 0.0),
            '2^1P': he_counts.get('N_He_2_1P', 0.0)
            + he_counts.get('N_He_singlet_n3plus', 0.0)}


HE_CASCADE_NOTE = ('He level energies above the level the cascade ends in'
                   ' (2^3S for triplets; 2^1P for singlets n >= 3) leave as'
                   ' cascade photons, recorded, not transferred')


def run_column(col, stellar_photons, tol=1e-10, max_iterations=200,
               photon_bins=None):
    """Iterate B1-B5-B2-B3 per node with B3a over the column.

    stellar_photons[j]: [(absorber, E [eV], rate [photons cm^-3 s^-1])]
    absorbed at node j from the transmitted stellar field.
    Returns dict(nodes=[...], boundary=..., iterations, converged)."""
    nz = col.nz
    ne_prev = np.zeros(nz)
    column_photons = [[] for _ in range(nz)]
    prev_total = None
    primary = sum(r*1.0 for j in range(nz) for _, _, r in stellar_photons[j])
    two_y, two_n = dt.two_photon_spectrum()
    for it in range(1, max_iterations + 1):
        nodes = []
        emissions = {}          # E [eV] -> emission rate per layer
        boundary = dict(to_wind=0.0, to_space=0.0, to_bottom=0.0,
                        line_up=0.0, line_down=0.0, branch_206um=0.0)
        for j in range(nz):
            photons = list(stellar_photons[j]) + column_photons[j]
            cat, an, neu, he, L = col.node_injections(j, photons)
            T = float(col.T[j])
            # B5 at the node
            prod = he_level_production(he)
            E3S, E1S, E1P = (b5.E_LEVEL[k] for k in ('2^3S', '2^1S', '2^1P'))
            level_energy = prod['2^3S']*E3S + prod['2^1S']*E1S + \
                prod['2^1P']*E1P
            cascade = L.get('he_excitation_record', 0.0) - level_energy
            nd = col.n[j]
            kc = col.kappa(E1P)
            kc584 = sum(v[j] for s, v in kc.items() if s != 'He')
            NHe_above = float(sum(col.n[i].get('He', 0.0)*col.dz[i]
                                  for i in range(j + 1, nz))
                              + 0.5*col.n[j].get('He', 0.0)*col.dz[j])
            NHe_below = float(sum(col.n[i].get('He', 0.0)*col.dz[i]
                                  for i in range(j))
                              + 0.5*col.n[j].get('He', 0.0)*col.dz[j])
            fates = b5.level_fates(prod, nd, T, ne_prev[j], col.eq,
                                   col.pi_exc, (NHe_above, NHe_below),
                                   kc584, f_ion=col.f_ion,
                                   strict=col.strict)
            # Penning events: the level energy acts like an absorbed photon
            L5 = dict(heat=fates['quench_heat'] + fates['nonionizing_heat'])
            for (lev, sp), rate in fates['penning_ions'].items():
                y = b1.yields_per_photon(col.sf[j], b5.E_LEVEL[lev], sp,
                                         sp + '+', (), col.h0)
                for k, v in y['cations'].items():
                    _add(cat, k, rate*v)
                for k, v in y['anions'].items():
                    _add(an, k, rate*v)
                for k, v in y['neutrals'].items():
                    _add(neu, k, rate*v)
                L['direct_heat'] += rate*y['direct_heat']
                L['chemical'] += rate*(y['W_prim'] + y['ionization_energy']
                                       + y['chemical_energy']
                                       + y['threshold_offset'])
                L['closure'] += rate*y['closure']*max(y['E_pe'], 0.0)
            # B2
            res = col.solve(cation_sources=cat, anion_sources=an,
                            neutral_densities=nd, temperature_K=T,
                            species=col.species, reactions=col.reactions,
                            photochemical_rates=col.pr)
            if not res.converged:
                raise RuntimeError('B2 refused at node %d: %s'
                                   % (j, res.refusal_reason))
            ne_prev[j] = res.electron_density
            ch = b3.chain_heat_at_node(res.reaction_rates, col.rx_energy, T,
                                       col.h0)
            for rid, rate, Eph in ch['photon_lines']:
                emissions.setdefault(round(Eph, 6), np.zeros(nz))[j] += rate
            # B5 photons handed to B3a: M1 and two-photon continuum
            emissions.setdefault(round(E3S, 6), np.zeros(nz))[j] += \
                fates['photon_M1']
            for y_, nphot in zip(two_y, two_n):
                emissions.setdefault(round(y_*E1S, 6), np.zeros(nz))[j] += \
                    fates['two_photon_decays']*nphot
            # 58.4 nm absorbed by the continuum at the node: new injections
            shares = {s: v[j]/kc584 for s, v in kc.items()
                      if s != 'He' and kc584 > 0}
            boundary['line_up'] += fates['line_escape_up']*E1P*col.dz[j]
            boundary['line_down'] += fates['line_escape_down']*E1P*col.dz[j]
            boundary['branch_206um'] += fates['branch_206um']*(E1P - E1S) \
                * col.dz[j]
            tend = dict(neu)
            for k, v in res.neutral_tendencies.items():
                _add(tend, k, v)
            node = dict(L=L, L5=L5, fates=fates, cascade=cascade,
                        chain=ch, b2=res, tendencies=tend,
                        line_continuum=[(s, E1P, fates['line_continuum_absorbed']
                                         * f) for s, f in shares.items()])
            nodes.append(node)
        # B3a: transfer every emitted energy over the column
        new_photons = [[] for _ in range(nz)]
        for j, node in enumerate(nodes):
            new_photons[j].extend(node['line_continuum'])
        for E, em in emissions.items():
            if not np.any(em > 0):
                continue
            kap = col.kappa(E)
            ktot = sum(kap.values())
            tr = b3a.transfer_emission(em, col.dz, ktot, col.tau_wind(E))
            for k in ('to_wind', 'to_space', 'to_bottom'):
                boundary[k] += tr[k]*E
            sh = b3a.absorber_split(kap)
            for j in range(nz):
                for s, f in sh.items():
                    if tr['absorbed'][j]*f[j] > 0.0:
                        new_photons[j].append((s, E, tr['absorbed'][j]*f[j]))
        total = sum(r for ph in new_photons for _, _, r in ph)
        column_photons = new_photons
        if prev_total is not None and \
                abs(total - prev_total) <= tol*max(primary, 1e-300):
            return dict(nodes=nodes, boundary=boundary, iterations=it,
                        converged=True, emissions=emissions)
        prev_total = total
    raise RuntimeError('column photon iteration did not converge in %d'
                       ' iterations (numerical coupling refusal)'
                       % max_iterations)


def node_ledger(node, h0):
    """Energy ledger of one node [eV cm^-3 s^-1]:
      absorbed = direct heat + chain heat + B5 heat (quenching,
                 non-ionizing de-excitation)
                 + photons emitted at the node (all: radiative
                   recombination and attachment, He M1, two-photon, 58.4 nm
                   escaping or absorbed by the continuum, 2.06 um)
                 + 0 K enthalpy change of the neutrals (injections and B2)
                 + other: H and H2 electronic excitation, He cascade
                   photons, photodissociation/unassigned absorption,
                   Spencer-Fano record closure.
    The ion formation energy of the injections (and of the Penning ions,
    which carry the He level energy) is released by the chain into heat,
    photons and neutral enthalpy, so it appears only through those terms;
    the residual is the B2 steady-state remainder plus numerical error."""
    L, L5, f, ch = node['L'], node['L5'], node['fates'], node['chain']
    e5 = f['energy']
    photons = (ch['photon_power'] + e5['photon_M1'] + e5['two_photon']
               + e5['line_escape'] + e5['line_continuum'] + e5['photon_206um'])
    heat = L['direct_heat'] + ch['heat'] + L5['heat']
    neutral = b3.neutral_enthalpy_change(node['tendencies'], h0)
    other = (L['other_excitation'] + node['cascade']
             + L['photodissociation_or_unassigned'] + L['closure'])
    terms = dict(absorbed=L['absorbed'], heat=heat, photons=photons,
                 neutral_enthalpy=neutral, other=other)
    terms['residual'] = L['absorbed'] - heat - photons - neutral - other
    return terms
