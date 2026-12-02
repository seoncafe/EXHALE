"""Conservative warm number densities on a changed native altitude grid.

Altitude is measured from the fixed Photochem planet radius. Native species
columns are planar integrals n dz. The warm transfer preserves their overlap;
newly exposed top intervals use the native hydrostatic extension as a guess.
This is initialization, not a new stationary physical constraint. The fixed
PressureBC and integrated spherical upper flux remain physical constraints.
"""
import math
import numpy as np
from .thermal_fixed_point import FatalEvaluationError


def native_edges(z, dz):
    z, dz = np.asarray(z, dtype=float), np.asarray(dz, dtype=float)
    if (z.ndim != 1 or z.size < 2 or dz.shape != z.shape or
            not np.all(np.isfinite(z)) or not np.all(np.isfinite(dz)) or
            np.any(dz <= 0) or np.any(np.diff(z) <= 0)):
        raise FatalEvaluationError('invalid native layer coordinates')
    lower, upper = z-dz/2, z+dz/2
    if not np.allclose(upper[:-1], lower[1:], rtol=0., atol=1e-6):
        raise FatalEvaluationError('native faces have a gap or overlap')
    return np.r_[lower[0], upper]


def conservative_density(old_z, old_dz, old_usol, new_z, new_dz, extension_usol):
    """Preserve each signed species column in overlapping native layers.

    Returns densities and separate overlap, lost-domain, and added-domain
    column integrals. No conservation claim is made for newly exposed volume
    or for constrained bottom densities subsequently imposed by Photochem.
    """
    old, new = native_edges(old_z, old_dz), native_edges(new_z, new_dz)
    u, extension = np.asarray(old_usol, dtype=float), np.asarray(extension_usol, dtype=float)
    if (u.ndim != 2 or u.shape[1] != len(old)-1 or
            extension.shape != (u.shape[0], len(new)-1) or
            not np.all(np.isfinite(u)) or not np.all(np.isfinite(extension))):
        raise FatalEvaluationError('invalid warm density dimensions or values')
    overlap = np.maximum(0., np.minimum(new[1:, None], old[None, 1:]) -
                         np.maximum(new[:-1, None], old[None, :-1]))
    covered_new = np.sum(overlap, axis=1)
    covered_old = np.sum(overlap, axis=0)
    widths = np.diff(new)
    missing = np.maximum(0., widths-covered_new)
    overlap_columns = u @ overlap.T
    added_columns = extension*missing[None, :]
    remapped = (overlap_columns+added_columns)/widths[None, :]
    source_overlap = np.array([math.fsum(row*covered_old) for row in u])
    destination_overlap = np.array([math.fsum(row) for row in overlap_columns])
    scale = np.array([math.fsum(abs(row)*covered_old) for row in u])
    tolerance = (1e-12+64*np.finfo(float).eps)*scale
    if np.any(abs(destination_overlap-source_overlap) > tolerance):
        raise FatalEvaluationError('warm species column transfer does not conserve overlap')
    diagnostic = dict(overlap_source_column=source_overlap,
                      overlap_destination_column=destination_overlap,
                      lost_column=u @ np.maximum(0., np.diff(old)-covered_old),
                      added_column=np.sum(added_columns, axis=1),
                      overlap_error=destination_overlap-source_overlap,
                      uncovered_width_cm=missing)
    return np.asfortranarray(remapped), diagnostic


def make_moving_restore(restore, grid, *, chemistry, previous_grid=None,
                        target_top_cm=None, previous_top_cm=None):
    """Return a fresh-atmosphere factory accepting ``warm_state=old_usol``.

    ``restore`` defines the physical BCs and their reference top area. ``grid``
    contains native target nodes and T(z), Kzz(z). ``previous_grid`` describes
    the warm state's actual old grid when it differs from restore's grid.
    The parent must check the attained face pressure and T(p) after solving;
    TOA_alt is a top FACE altitude, while native pressure arrays are centered.
    Pass target_top_cm and previous_top_cm from native var.top_atmos to avoid
    losing its last floating-point bit by reconstructing a face from centers.
    """
    diagnostics = []
    def create(*, warm_state=None):
        pc = restore()
        chemistry.require_dedicated(pc)
        original = chemistry.native_boundary(pc)
        radius = float(pc.dat.planet_radius)
        reference_top = float(pc.var.top_atmos)
        if not np.isfinite(radius) or radius <= 0:
            raise FatalEvaluationError('invalid planet radius for upper flux conservation')
        pc.destroy_stepper()
        pc.clear_press_temp_edd_profile()
        pc.var.toa_pressure_maintenance.enabled = False
        if previous_grid is not None:
            previous_top = float(previous_top_cm if previous_top_cm is not None else
                                 native_edges(previous_grid.fields['z'], previous_grid.fields['dz'])[-1])
            if previous_top != pc.var.top_atmos:
                pc.update_vertical_grid(TOA_alt=previous_top)
            for key in ('z', 'dz'):
                if not np.array_equal(getattr(pc.var, key), previous_grid.fields[key]):
                    raise FatalEvaluationError('previous warm geometry differs from native ' + key)
            pc.set_temperature(np.array(previous_grid.fields['temperature'], copy=True))
            pc.var.edd = np.array(previous_grid.fields['edd'], copy=True)
        if warm_state is not None:
            u = np.array(warm_state, dtype=float, copy=True, order='F')
            if u.shape != pc.wrk.usol.shape or not np.all(np.isfinite(u)):
                raise FatalEvaluationError('warm state differs from previous native dimensions')
            pc.initialize_robust_stepper(u)
            pc.destroy_stepper()
        pc.production_and_loss(str(pc.dat.species_names[0]), pc.wrk.usol.copy())
        old_z, old_dz = pc.var.z.copy(), pc.var.dz.copy()
        old_u = pc.wrk.usol.copy()
        target_edges = native_edges(grid.fields['z'], grid.fields['dz'])
        if abs(target_edges[0]-float(pc.var.bottom_atmos)) > 1e-6:
            raise FatalEvaluationError('moving grid changed the physical lower altitude')
        target_top = float(target_edges[-1] if target_top_cm is None else target_top_cm)
        if not np.isfinite(target_top) or abs(target_top-target_edges[-1]) > 1e-6:
            raise FatalEvaluationError('target TOA altitude differs from the prescribed top face')
        if target_top != pc.var.top_atmos:
            pc.update_vertical_grid(TOA_alt=target_top)
        for key in ('z', 'dz'):
            if not np.array_equal(getattr(pc.var, key), grid.fields[key]):
                raise FatalEvaluationError('target geometry differs from native ' + key)
        guess, transfer = conservative_density(old_z, old_dz, old_u, pc.var.z, pc.var.dz,
                                                pc.wrk.usol.copy())
        pc.destroy_stepper()
        pc.set_temperature(np.array(grid.fields['temperature'], copy=True))
        pc.var.edd = np.array(grid.fields['edd'], copy=True)
        if target_top != reference_top and np.any(
                (original['upper_type'] != 2) & (original['upper_veff'] != 0.)):
            raise FatalEvaluationError('moving grid requires a prescribed flux for nonzero upper escape')
        factor = ((radius+reference_top)/(radius+target_top))**2
        for i, name in enumerate(pc.dat.species_names[:pc.dat.nq]):
            if int(original['upper_type'][i]) == 2:  # Native FluxBC.
                pc.set_upper_bc(str(name), bc_type='flux', flux=float(original['upper_flux'][i]*factor))
        pc.initialize_robust_stepper(guess)
        pc.production_and_loss(str(pc.dat.species_names[0]), pc.wrk.usol.copy())
        chemistry.check_mode(pc)
        grid.radiation_reference(pc, {})
        imposed = chemistry.imposed_lower_condition(pc)
        chemistry.check_imposed(pc, pc.wrk.usol, imposed, 'moving-grid warm state')
        actual = chemistry.native_boundary(pc)
        expected = {k: np.array(v, copy=True) for k, v in original.items()}
        flux_bc = expected['upper_type'] == 2
        expected['upper_flux'][flux_bc] *= factor
        if any(not np.array_equal(expected[k], actual[k]) for k in expected):
            raise FatalEvaluationError('moving grid changed a physical imposed boundary')
        diagnostics.append(dict(reference_top_cm=reference_top, target_top_cm=target_top,
                                flux_area_factor=factor, transfer=transfer,
                                bottom_constraint_column_adjustment=(pc.wrk.usol-guess) @ pc.var.dz))
        return pc
    create.restores_warm_state = True
    create.diagnostics = diagnostics
    return create


def transfer_ion_guess(pair, old_grid, new_grid, chemistry):
    """Conserve signed injection and gross event columns over common altitude."""
    old, new = old_grid.fields, new_grid.fields
    held = pair['held']
    gamma = chemistry.check_pair(pair['held_gamma'], *held.shape, 'pre-transfer ion source')
    def transfer(values):
        zeros = np.zeros((values.shape[1],len(new['z'])))
        result, info = conservative_density(old['z'], old['dz'], values.T,
                                            new['z'], new['dz'], zeros)
        return result.T.copy(), info
    source, info = transfer(held)
    gross, _ = transfer(gamma[0])
    uncertainty, _ = transfer(gamma[1])
    ne, _ = transfer(np.asarray(pair['ne'])[:, None])
    updated = dict(pair, held=source, held_gamma=np.stack([gross,uncertainty]),
                   held_hash=chemistry.applied_source_hash(source), ne=ne[:,0].copy())
    chemistry.check_pair(updated['held_gamma'], *source.shape, 'transferred ion source')
    return updated, info
