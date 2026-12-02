"""Numerical starts for the native climate grid and hydrostatically placed grids."""
from pathlib import Path
import json
import os
import tempfile

import numpy as np

from ._strict_pair_index import array_identity, digest, encoded
from ._inner_checkpoint import load_inner_checkpoint, _same
from .neutral_chemical_heat import applied_source_hash
from ._work_checkpoint import save_work_guess, load_work_guess
from .pressure_grid import TrialGrid
from .thermal_fixed_point import FatalEvaluationError, ThermalProfile


def geometry_identity(role, grid, profile, top):
    if role not in ('initial', 'placed') or not np.isfinite(top):
        raise FatalEvaluationError('Invalid numerical-start placement')
    if abs(float(top) - (grid.fields['z'][-1] + 0.5*grid.fields['dz'][-1])) > 1.e-6:
        raise FatalEvaluationError('Numerical-start top differs from the native face')
    return dict(role=role, top=float(top),
                grid={key: array_identity(value) for key, value in grid.fields.items()},
                pressure=array_identity(profile.pressure_bar),
                temperature=array_identity(profile.temperature_K))


def pair_from_guess(data, chemistry):
    state, held = data['forced_usol'], data['held']
    chemistry.check_pair(data['held_gamma'], *held.shape, 'saved numerical start')
    return dict(state=state, held=held, held_gamma=data['held_gamma'], ne=data['ne'],
                state_hash=chemistry.state_hash(state), held_hash=chemistry.applied_source_hash(held),
                restart=None, restart_note='cold ion iterate from saved neutral state',
                iterate=int(data.get('diagnostics', {}).get('iterate', 0)), label='authenticated neutral chemistry guess')


def check_start(data, pc, chemistry):
    shape = (pc.dat.nq, pc.var.nz)
    if (data['forced_usol'].shape != shape or data['control_usol'].shape != shape
            or data['held'].shape != shape[::-1] or data['ne'].shape != (pc.var.nz,)
            or np.any(data['ne'] < 0)):
        raise ValueError('Saved chemistry dimensions or electron density differ')
    chemistry.check_pair(data['held_gamma'], *data['held'].shape, 'saved ion source')
    chemistry.check_source(pc, data['held'], {}, 'saved ion source', data['held_gamma'])


class ChemistryGuesses:
    def __init__(self, root, configuration, anchor, names, report):
        self.root = Path(root)
        self.configuration = configuration
        self.anchor = anchor
        self.names = list(names)
        self.report = report
        self.sequence = self.max_evaluation = 0
        # Only one adapter owns this trial directory during startup.
        for directory, pattern in ((self.root/'work_guesses', '.work-*.npz'),
                                   (self.root, '.outer-profile-*')):
            for pending in directory.glob(pattern):
                if pending.is_file() and not pending.is_symlink():
                    pending.unlink(missing_ok=True)

    def prescribed_profile(self, proposed, climate_geometry):
        """Freeze the pressure-coordinate problem at its first measured strict bootstrap."""
        identity = dict(initial=self.identity('initial'), climate=climate_geometry)
        prefix = 'outer_profile_' + digest(encoded(identity)) + '_'
        candidates = list(self.root.glob(prefix + '*.json'))
        if len(candidates) > 1:
            raise FatalEvaluationError('Ambiguous prescribed outer temperature profile')
        if candidates:
            path, = candidates
            raw = path.read_bytes()
            if path.is_symlink() or path.stem != prefix + digest(raw):
                raise FatalEvaluationError('Prescribed outer temperature profile digest differs')
            record = json.loads(raw)
            if record['identity'] != identity:
                raise FatalEvaluationError('Prescribed outer temperature profile has a different trial')
            profile = ThermalProfile(record['pressure_bar'], record['temperature_K'])
            self.report(dict(event='prescribed_outer_profile_restored', path=str(path)))
            return profile
        raw = encoded(dict(identity=identity, pressure_bar=proposed.pressure_bar.tolist(),
                           temperature_K=proposed.temperature_K.tolist()))
        path = self.root/(prefix + digest(raw) + '.json')
        with tempfile.NamedTemporaryFile(dir=self.root, prefix='.outer-profile-', delete=False) as tmp:
            try:
                tmp.write(raw)
                tmp.flush()
                os.fsync(tmp.fileno())
                os.link(tmp.name, path)
                directory = os.open(self.root, os.O_RDONLY | os.O_DIRECTORY)
                try:
                    os.fsync(directory)
                finally:
                    os.close(directory)
            finally:
                os.unlink(tmp.name)
        self.report(dict(event='prescribed_outer_profile_saved', path=str(path)))
        return proposed

    def next_sequence(self):
        self.sequence += 1
        return self.sequence

    def identity(self, role):
        return dict(configuration=self.configuration, anchor=self.anchor, role=role)

    def bind(self, identity, *, role, grid, profile, top, placement):
        """Bind strict-pair artifacts to the same physical target as retained iterates."""
        return dict(identity, guess_sequence=self.next_sequence(), guess_identity=self.identity(role),
                    target_profile=[profile.pressure_bar.tolist(), profile.temperature_K.tolist()],
                    guess_conditions=dict(geometry=geometry_identity(role, grid, profile, top),
                                          placement=placement))

    def save(self, *, role, mode, grid, profile, top, control, forced, held, gamma, ne,
             iterate, placement, solve_sequence=None):
        geometry = geometry_identity(role, grid, profile, top)
        item = save_work_guess(
            self.root/'work_guesses', identity=self.identity(role), parent_strict_anchor=self.anchor,
            grid=grid, target_profile=profile, species=self.names,
            conditions=dict(geometry=geometry, placement=placement),
            control_usol=control.wrk.usol, forced_usol=forced.wrk.usol, held=held,
            held_gamma=gamma, ne=ne, diagnostics=dict(mode=mode, iterate=iterate,
                solve_sequence=self.next_sequence() if solve_sequence is None else solve_sequence))
        self.report(dict(event='chemistry_guess_saved', role=role, mode=mode, iterate=iterate, **item))
        return item

    def callback(self, control, forced, *, role, grid, profile, top, placement, downstream=None,
                 expected_grid_id=None, solve_sequence=None):
        recent = []
        def retained(**kw):
            if kw['phase'] == 'thermal':
                if expected_grid_id is not None and kw['grid_id'] != expected_grid_id:
                    raise FatalEvaluationError('Numerical start belongs to another placement')
                if kw['pc'] is not forced:
                    raise FatalEvaluationError('Numerical start differs from accepted atmosphere')
                grid.radiation_reference(forced, {})
                item = self.save(role=role, mode=kw['mode'], grid=grid, profile=profile, top=top,
                          control=control, forced=forced, held=kw['held'], gamma=kw['held_gamma'],
                          ne=kw['ne'], iterate=kw['iterate'], placement=placement, solve_sequence=solve_sequence)
                # Keep two durable samples of this solve. Other trials and older
                # placements have separate ownership and stay available.
                path = Path(item['path'])
                if path not in recent:
                    recent.append(path)
                if len(recent) > 2:
                    recent.pop(0).unlink(missing_ok=True)
            if downstream is not None:
                return downstream(**kw)
            return 'CONTINUE', None
        return retained

    def _sources(self):
        for path in (self.root/'work_guesses').glob('work_*.npz'):
            yield path, None
        directory = self.root/'inner_pairs'
        seen = set()
        for index in directory.glob('index_*.json'):
            try:
                raw = index.read_bytes()
                if index.is_symlink() or index.stem != 'index_'+digest(raw):
                    raise ValueError('strict index digest differs')
                table = json.loads(raw)
                if table['format'] != 1 or not _same(table['configuration'], self.configuration):
                    raise ValueError('strict index configuration differs')
                entries = table['entries']
                if not isinstance(entries, dict):
                    raise ValueError('strict index entries must be a mapping')
            except (ValueError, TypeError, KeyError, OSError) as exc:
                self.report(dict(event='restart_index_incompatible', path=str(index), detail=str(exc)))
                continue
            for key, item in entries.items():
                try:
                    binding = item['source_identity']
                    path = Path(item['path'])
                    if (key != digest(encoded(binding)) or binding['configuration'] != self.configuration
                            or path.is_symlink() or path.parent.resolve() != directory.resolve()
                            or path.name != 'inner_'+item['sha256']+'.npz' or not path.is_file()):
                        raise ValueError('strict pair location or identity differs')
                    if (path, key) not in seen:
                        seen.add((path, key))
                        yield path, binding
                except (ValueError, TypeError, KeyError, OSError) as exc:
                    self.report(dict(event='restart_index_incompatible', path=str(index), detail=str(exc)))

    def latest(self, role, *, grid=None, profile=None, top=None, placement=None, validate=None):
        expected = None if grid is None else geometry_identity(role, grid, profile, top)
        best = best_key = None
        for path, binding in self._sources():
            try:
                if path.is_symlink():
                    raise ValueError('symbolic link in numerical-start archive')
                checksum = path.stem.split('_', 1)[1]
                if binding is None:
                    data = load_work_guess(path, expected_sha256=checksum,
                                           expected_identity=self.identity(role))
                    if (data['parent_strict_anchor'] != self.anchor or data['species'] != self.names):
                        raise ValueError('work guess anchor or species order differs')
                else:
                    if binding.get('guess_identity') != self.identity(role):
                        continue
                    payload = load_inner_checkpoint(path, expected_sha256=checksum, expected_identity=binding)
                    if list(payload['species'][:len(self.names)]) != self.names:
                        raise ValueError('strict pair species order differs')
                    # Deliberately project onto numerical arrays; proofs and history stay on disk.
                    if (not np.array_equal(payload['pair']['state'], payload['forced_usol'])
                            or applied_source_hash(payload['forced_usol']) != payload['strict_proof']['state_hash']
                            or applied_source_hash(payload['pair']['held']) != payload['strict_proof']['held_hash']):
                        raise ValueError('strict pair forced state or source identity differs')
                    data = dict(grid=payload['grid'], target_profile=binding['target_profile'],
                                conditions=binding['guess_conditions'], control_usol=payload['control_usol'],
                                forced_usol=payload['forced_usol'],
                                **{k: payload['pair'][k] for k in ('held', 'held_gamma', 'ne')})
                location = data['conditions']['placement']
                serial = (binding['guess_sequence'] if binding is not None
                          else data['diagnostics']['solve_sequence'])
                evaluation, placement_nr = location['evaluation'], location.get('placement', 0)
                if any(type(k) is not int or k < 0 for k in (serial, evaluation, placement_nr)):
                    raise ValueError('Invalid numerical-start sequence')
                self.sequence = max(self.sequence, serial)
                self.max_evaluation = max(self.max_evaluation, evaluation)
                sample = data.get('diagnostics', {}).get('iterate', 0)
                key = (evaluation, placement_nr, serial, binding is not None, sample, checksum)
                if best_key is not None and key <= best_key:
                    continue
                stored = data['conditions']['geometry']
                calculated = geometry_identity(role, TrialGrid(**data['grid']),
                                              ThermalProfile(*data['target_profile']), stored['top'])
                if calculated != stored or expected is not None and expected != calculated:
                    raise ValueError('native grid, face or target temperature differs')
                if placement is not None and not _same(data['conditions']['placement'], placement):
                    raise ValueError('saved placement identity differs')
                if validate is not None:
                    validate(data)
                best, best_key = (data, path, checksum), key
            except (FatalEvaluationError, ValueError, KeyError, OSError, TypeError) as exc:
                self.report(dict(event='restart_guess_incompatible', path=str(path), detail=str(exc)))
        if best is not None:
            self.report(dict(event='chemistry_guess_selected', role=role, path=str(best[1]),
                             sequence=best_key[:-1], sha256=best[2], fresh_measurements_required=True))
        return best
