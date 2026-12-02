"""Bind a wind's face optical depth to its saved state and consumed column.

This is the closure-side state check, derived from the reviewed scratch
face_binding_check.py (05c9fe4c). Numerical cross-section and optical-depth
table validation remains the adapter reader's responsibility.
"""
from dataclasses import dataclass
import hashlib
import math
import os
from pathlib import Path
import posixpath
import re


@dataclass(frozen=True)
class WindFaceState:
    source_directory: str
    face_path: str
    face_sha256: str
    solution_id: str
    source_sha256: dict

    @property
    def pair_sha256(self):
        """SHA256 of the two full file digests, in Hydro/Ion order."""
        root = Path(self.source_directory)
        values = [self.source_sha256[str(root/'output'/name)]
                  for name in ('Hydro_ioniz.txt', 'Ion_species.txt')]
        return hashlib.sha256(('\n'.join(values)+'\n').encode('ascii')).hexdigest()


def rolling_checksum(content):
    modulus = 2147483647
    h1 = h2 = 1
    for value in content:
        h1 = (h1*131 + value) % modulus
        h2 = (h2*8191 + value) % modulus
    return h1*modulus + h2


def _positive_finite(value, name):
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(name + ' is not numeric') from exc
    if not math.isfinite(number) or number <= 0:
        raise ValueError(name + ' must be finite and positive')
    return number


def _agree(a, b, tolerance, name):
    if not abs(a-b) <= tolerance*max(abs(a), abs(b)):
        raise ValueError(name + ' differs from the source wind')


def _profile_id(content):
    matches = re.findall(r'^# solution_id\s+(\S+)\s*$', content.decode(), re.MULTILINE)
    if len(matches) != 1 or matches[0] in ('none', 'unknown'):
        raise ValueError('The source wind lacks one consumed lower-profile identity')
    return matches[0]


FACE_WRITTEN = b'(wind_face_optical_depth) wrote '
FACE_INVALID = b'NO VALID FACE FILE'


def last_face_statement(log):
    """The writer's last statement about its face file in an EXHALE log.

    write_radial_optical_depth_above_face (wind_face_optical_depth.f90)
    runs at every equilibrium write of the Hydro_ioniz/Ion_species pair,
    first removes the face of the earlier write, and ends with either the
    line "(wind_face_optical_depth) wrote <face>" or a line beginning
    "NO VALID FACE FILE FOR THIS STATE".  The last of these lines is the
    statement about the last pair written, the pair the face file names;
    an earlier statement is about a state that was overwritten.  Returns
    'written', 'invalid' or None (no statement).
    """
    last = None
    for line in log.splitlines():
        if FACE_INVALID in line:
            last = 'invalid'
        elif FACE_WRITTEN in line:
            last = 'written'
    return last


# THE FACE LOG.  The record <run directory>/wind_face_log.txt names the log
# (standard output) of the EXHALE process that wrote the published face and
# the lower-atmosphere profile that run consumed, and binds both by SHA-256:
#     # EXHALE wind_face_log 1
#     log <file name> sha256 <64 hex digits>
#     profile <relative path> sha256 <64 hex digits>
# The EXHALE run itself records only the profile's solution_id
# (EXHALE_resolved.out, the face header), a fingerprint of the inputs that
# made the profile, not of its rows; the record binds the rows.  A consumer
# must read the recorded profile name, and its bytes must match.
# element_flux_closure.py writes it for every wind it publishes: on the jfnk
# route the stationary-evaluate pass (pp.log), which writes the state and
# the face last; on the march route run.log, the published log of the
# accepted chunk.  A directory without the record is the directory of one
# EXHALE run (a seed evaluated by hand), whose log is run.log.  Refused
# without the record: a directory that also holds the closure's pass log
# pp.log (it does not say which run wrote the face) and a closure march
# iteration (march_run/ or march_route_manifest.txt).  A march iteration
# must also pass verify_march_publication (the acceptance manifest, which
# march_escape_wind writes last, run.log and the record against the
# accepted chunk, the profile named by input.inp), and every file
# wind_face_state reads must be recorded in the manifest with the digest of
# the bytes read.  wind_face_state applies this to every consumer (the
# closure controller, the radiation command, a seed).  A stand-alone seed
# without the record binds its profile only by solution_id (the convention
# of a hand-evaluated seed; write the record to bind the rows).
FACE_LOG_RECORD = 'wind_face_log.txt'
FACE_LOG_HEADER = '# EXHALE wind_face_log 1'
_LOG_NAME = re.compile(r'[A-Za-z0-9][A-Za-z0-9_.-]*\.log')


def canonical_profile_name(name):
    """The one spelling of a lower-profile path inside a run directory.

    A relative path without blanks and without a '..' component, normalized
    by posixpath.normpath ('./p.dat', 'a//p.dat' and 'a/./p.dat' name
    'p.dat', 'a/p.dat' and 'a/p.dat').  Refused (ValueError): an absolute
    path and any '..' component, as the installed closure refused them;
    'a/../p.dat' is not shortened because the operating system resolves
    'a/..' through 'a' (a symbolic link 'a' leads elsewhere), so the file
    EXHALE opens need not be the file the shortened name digests.  The
    configuration, the wind input, the face record, the acceptance manifest
    and every reader compare this spelling; the bytes are bound by their
    digest.
    """
    if not isinstance(name, str) or not name or re.search(r'\s', name) \
            or os.path.isabs(name) or '..' in name.split('/'):
        raise ValueError('Invalid profile name: '+repr(name))
    normal = posixpath.normpath(name)
    if normal in ('.', '..') or normal.startswith('../'):
        raise ValueError('Invalid profile name: '+repr(name))
    return normal


def input_profile_name(iter_dir):
    """The 'Lower atmosphere profile:' of <iter_dir>/input.inp."""
    with open(os.path.join(iter_dir, 'input.inp')) as file:
        names = [line.split(':', 1)[1].split('#', 1)[0].strip() for line in file
                 if line.lstrip().startswith('Lower atmosphere profile:')]
    if len(names) != 1:
        raise ValueError('input.inp names no single lower profile')
    return canonical_profile_name(names[0])


def _file_sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as file:
        for block in iter(lambda: file.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


# THE PUBLICATION OF A MARCH ITERATION (element_flux_closure.march_escape_wind).
# These functions are the one check every consumer of a march iteration's
# face goes through (wind_face_state below; the closure's resume through
# verify_marching_acceptance).

def accepted_march_chunk_log(wind):
    """The compressed EXHALE log of the chunk that wrote an ACCEPTED state.

    march_case.py writes status ACCEPTED (finish) right after chunk k is
    COMMITTED; case_state.txt then names last_snapshot = snapshots/c<k>
    with chunks_committed = k, and the chunk's standard output is kept as
    chunks/c<k>.log.gz.  No later chunk runs in an ACCEPTED phase, so this
    log is the one of the run that wrote output/Hydro_ioniz.txt,
    Ion_species.txt and the face file beside them (or stated that no valid
    face exists).  Raises ValueError when the record does not say this.
    """
    state={}
    with open(os.path.join(wind,'case_state.txt')) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):continue
            key,separator,value=line.rstrip('\n').partition(' ')
            if not separator or key in state:
                raise ValueError('malformed or duplicate case_state field: '+key)
            state[key]=value
    if state.get('status')!='ACCEPTED':raise ValueError('the march phase is not ACCEPTED')
    # march_case.py names chunk k 'c%04d' % k (four digits or more) and
    # records chunks_committed as the plain decimal k.
    committed=state.get('chunks_committed','')
    if not re.fullmatch(r'[1-9][0-9]*',committed):
        raise ValueError('case_state names no committed chunk')
    k=int(committed)
    snapshot=state.get('last_snapshot','')
    if (os.path.basename(snapshot)!='c%04d'%k
            or os.path.realpath(os.path.dirname(snapshot))!=os.path.realpath(os.path.join(wind,'snapshots'))):
        raise ValueError('last_snapshot does not name the last committed chunk')
    return os.path.join(wind,'chunks','c%04d.log.gz'%k)


def accepted_march_log_bytes(wind):
    """The uncompressed bytes of accepted_march_chunk_log(wind)."""
    import gzip
    import zlib
    path=accepted_march_chunk_log(wind)
    try:
        with gzip.open(path,'rb') as fh:return fh.read()
    except (OSError,EOFError,zlib.error) as exc:
        raise ValueError('unreadable accepted chunk log '+path+': '+str(exc)) from exc


def is_march_iteration(directory):
    """A closure iteration of the march route (march_escape_wind)."""
    return (os.path.isdir(os.path.join(directory,'march_run'))
            or os.path.lexists(os.path.join(directory,'march_route_manifest.txt')))


def verify_march_publication(iter_dir):
    """The completed publication of an accepted march iteration.

    march_escape_wind writes the acceptance manifest last; it records every
    file of output/, march_run/ and march_seed/ and the published run.log and
    face-log record. Every recorded digest must still hold, no unrecorded
    file may be present, run.log must be the accepted chunk's log and the
    record must name it. Returns the recorded paths; raises ValueError.
    This is the rule for every consumer of the iteration (resume, the next
    iteration's preceding wind, a seed of another calculation).
    """
    manifest=os.path.join(iter_dir,'march_acceptance_manifest.txt')
    try:
        with open(manifest) as fh:lines=fh.read().splitlines()
    except FileNotFoundError as exc:
        raise ValueError('the march publication is incomplete: no '+manifest) from exc
    if not lines or lines[0]!='# EXHALE_MARCHING_ACCEPTANCE 1 K=3':
        raise ValueError('missing marching acceptance policy')
    paths={}
    for line in lines[1:]:
        fields=line.split(None,1)
        if len(fields)!=2:raise ValueError('malformed manifest')
        checksum,path=fields
        if path in paths or not re.fullmatch('[0-9a-f]{64}',checksum):
            raise ValueError('duplicate or malformed manifest entry')
        paths[path]=checksum
        if _file_sha256(path)!=checksum:
            raise ValueError('changed acceptance input: '+path)
    required=[os.path.abspath(os.path.join(iter_dir,'output',s+'.txt'))
              for s in ('Hydro_ioniz','Ion_species','conserved_state')]
    required+=[os.path.abspath(os.path.join(iter_dir,p)) for p in (
        'marching_acceptance.txt','input.inp','output/EXHALE_resolved.out',
        'march_iteration_trial.json','march_route_manifest.txt','run.log',
        FACE_LOG_RECORD)]
    profile=input_profile_name(iter_dir)
    required.append(os.path.abspath(os.path.join(iter_dir,profile)))
    if not set(required)<=set(paths):raise ValueError('incomplete acceptance manifest')
    for directory in ('march_seed','march_run','output'):
        for here,dirs,files in os.walk(os.path.join(iter_dir,directory)):
            for leaf in files:
                path=os.path.join(here,leaf)
                if os.path.isfile(path) and os.path.abspath(path) not in paths:
                    raise ValueError('unrecorded file in accepted state: '+path)
    published=accepted_march_log_bytes(os.path.join(iter_dir,'march_run'))
    if _file_sha256(os.path.join(iter_dir,'run.log'))!=hashlib.sha256(published).hexdigest():
        raise ValueError('run.log is not the log of the accepted chunk')
    with open(os.path.join(iter_dir,FACE_LOG_RECORD),'rb') as fh:
        named=read_face_log_record(fh.read())
    if named!=('run.log',hashlib.sha256(published).hexdigest(),profile,
               paths[os.path.abspath(os.path.join(iter_dir,profile))]):
        raise ValueError(FACE_LOG_RECORD+' does not name the accepted chunk log'
                         ' and the profile of input.inp')
    return paths


def write_face_log_record(run_directory, log_name, profile_name):
    """Record log_name and profile_name, a log and the consumed profile in
    run_directory, with their digests (THE FACE LOG)."""
    if not _LOG_NAME.fullmatch(log_name):
        raise ValueError('Invalid face log name: '+repr(log_name))
    profile_name = canonical_profile_name(profile_name)
    root = Path(run_directory)
    log_digest = hashlib.sha256((root/log_name).read_bytes()).hexdigest()
    profile_digest = hashlib.sha256((root/profile_name).read_bytes()).hexdigest()
    path = root/FACE_LOG_RECORD
    partial = root/(FACE_LOG_RECORD+'.part')
    with open(partial, 'w') as file:
        file.write(FACE_LOG_HEADER+'\nlog '+log_name+' sha256 '+log_digest
                   +'\nprofile '+profile_name+' sha256 '+profile_digest+'\n')
        file.flush()
        os.fsync(file.fileno())
    os.replace(partial, path)
    return str(path)


def read_face_log_record(content):
    """(log name, its SHA-256, profile name, its SHA-256) of a record."""
    lines = content.decode().splitlines()
    if len(lines) != 3 or lines[0] != FACE_LOG_HEADER:
        raise ValueError('Malformed face log record')
    log, profile = lines[1].split(), lines[2].split()
    if len(log) != 4 or log[0] != 'log' or log[2] != 'sha256' \
            or not _LOG_NAME.fullmatch(log[1]) \
            or not re.fullmatch('[0-9a-f]{64}', log[3]) \
            or len(profile) != 4 or profile[0] != 'profile' or profile[2] != 'sha256' \
            or not re.fullmatch('[0-9a-f]{64}', profile[3]):
        raise ValueError('Malformed face log record')
    try:
        if canonical_profile_name(profile[1]) != profile[1]:
            raise ValueError('not canonical')
    except ValueError as exc:
        raise ValueError('Malformed face log record') from exc
    return log[1], log[3], profile[1], profile[3]


def consumed_profile_identity(run_directory, profile_name='lower_atmosphere_profile.dat'):
    """Identity of the column the source wind actually consumed."""
    return _profile_id((Path(run_directory)/profile_name).read_bytes())


def wind_face_state(run_directory, expected_solution_id,
                    profile_name='lower_atmosphere_profile.dat'):
    """Return a snapshot only when the face names this wind and column.

    All required files are read once, so each recorded digest binds the
    bytes that were parsed. A later check compares them again before use.
    A missing or invalid seed must be evaluated in a private copy with a
    face-writing executable; no old packet is rewritten by this function.

    The face's log is the standard output of the EXHALE process that wrote
    the face and the pair (THE FACE LOG above).  Its last face statement
    (last_face_statement) must be that the face was written.
    """
    if not isinstance(expected_solution_id, str) or not expected_solution_id \
            or expected_solution_id in ('none', 'unknown'):
        raise ValueError('A consumed lower-profile solution_id is required')
    profile_name = canonical_profile_name(profile_name)
    root = Path(run_directory).resolve(strict=True)
    face = root/'output/wind_face_optical_depth.txt'
    if (face.parent/(face.name+'.part')).exists() \
            or (face.parent/(face.name+'.part')).is_symlink():
        raise ValueError('A partial face file is present')
    record = root/FACE_LOG_RECORD
    try:
        if record.exists() or record.is_symlink():
            recorded = record.read_bytes()
            log_name, log_sha256, recorded_profile, profile_sha256 = \
                read_face_log_record(recorded)
            if profile_name != recorded_profile:
                raise ValueError('The face record names the profile '+recorded_profile
                                 +', not '+repr(profile_name))
        elif is_march_iteration(str(root)):
            raise ValueError('A march iteration without '+FACE_LOG_RECORD
                             +': its publication is incomplete')
        elif (root/'pp.log').exists() or (root/'pp.log').is_symlink():
            raise ValueError('The source wind holds pp.log but no '+FACE_LOG_RECORD
                             +': which run wrote its face is not recorded')
        else:
            recorded, log_name, log_sha256 = None, 'run.log', None
        names = ('output/wind_face_optical_depth.txt', 'output/Hydro_ioniz.txt',
                 'output/Ion_species.txt', 'output/EXHALE_resolved.out',
                 log_name, profile_name)
        contents = {name: (root/name).read_bytes() for name in names}
    except OSError as exc:
        raise ValueError('Incomplete source wind for its face: '+str(exc)) from exc
    if recorded is not None:
        contents[FACE_LOG_RECORD] = recorded
        if hashlib.sha256(contents[log_name]).hexdigest() != log_sha256:
            raise ValueError('The face log '+log_name+' differs from its record')
        if hashlib.sha256(contents[profile_name]).hexdigest() != profile_sha256:
            raise ValueError('The profile '+profile_name+' differs from the face record')
    if is_march_iteration(str(root)):
        try:
            published = {os.path.realpath(path): digest for path, digest in
                         verify_march_publication(str(root)).items()}
            manifest = (root/'march_acceptance_manifest.txt').read_bytes()
        except OSError as exc:
            raise ValueError('A march iteration whose publication is incomplete: '
                             +str(exc)) from exc
        # Every file read here (the face, the pair, the resolved record, the
        # log, the profile, the record) must be recorded, with these bytes.
        for name, data in contents.items():
            digest = published.get(os.path.realpath(root/name))
            if digest is None:
                raise ValueError('The acceptance manifest does not record '+name)
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError('changed acceptance input: '+str(root/name))
        contents['march_acceptance_manifest.txt'] = manifest
    lines = contents[names[0]].decode().splitlines()
    if not lines or lines[0] != '# EXHALE wind_face_optical_depth 1':
        raise ValueError('Unsupported wind-face format')
    header = {}
    for line in lines:
        if line.startswith('#'):
            tokens = line[1:].split()
            if len(tokens) > 1:
                key = tokens[0]
                if key in header and key != 'lyman_werner_lines':
                    raise ValueError('Duplicate face header key: '+key)
                header[key] = tokens[1:]
    required = ('state_pair_checksum', 'face_radius_cm', 'dayside_dilution',
                'grid_cells', 'lower_profile_solution_id', 'path')
    if any(name not in header for name in required):
        raise ValueError('Required wind-face header field is missing')
    try:
        checksums = [int(value) for value in header['state_pair_checksum'][:2]]
        cells = int(header['grid_cells'][0])
    except ValueError as exc:
        raise ValueError('Invalid face checksum or cell count') from exc
    if len(checksums) != 2 or min(checksums) < 0:
        raise ValueError('The face must name two nonnegative state checksums')
    pair = [contents['output/'+name] for name in ('Hydro_ioniz.txt', 'Ion_species.txt')]
    if checksums != [rolling_checksum(data) for data in pair]:
        raise ValueError('Face checksum names another Hydro/Ion state pair')
    for data in pair:
        rows = [line for line in data.splitlines() if line.strip() and not line.lstrip().startswith(b'#')]
        if cells <= 0 or cells != len(rows)-4:
            raise ValueError('Face grid_cells differs from its state pair')
    resolved = {}
    for line in contents['output/EXHALE_resolved.out'].decode().splitlines():
        tokens = line.split()
        if tokens and not tokens[0].startswith('#') and len(tokens) > 1:
            if tokens[0] in resolved:
                raise ValueError('Duplicate resolved wind key: '+tokens[0])
            resolved[tokens[0]] = tokens[1]
    for face_key, wind_key, tolerance in (
            ('face_radius_cm', 'base_face_radius_cm', 1e-14),
            ('dayside_dilution', 'dayside_dilution', 1e-6)):
        if wind_key not in resolved:
            raise ValueError('Source wind lacks '+wind_key)
        _agree(_positive_finite(header[face_key][0], face_key),
               _positive_finite(resolved[wind_key], wind_key), tolerance, face_key)
    if header['path'][0].rstrip(',') != 'radial':
        raise ValueError('The face must describe a radial column')
    if header['lower_profile_solution_id'] != [expected_solution_id] \
            or _profile_id(contents[profile_name]) != expected_solution_id \
            or resolved.get('lower_profile_solution_id') != expected_solution_id:
        raise ValueError('Face and wind do not name the consumed lower profile')
    statement = last_face_statement(contents[log_name])
    if statement == 'invalid':
        raise ValueError('Source '+log_name+' states that no valid face exists')
    if statement != 'written':
        raise ValueError('Source '+log_name+' does not state that the face was written')
    hashes = {str(root/name): hashlib.sha256(data).hexdigest()
              for name, data in contents.items()}
    return WindFaceState(str(root), str(face), hashes[str(face)], expected_solution_id, hashes)


def verify_wind_face_state(state):
    """Refuse a source changed after the checked snapshot."""
    partial = Path(state.face_path+'.part')
    if partial.exists() or partial.is_symlink():
        raise ValueError('A partial face file appeared after validation')
    for name, digest in state.source_sha256.items():
        if hashlib.sha256(Path(name).read_bytes()).hexdigest() != digest:
            raise ValueError('Wind-face source changed after validation: '+name)
