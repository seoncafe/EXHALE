"""Read the collaborating extraction; do not extract another KIDA subset."""
from collections import Counter, defaultdict
from dataclasses import dataclass, replace
import hashlib
import re
from pathlib import Path
from .ion_reactions import KIDA_FORMULA_ABOVE_RANGE_LINES, Reaction


@dataclass(frozen=True)
class ReactionSubset:
    reactions: tuple
    extraction_sha256: str
    source_sha256: str
    estimates: tuple


NAME_MAP = {"H2CCO": "CH2CO", "CCH": "C2H"}


def _side(text):
    names = text.strip().split(' + ')
    if not names or any(not name or any(c.isspace() for c in name) for name in names):
        raise ValueError('Malformed reaction side')
    return dict(Counter(NAME_MAP.get(name, name) for name in names))


def read_subset(path, *, expected_sha256):
    """Estimate validity is an explicit adopted range, never fabricated here.

    Missing molecular products remain in the records. The species validator
    must refuse unsupported products rather than lumping them into others.
    """
    raw = Path(path).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != expected_sha256:
        raise ValueError('Reaction extraction changed')
    lines = raw.decode().splitlines()
    source = [line.split()[-1] for line in lines if line.startswith('# sha256 ')]
    if len(source) != 1 or len(source[0]) != 64:
        raise ValueError('One original KIDA source digest is required')
    reactions=[]; estimates=[]; seen=set()
    fits = defaultdict(list)
    laws={3:'Kooij',4:'ionpol1',5:'ionpol2'}
    for number, line in enumerate(lines,1):
        if not line.strip() or line.startswith('#'):continue
        fields=[x.strip() for x in line.split('|')]
        estimate=fields[0]=='ESTIMATE_MN'
        if len(fields) != (6 if estimate else 7):
            raise ValueError('Malformed extraction row '+str(number))
        sides=fields[1].split(' -> ')
        if len(sides)!=2:raise ValueError('Missing reaction arrow')
        reactants,products=map(_side,sides)
        parameters=tuple(map(float,fields[2].split()))
        if estimate:
            if parameters!=(7.5e-8,-.5,0.):raise ValueError('Unapproved neutralization estimate')
            identifier='estimate_MN:'+','.join(sorted(reactants))
            match = re.fullmatch(r'Tmin ([0-9.]+) Tmax ([0-9.]+)', fields[3])
            if not match:raise ValueError('Estimate temperature range missing')
            lo,hi=map(float,match.groups())
            if not 0 < lo <= hi:raise ValueError('Invalid estimate temperature range')
            law='Kooij'; policy='published_range'
            citation=fields[4]+'; '+fields[5]+'; estimate, 0x/2x rate sensitivity'
            source_line=number;estimates.append(identifier)
        else:
            source_line=int(fields[0]);identifier='kida2024:L'+str(source_line)
            lo,hi=map(float,fields[4].split()); code=int(fields[5].split()[0])
            fits[int(fields[6])].append((len(reactions), identifier, lo, hi))
            if code not in laws:raise ValueError('Unsupported formula code '+str(code))
            law=laws[code];citation='KIDA 2024 source SHA256 '+source[0]
            policy='constant_300K_unknown' if source_line in (840,4734) else 'published_range'
        if identifier in seen:raise ValueError('Duplicate reaction identifier '+identifier)
        seen.add(identifier)
        reactions.append(Reaction(identifier,reactants,products,law,parameters,
            lo,hi,citation,source_line,temperature_policy=policy))
    for fits_of_reaction in fits.values():
        if len(fits_of_reaction) == 1:
            index = fits_of_reaction[0][0]
            row = reactions[index]
            if row.source_line in KIDA_FORMULA_ABOVE_RANGE_LINES:
                reactions[index] = replace(row, temperature_policy='formula_above_published_range')
            continue
        first = reactions[fits_of_reaction[0][0]]
        previous_hi = 0.
        for index, _, lo, hi in sorted(fits_of_reaction, key=lambda row: row[2]):
            current = reactions[index]
            if (lo <= previous_hi or lo > hi or first.reactants != current.reactants
                    or first.products != current.products):
                raise ValueError('Ambiguous temperature fits for '+current.identifier)
            previous_hi = hi
            alternatives = tuple((rid, a, b) for i, rid, a, b in fits_of_reaction if i != index)
            reactions[index] = replace(current, other_temperature_fits=alternatives,
                temperature_policy=('formula_above_published_range'
                                    if current.source_line in KIDA_FORMULA_ABOVE_RANGE_LINES
                                    else current.temperature_policy))
    return ReactionSubset(tuple(reactions),digest,source[0],tuple(estimates))
