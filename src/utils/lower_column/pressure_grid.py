"""Native geometry held throughout one matched chemistry evaluation."""
from collections import ChainMap
from types import MappingProxyType
import numpy as np


class TrialGrid:
    def __init__(self, z, dz, temperature, edd):
        fields = {}
        for name, value in (('z', z), ('dz', dz), ('temperature', temperature), ('edd', edd)):
            a = np.array(value, dtype=float, copy=True)
            if a.ndim != 1 or a.size < 2 or not np.all(np.isfinite(a)):
                raise ValueError('Invalid trial field ' + name)
            if name != 'z' and np.any(a <= 0):
                raise ValueError('Nonpositive trial field ' + name)
            a.flags.writeable = False
            fields[name] = a
        self.fields = MappingProxyType(fields)
        z, dz = fields['z'], fields['dz']
        if any(a.shape != z.shape for a in fields.values()):
            raise ValueError('Unequal native field dimensions')
        if not np.all(np.diff(z) > 0) or not np.allclose(
                z[1:] - dz[1:]/2, z[:-1] + dz[:-1]/2, atol=1e-6, rtol=0):
            raise ValueError('Native layers must share faces')

    def radiation_reference(self, pc, original):
        for name, value in self.fields.items():
            if not np.array_equal(getattr(pc.var, name), value):
                raise ValueError('Atmosphere left prescribed trial ' + name)
        return ChainMap(self.fields, original)
