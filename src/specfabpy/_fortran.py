# Shared helper for the submodule stubs

import sys, types

from . import _specfab


class _ReadOnlyModule(types.ModuleType):
    def __setattr__(self, name, val):
        raise AttributeError('%s.%s is read-only'%(self.__name__, name))


def expose(namespace, fortranmodule, zerobased=()):
    """Copy all non-private routines and constants of a Fortran module into `namespace` (a stub's globals()), and make
    the module read-only. Scalars become python int/float/complex and arrays are read-only. Constants named in
    `zerobased` hold fortran (1-based) indices and are shifted to python's 0-based indexing."""
    fobj = getattr(_specfab, fortranmodule)
    for name in dir(fobj):
        if name.startswith('_'):
            continue
        val = getattr(fobj, name)
        if not callable(val):
            if name in zerobased:
                val = val - 1
            if val.ndim == 0:
                val = val.item()
            else:
                val = val.view()
                val.flags.writeable = False
        namespace[name] = val
    sys.modules[namespace['__name__']].__class__ = _ReadOnlyModule
