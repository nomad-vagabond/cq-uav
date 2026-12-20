"""Registry of console families: get(name), register(spec), names()"""

from .base import ConsoleSpec, STRESS_KINDS
from .twospar_naca2412 import TWOSPAR_NACA2412

_REGISTRY = {}


def register(spec: ConsoleSpec):
    _REGISTRY[spec.name] = spec
    return spec


def get(name_or_spec):
    if isinstance(name_or_spec, ConsoleSpec):
        return name_or_spec
    try:
        return _REGISTRY[name_or_spec]
    except KeyError:
        raise KeyError(f"unknown console {name_or_spec!r}; registered: {names()}") from None


def names():
    return sorted(_REGISTRY)


register(TWOSPAR_NACA2412)
