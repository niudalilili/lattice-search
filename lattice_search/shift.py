"""Facade over the shift families. Each family lives in its own module and is
registered here, so the interface in docs/施工文档.md §4.6 stays exactly one call:

    generate(family, N, e, **params) -> list[Shift]
"""
from .model import Shift

__all__ = ['FAMILIES', 'generate', 'register']

FAMILIES = {}


def register(name):
    def deco(fn):
        FAMILIES[name] = fn
        return fn
    return deco


def generate(family, N, e, **params):
    if family not in FAMILIES:
        raise KeyError(f'unknown family {family!r}; available: {sorted(FAMILIES)}')
    return FAMILIES[family](N, e, **params)


# --- registrations (each module self-registers on import) ---
try:
    from . import family_rect  # noqa: F401
except ImportError:
    pass
try:
    from . import family_bd  # noqa: F401
except ImportError:
    pass
try:
    from . import family_hm  # noqa: F401
except ImportError:
    pass