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
        detail = ''
        if _IMPORT_ERRORS:
            detail = '; family modules that failed to import: ' + ', '.join(
                f'{k}: {v!r}' for k, v in sorted(_IMPORT_ERRORS.items()))
        raise KeyError(f'unknown family {family!r}; available: {sorted(FAMILIES)}{detail}')
    return FAMILIES[family](N, e, **params)


# --- registrations (each module self-registers on import) ---
#
# A bare `except ImportError: pass` here is a silent-failure magnet: if a family
# module raises for any reason, the registry stays empty and generate() reports
# only 'unknown family', which looks like a caller mistake rather than a broken
# module. That is exactly how the bd_sublattice/bd_published mix-up stayed hidden.
# Keep the errors and surface them together with the KeyError.
_IMPORT_ERRORS = {}


def _load(name):
    try:
        __import__('lattice_search.' + name, fromlist=[name])
    except ImportError as exc:      # genuinely absent: fine, it is optional
        _IMPORT_ERRORS[name] = exc
    except Exception as exc:        # present but broken: must not be swallowed
        _IMPORT_ERRORS[name] = exc


for _name in ('family_rect', 'family_bd', 'family_hm'):
    _load(_name)