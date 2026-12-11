"""Facade over the shift families. Each family lives in its own module and is
registered here, so the interface in docs/施工文档.md §4.6 stays exactly one call:

    generate(family, N, e, **params) -> list[Shift]
"""
from .model import Shift

__all__ = ['FAMILIES', 'FAMILY_META', 'generate', 'register', 'metadata']

FAMILIES = {}

#: Human-auditable classification. Missing entries are treated as
#: "experimental, no literature claim" rather than assumed canonical.
FAMILY_META = {
    'rect': ('x', 'x-shift only baseline', 'experimental'),
    'bd_sublattice': ('x,y', 'deprecated alias of custom_all_yshift_e',
                      'deprecated'),
    'custom_all_yshift_e': ('x,y', 'all-k y shifts, both blocks carry e',
                            'experimental'),
    'custom_all_yshift_noe': ('x,y', 'all-k y shifts, no e on y block',
                              'negative-control'),
    'bd_published': ('x,y', 'deprecated alias of custom_all_yshift_noe',
                     'deprecated'),
    'bd_briefed': ('x,y', 'deprecated alias of custom_all_yshift_e',
                   'deprecated'),
    'bd_plain': ('x,y', 'no e powers anywhere', 'negative-control'),
    'bd_dual': ('x,y', 'split y-shift e powers', 'experimental'),
    'bd_std_restricted': ('x,y', 'candidate restricted-k BD row set',
                          'candidate'),
    'bd_trim': ('x,y', 'lane trimming experiment', 'experimental'),
    'lin': ('x,y', 'linearisation negative control', 'negative-control'),
    'hm_xy_expanded': ('x,y', 'T=1+xy expanded candidate', 'candidate'),
    'hm_legacy_1plusy': ('x,y', 'historical T=1+y control', 'deprecated'),
    'unravelled': ('x,y', 'deprecated alias of hm_legacy_1plusy',
                   'deprecated'),
}


def metadata(name):
    """(variables, description, status) for a registered family."""
    if name not in FAMILIES:
        raise KeyError(name)
    return FAMILY_META.get(
        name, (('u', 'x', 'y') if name == 'hm_uxy_unravelled' else ('x', 'y'),
               'experimental family; no literature claim', 'experimental'))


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


for _name in ('family_rect', 'family_bd', 'family_hm',
              'family_lin', 'family_trim'):
    _load(_name)