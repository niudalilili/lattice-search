import sys, inspect
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import shift, family_bd
print('registered:', sorted(shift.FAMILIES))
for n in ('bd_sublattice','bd_published'):
    if n in shift.FAMILIES:
        fn = shift.FAMILIES[n]
        print(n, '->', fn.__name__, inspect.signature(fn))
import lattice_search.family_bd as fb
src = inspect.getsource(fb.gen_bd) if hasattr(fb,'gen_bd') else ''
print(src[:600])