import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import lattice_search.shift as s
print('registered families:', sorted(s.FAMILIES))
print('import errors:', {k: type(v).__name__ for k, v in s._IMPORT_ERRORS.items()})