import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import verify
print('iroot(8,3) =', verify.iroot_exact(8,3))
print('iroot(9,2) =', verify.iroot_exact(9,2))
print('iroot(0,2) =', verify.iroot_exact(0,2))
print('iroot(7,1) =', verify.iroot_exact(7,1))
print('iroot(10,3) =', verify.iroot_exact(10,3))
import inspect; print(inspect.getsource(verify.iroot_exact))