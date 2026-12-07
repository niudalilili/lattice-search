import sympy, flint, sys
print('python', sys.version.split()[0])
print('sympy', sympy.__version__)
print('flint', flint.__version__)
import sysconfig
print('include', sysconfig.get_paths()['include'])
print('patches listed:', [m for m in sys.modules if 'patch' in m.lower()][:5])
print('sys.path[0]', sys.path[0])
print('site', [p for p in sys.path if 'site-packages' in p])