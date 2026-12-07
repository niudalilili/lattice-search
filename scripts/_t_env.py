def f():
    return [r for r in range(3)]
print('comp in func ->', f(), 'expected [0, 1, 2]')

def g():
    out = []
    for r in range(3):
        out.append(r)
    return out
print('plain loop ->', g())

def h(x):
    for i in range(2):
        print(' iter', i, x[i])
h([10, 20])

import sys
print('python', sys.version)

