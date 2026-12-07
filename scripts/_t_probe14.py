import os
print('running', __file__)
D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
n = len(D)
claimed = [False] * n
_trace = []
for c in range(n):
    cand = [r for r in range(n) if not claimed[r] and D[r][c]]
    _trace.append((c, cand))
print('trace', _trace)
print('claimed', claimed)
print('bool(D[1][0])', bool(D[1][0]), 'not False', not False, '(not False) and 6', (not False) and 6)