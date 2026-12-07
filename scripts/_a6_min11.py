from lattice_search import det_analysis as D
work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
claimed = [False, False, False]
print('live0', D._live_candidates(work, claimed, 0, 3))
print('walk', D._walk(work, [0, 1, 2], 3, 3))
import inspect
s = inspect.getsource(D._walk)
print(s[s.index('    for pos'):][:400])