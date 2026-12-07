import inspect
from lattice_search import det_analysis as D
print(inspect.getsource(D._walk_columns))
dense = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
lead = {0: 0, 1: 1, 2: 2}
claimed = [False, 3]
state = [0, True]
D._walk_columns(dense, lead, claimed, state)
print('state', state, 'claimed', claimed)