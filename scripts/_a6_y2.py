from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
fam = [Shift({(i, 0): i + 1}, i % 3) for i in range(5)]
try:
    print(D.triangular_structure(fam, 'xy'))
except Exception as e:
    import traceback; traceback.print_exc()