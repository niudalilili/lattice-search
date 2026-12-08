import hashlib, sys
sys.path.insert(0, 'tests')
from test_det_analysis import lower_family, toy_instance
from lattice_search import det_analysis as D
from lattice_search.model import Shift
import random

inst = toy_instance()
def signature():
    h = hashlib.sha256()
    for seed in range(6):
        fam = lower_family(4 + seed % 3, random.Random(seed))
        tri = D.triangular_structure(fam)
        rep = D.g1_report(inst, fam)
        h.update(str(tri).encode())
        h.update(repr(sorted((k, str(v)) for k, v in rep.items())).encode())
    fam2 = [Shift({(1, 0): 1}), Shift({(1, 0): 5, (2, 0): 1})]
    h.update(str(D.triangular_structure(fam2)).encode())
    return h.hexdigest()[:12]

out = {}
for k in range(20):
    sig = signature()
    out.setdefault(sig, []).append(k)
print('distinct module results across 20 runs:', len(out))
for sig, ks in out.items():
    print(' ', sig, 'runs', ks)