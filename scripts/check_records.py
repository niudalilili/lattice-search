import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import experiment as ex
res = ex.load('D:/Objet/2026/ai/rsa/notes/experiments.jsonl')
print('load ->', type(res), len(res) if hasattr(res, '__len__') else '')
recs = res[0] if isinstance(res, tuple) else res
print('records:', len(recs))
bad = [r.get('id') for r in recs if ex.validate(r)]
print('invalid:', len(bad), bad[:5])
ids = [r.get('id') for r in recs]
print('dup ids:', len(ids) - len(set(ids)))