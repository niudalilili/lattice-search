import json
rows=[json.loads(l) for l in open(r'D:\Objet\2026\ai\rsa\notes\probes_mt.jsonl',encoding='utf-8') if l.strip()]
for m,t in [(5,1)]:
    rs=sorted([r for r in rows if r['m']==m and r['t']==t], key=lambda r:r['delta'])
    print('m=%d t=%d probes:'%(m,t))
    for r in rs: print('   d=%.5f dim=%d margin=%s van=%d rec=%s' % (r['delta'],r['dim'],r['margin'],r['n_vanishing'],r['recovered']))