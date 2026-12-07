import sys, json, subprocess, itertools
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
ROOT = r'D:\Objet\2026\ai\rsa'
FAM = {'bd': 'bd_published', 'briefed': 'bd_briefed', 'plain': 'bd_plain', 'dual': 'bd_dual'}
def run(args):
    r = subprocess.run([sys.executable, 'repro/e2_bd.py'] + args + ['--json', '--no-record'],
                       capture_output=True, text=True, cwd=ROOT)
    out = None
    for line in r.stdout.splitlines():
        line = line.strip()
        if line.startswith('{') and '"recovered"' in line:
            try: out = json.loads(line)
            except Exception: pass
    if out is None:
        return {'error': (r.stdout + r.stderr)[-300:]}
    return out
results = []
for fam_key, fam_name in FAM.items():
  for delta in (0.20, 0.22, 0.24, 0.245, 0.25):
    for m in (2, 3):
      for t in (0, 1, 2):
        res = run(['--family', fam_name, '--bits', '512', '--delta', str(delta),
                   '--m', str(m), '--t', str(t), '--seed', '0'])
        res.update(family=fam_key, want={'delta': delta, 'm': m, 't': t})
        results.append(res)
        print(fam_key, delta, m, t, res.get('dim'), res.get('margin'), res.get('recovered'), res.get('error','')[:80], flush=True)
json.dump(results, open(r'D:\Objet\2026\ai\rsa\_races.json','w'), indent=1)
