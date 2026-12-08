import hashlib, json, random

def work(seed):
    rng = random.Random(seed)
    n = 5
    lead = [rng.randint(0, 4) for _ in range(n)]
    has = [1] * n
    claimed = []
    rank = []
    for m in range(n):
        claimed.append(0)
        rank.append(0)
    used = []
    for r in range(n):
        used.append(0)
    groups = []
    for pos in range(n):
        hitters = []
        for r in range(n):
            own = (has[r] == 1) and (used[r] == 0) and (lead[r] == pos)
            if own:
                hitters.append(r)
        groups.append(hitters)
    return json.dumps([lead, groups])

seen = {}
for k in range(20):
    out = work(7)
    h = hashlib.sha256(out.encode()).hexdigest()[:12]
    seen.setdefault(h, []).append(k)
print('distinct results across 20 runs:', len(seen))
for h, ks in seen.items():
    print(' ', h, 'runs', ks)