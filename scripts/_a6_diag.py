def probe(n):
    claimed = [False] * n
    rows = []
    for r in range(n):
        vals = [0] * n
        vals[r] = 1
        rows.append(vals)
    hits = []
    for r in range(n):
        if claimed[r]:
            continue
        if rows[r][0]:
            hits.append(r)
    return hits
for n in (2, 3, 4, 5, 6, 8):
    print(n, probe(n))