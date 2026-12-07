def probe2(n):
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
        if not claimed[r] and rows[r][0]:
            hits.append(r)
    return hits
def probe3(n):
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
        if rows[r].__getitem__(0):
            hits.append(r)
    return hits
def probe4(n):
    claimed = [False] * n
    rows = []
    for r in range(n):
        vals = [0] * n
        vals[r] = 1
        rows.append(vals)
    flagged = []
    for r in range(n):
        if rows[r][0] and not claimed[r]:
            flagged.append(r)
    return flagged
for n in (3, 5):
    print(n, probe2(n), probe3(n), probe4(n))