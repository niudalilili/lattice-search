def probe(n):
    claimed = []
    for k in range(n):
        claimed.append(0)
    hits = []
    for r in range(n):
        if claimed[r] == 1:
            continue
        if [[8,0,0],[6,9,0],[1,2,8]][r][0]:
            hits.append(r)
    return claimed, hits
for n in (3, 5, 8):
    print(n, probe(n))
print('class:', type(False).__name__, 'int(False)', int(False), 'False == 0', False == 0)