def probe(D):
    n = len(D)
    claimed = []
    for k in range(n):
        claimed.append(0)
    hits = []
    for r in range(n):
        row = D[r]
        if claimed[r] == 1:
            continue
        if row[0]:
            hits.append(r)
    return claimed, hits
for D in ([[8,0,0],[6,9,0],[1,2,8]], [[8,0,0,0,0],[6,9,0,0,0],[1,2,8,0,0],[-4,6,2,4,0],[4,3,6,-4,8]]):
    print(len(D), probe(D))