def f(work, claimed, pos, n):
    hits = []
    for c in range(pos, len(work)):
        if work[c]:
            hits.append(c)
    return hits
row = [8, 0, 0]
print('f(row, [], 0, 3):', f(row, [], 0, 3))
print('f([[8,0,0],[6,9,0],[1,2,8]], [], 0, 2):', f([[8,0,0],[6,9,0],[1,2,8]], [], 0, 2))