def run():
    dense = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
    lead = [0, 1, 2]
    n = 3
    chosen = -1
    for r in range(n):
        if lead[r] < 0:
            continue
        hits = [c for c in range(n) if dense[r][c]]
        if not len(hits):
            continue
        if hits[0] != 0:
            continue
        if not (chosen < 0):
            print('  conflict at row', r)
            continue
        chosen = r
    return chosen
print('chosen', run())