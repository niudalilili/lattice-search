def run():
    dense = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
    lead = [0, 1, 2]
    n = 3
    chosen = -1
    for r in range(n):
        if lead[r] < 0:
            continue
        hits = [c for c in range(0, n) if dense[r][c]]
        print('row', r, 'hits', hits)
        if len(hits) and hits[0] == 0:
            if chosen < 0:
                chosen = r
            else:
                chosen = -2
                break
    return chosen
print('chosen', run())