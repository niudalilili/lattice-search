def probe(dn, print_debug):
    lead = [0, 1, 2]
    claimed = [False] * 3
    for pos in range(3):
        chosen = -1
        for r in range(3):
            if lead[r] < 0:
                continue
            if claimed[lead[r]]:
                continue
            hits = [c for c in range(pos, 3) if dn[r][c]]
            if print_debug:
                print('   pos', pos, 'row', r, 'hits', hits)
            if len(hits) < 1 or hits[0] != pos:
                continue
            if not (chosen < 0):
                chosen = -2
                break
            chosen = r
        print('pos', pos, 'chosen', chosen)
        if chosen < 0:
            break
        claimed[pos] = True
dn = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
probe(dn, True)