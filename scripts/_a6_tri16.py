def live_rows(dense, claimed, pos):
    live = []
    for r in range(len(dense)):
        if claimed[r]:
            continue
        if dense[r][pos]:
            live.append(r)
    return live
dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]]
claimed = [False] * 5
for pos in range(5):
    lv = live_rows(dense, claimed, pos)
    print('pos', pos, 'live', lv)
    if len(lv) == 1:
        claimed[lv[0]] = True
print('after, claimed', claimed)
print('bool checks:', bool(-4), bool(4), bool(0))
claimed2 = [False] * 5
print('skip?', [r for r in range(5) if claimed2[r]])