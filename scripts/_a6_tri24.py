dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]]
lead = [0, 1, 2, 3, 4]
width = 5
n = 5
work = [list(r) for r in dense]
claimed = [False] * n
for pos in range(width):
    piv = -1
    for r in range(n):
        if claimed[r]: continue
        if work[r][pos]:
            piv = r
            break
    print('pos', pos, 'piv', piv, 'colvals', [work[r][pos] for r in range(n)])
    later = 0
    for r in range(n):
        if claimed[r]: continue
        if r != piv and work[r][pos]:
            later += 1
    print('   later', later)
    if piv < 0 or later:
        break
    claimed[piv] = True