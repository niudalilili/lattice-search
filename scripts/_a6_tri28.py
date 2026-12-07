def walk(dense, lead, width, n):
    work = []
    for row in dense:
        work.append(list(row))
    claimed = [False] * n
    status = 'ok'
    for pos in range(width):
        print('  pos', pos, 'claimed', claimed, 'col', [work[r][pos] for r in range(n)])
        first = -1
        second = -1
        for r in range(n):
            if claimed[r]:
                print('    row', r, 'claimed -> skip')
                continue
            if work[r][pos]:
                if first < 0:
                    first = r
                else:
                    if second < 0:
                        second = r
        print('   first', first, 'second', second)
        if first < 0:
            status = 'empty'
            break
        if second >= 0:
            status = 'multi'
            break
        if lead[first] != pos:
            status = 'notlead'
            break
        claimed[first] = True
    return status
dense = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
print(walk(dense, [0,1,2], 3, 3))