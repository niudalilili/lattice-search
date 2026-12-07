def walk(dense, lead, width, n):
    work = []
    for row in dense:
        work.append(list(row))
    claimed = [False] * n
    status = 'ok'
    free = n
    for pos in range(width):
        first = -1
        second = -1
        for r in range(n):
            if claimed[r]:
                continue
            if work[r][pos]:
                if first < 0:
                    first = r
                else:
                    if second < 0:
                        second = r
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
        free = free - 1
    return status
dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]]
print('A', walk(dense, [0,1,2,3,4], 5, 5))
print('B', walk([[1,0],[0,1]], [0,1], 2, 2))
print('C', walk([[1,0,0],[0,1,0],[0,0,1]], [0,1,2], 3, 3))
print('D', walk([[8,0],[6,9]], [0,1], 2, 2))