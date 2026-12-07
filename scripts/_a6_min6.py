dense = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
lead = [0, 1, 2]
width = 3
n = 3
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
    print('pos', pos, 'first', first, 'second', second)
    if first < 0:
        status = 'empty'
        break
    if second >= 0:
        status = 'multi'
        break
    claimed[first] = True
    free -= 1
print('status', status, 'free', free)