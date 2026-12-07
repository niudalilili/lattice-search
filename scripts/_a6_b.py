def f():
    work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
    claimed = [False, False, False]
    n = 3
    first = -1
    second = -1
    for r in range(n):
        if claimed[r]:
            continue
        if work[r][0]:
            if first < 0:
                first = r
            else:
                print('else at', r)
    return first
print('f', f())
first = -1
second = -1
for r in range(3):
    if [[8,0,0],[6,9,0],[1,2,8]][r][0]:
        if first < 0:
            first = r
        else:
            if second < 0:
                second = r
print('module first', first, 'second', second)