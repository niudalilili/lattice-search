def f():
    work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
    claimed = [False, False, False]
    n = 3
    for r in range(n):
        if claimed[r]:
            continue
        if work[r][0]:
            if r > 5:
                print('never')
            else:
                print('r', r)
f()