def simulate():
    work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
    lead = [0, 1, 2]
    claimed = [False] * 3
    first = -1
    second = -1
    for r in range(3):
        if claimed[r]:
            continue
        if work[r][0]:
            if first < 0:
                first = r
            else:
                if second < 0:
                    second = r
    return first, second
def simulate2():
    work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
    lead = [0, 1, 2]
    claimed = [False] * 3
    first = -1
    second = -1
    for r in range(3):
        if claimed[r]:
            continue
        if work[r][0]:
            if first < 0:
                first = r
            else:
                if second < 0:
                    second = r
    return first, second
print('simulate', simulate(), simulate2())