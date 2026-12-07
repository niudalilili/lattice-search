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
            if second < 0:
                second = r
print('first', first, 'second', second)
claimed = [False, False, False]
f2 = -1
s2 = -1
for r in range(n):
    if claimed[r]: continue
    if work[r][0]:
        if f2 < 0:
            f2 = r
        else:
            if s2 < 0:
                s2 = r
print('f2', f2, 's2', s2)