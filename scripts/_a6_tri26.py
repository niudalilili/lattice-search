work = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]]
claimed = [False] * 5
n = 5
first = -1
second = -1
pos = 0
for r in range(n):
    if claimed[r]:
        continue
    if work[r][pos]:
        if first < 0:
            first = r
        else:
            if second < 0:
                second = r
print('first', first, 'second', second)