work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
claimed = [False, False, False]
n = 3
pos = 0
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
print('claimed', claimed)
print('first', first, 'second', second)
claimed2 = [False, False, False]
c = 0
for r in range(n):
    if claimed2[r]:
        c += 1
        continue
    c += 10
print('c (expect 30)', c)