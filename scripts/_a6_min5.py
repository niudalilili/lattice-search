work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
claim2 = [False, False, False]
n = 3
pos = 0
first = -1
sec2 = -1
for r in range(n):
    if claim2[r]:
        continue
    if work[r][pos]:
        if first < 0:
            first = r
        else:
            if sec2 < 0:
                sec2 = r
print('claimed list is very long', claim2)
print('first', first, 'second', sec2)
alpha = -1
for r in range(n):
    if work[r][pos]:
        if alpha < 0:
            alpha = r
        else:
            beta = r
print('alpha', alpha, 'beta', beta)