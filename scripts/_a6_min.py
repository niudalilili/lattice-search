work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
claimed = [False] * 3
pos = 0
first = -1
second = -1
if work[0][0]:
    if first < 0:
        first = 0
    else:
        if second < 0:
            second = 0
print('after row0: first', first, 'second', second)
if work[1][0]:
    if first < 0:
        first = 1
    else:
        if second < 0:
            second = 1
print('after row1: first', first, 'second', second)
print('8 > 0?', 8 > 0, 'first < 0 with first=-1', -1 < 0)