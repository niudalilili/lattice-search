D = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
lead = [0, 1, 2]
claimed = [False, False, False]
work = [list(r) for r in D]
n = 3
pos = 0
chosen = -1
for r in range(n):
    if lead[r] < 0:
        continue
    if claimed[lead[r]]:
        continue
    hits = [c for c in range(pos, n) if work[r][c]]
    if len(hits) == 0:
        continue
    if hits[0] != pos:
        continue
    if chosen >= 0:
        chosen = -2
        break
    chosen = r
print('chosen', chosen)