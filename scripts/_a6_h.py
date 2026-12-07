work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
claimed = [False] * 3
n = 3
out = []
for r in range(n):
    if claimed[r]:
        continue
    if work[r][0]:
        out.append(r)
print('one-liner style', out)
out2 = []
for r in range(n):
    if claim2[r]:
        continue
    if work[r][0]:
        out2.append(r)
claim2 = [False] * 3
print('two-vars', out2)