dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0]]
lead = {0: 0, 1: 1, 2: 2}
n = 3
claimed = [False] * n
pos = 0
holders = [r for r in range(n) if not claimed[r] and dense[r][pos]]
print('holders', holders)
if len(holders) > 1:
    print(' -> multi')
if not holders:
    print(' -> empty')
row = holders[0]
print('row', row)
if not (lead[row] == pos):
    print(' -> notlead')
print('survived')

def f(dense, lead):
    n = len(dense)
    claimed = [False] * n
    out = []
    pos = 0
    holders = [r for r in range(n) if not claimed[r] and dense[r][pos]]
    out.append(holders)
    row = holders[0]
    cond = (lead[row] == pos)
    out.append(cond)
    if not cond:
        return out, 'notlead'
    return out, 'ok'
print(f(dense, lead))