from lattice_search import det_analysis as D
dense = [[4, 0, 0, 0], [1, 6, 0, 0], [-3, 5, 3, 0], [-5, -4, -3, 1]]
lead = [0, 1, 2, 3]
has_row = [1, 1, 1, 1]
n = 4
width = 4
pos = 0
pick = []
for r in range(n):
    if has_row[r] == 1 and lead[r] == pos:
        pick.append(r)
print('pick for pos0:', pick)
mine_val = 0
mine = mine_val - 1
print('mine:', mine)
cnt = 0
for r in range(n):
    if r == mine:
        continue
    print('  r', r, 'lead', lead[r], 'lead<pos?', lead[r] < pos)
    cnt = cnt + 1
print('cnt', cnt)