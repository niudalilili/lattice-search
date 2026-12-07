lead = [3, 3, 3, 3]
has_row = [1, 1, 1, 1]
n = 4
width = 4
claimed = [0, 0, 0, 0]
rank = [0, 0, 0, 0]
used = [0, 0, 0, 0]
for pos in range(width):
    pick = -1
    for r in range(n):
        if has_row[r] == 0:
            continue
        if used[r] == 1:
            continue
        if lead[r] != pos:
            continue
        if pick == -1:
            pick = r
    print('pos', pos, 'pick', pick)
    if pick == -1:
        print('   -> empty, break')
        break
    used[pick] = 1