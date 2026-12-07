dn = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
n = 3
chosen = -1
for r in range(n):
    h = dn[r]
    is_hold = h[0] != 0
    if is_hold:
        continue
    if not (chosen < 0):
        chosen = -2
        print('  conflict at', r)
        break
    chosen = r
print('chosen', chosen)