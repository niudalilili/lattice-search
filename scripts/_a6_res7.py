dense = [[1, 0, 0, 0], [2, 3, 0, 0], [0, 0, 4, 0], [0, 0, 0, 5]]
select = [0, 1, 2, 3]
m = 0
for r in range(4):
    if r != select[0]:
        continue
    if dense[r][0]:
        m = m + 1
print('m (expect 1):', m)
print('r != select[0] for r=1:', 1 != 0)
print('dense[1][0]:', dense[1][0])