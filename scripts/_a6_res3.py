row = [2, 3, 0, 0]
cell = row[0]
val = row[0]
print('row[0] is', val, '| bool', bool(val), '| cell', cell)
if cell:
    print('  truthy branch, value:', cell)
if row[0]:
    print('  direct truthy, value:', row[0])
print('2 == 0 ?', 2 == 0)
print('not 2 ?', not 2)
matrix = [[1, 0, 0, 0], [2, 3, 0, 0]]
print('matrix[1][0]', matrix[1][0])
x = 2
print('x:', x, 'x > 0:', x > 0, 'x < 0:', x < 0)
print('lead[r] < pos with lead=[0], pos=0:', [_ for _ in [0]])