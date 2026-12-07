D = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
rows = [D[0], D[1], D[2]]
print('same object?', rows[0] is D[0])
rows2 = [r for r in D]
print('rows2[0] is D[0]', rows2[0] is D[0])
import copy
r3 = [list(r) for r in D]
r3[0][0] = 99
print('after mutating copy, D[0][0]', D[0][0])
row = rows[2]
print('row is alias', row is D[2])
row[0] = 77
print('D[2][0] now', D[2][0])