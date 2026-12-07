a = [3, 3, 3, 3]
print('a[0] != 0:', a[0] != 0)
print('a[0]:', a[0])
for pos in range(1):
    for r in range(4):
        print('  r', r, 'lead[r]', a[r], 'lead[r] != pos', a[r] != pos)
x = 3
y = 0
print('3 != 0 ?', x != y, '| 3 == 0 ?', x == y)