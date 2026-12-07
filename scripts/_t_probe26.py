D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
n = 4
for r in range(n):
    print(r, [c for c in range(4) if D[r][c]])
print('---')
for c in range(4):
    print(c, [r for r in range(n) if D[r][c]])
print('--- claimed toggle')
claimed = [True, False, False, False]
print([r for r in range(n) if not claimed[r]])