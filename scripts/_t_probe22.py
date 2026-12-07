D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
s = 0
for r in range(len(D)):
    for c in range(len(D)):
        s = s + D[r][c]
print('sum', s)
claimed = [False, False, False, False]
for r in range(4):
    if claimed[r]:
        print(' r', r, 'claimed')
    else:
        print(' r', r, 'free', D[r][0])