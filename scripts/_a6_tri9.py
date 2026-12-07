def step(dense, claimed, pos):
    n = len(dense)
    out = []
    for r in range(n):
        if not claimed[r] and dense[r][pos]:
            out.append(r)
    return 'stop'
claimed = [False] * 5
print('A', step([[1]], claimed, 0))
claimed = [False] * 5
print('B', step([[1, 0], [0, 1]], claimed, 0))
claimed = [False] * 5
print('C', step([[8, 0, 0, 0, 0], [6, 9, 0, 0, 0]], claimed, 0))
print('D', step([[1, 0, 0, 0, 0]], claimed, 0))
print('E', step([[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0]], claimed, 0))
print('F', step([[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]], claimed, 0))