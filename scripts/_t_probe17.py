D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
n = 4
claimed = [False] * n
for c in range(n):
    cand = [r for r in range(n) if not claimed[r] and D[r][c]]
    print('col', c, 'cand', cand)
def gate(dense, claim):
    nn = len(dense)
    cl = [False] * nn
    for cc in range(nn):
        cand = [r for r in range(nn) if not cl[r] and dense[r][cc]]
        print('   inner col', cc, 'cand', cand)
gate(D, claimed)
print('--- now with claimed mutated inside gate ---')
def gate2(dense):
    nn = len(dense)
    cl = [False] * nn
    for cc in range(nn):
        cand = [r for r in range(nn) if not cl[r] and dense[r][cc]]
        print('   inner col', cc, 'cand', cand)
        if cand:
            cl[cand[0]] = True
gate2(D)