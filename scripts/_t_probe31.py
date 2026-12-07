def gateM(dense):
    n = len(dense)
    claimed = [False] * n
    for c in range(n):
        hits = [r for r in range(n) if not claimed[r] and dense[r][c]]
        print(' col', c, 'hits', hits)
print('--- first run ---')
gateM([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]])
print('--- second run same matrix ---')
gateM([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]])
print('--- diagonal ---')
gateM([[2,0,0,0],[0,8,0,0],[0,0,5,0],[0,0,0,3]])
gateM([[2,0,0,0],[0,8,0,0],[0,0,5,0],[0,0,0,3]])