print('start')
def f(dense):
    n = len(dense)
    print('n =', n)
    width = len(dense[0])
    d = [row[:] for row in dense]
    for c in range(width):
        piv = -1
        for r in range(n):
            if d[r][c]:
                piv = r
                break
        print('col', c, 'piv', piv)
f([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]])
print('done')
