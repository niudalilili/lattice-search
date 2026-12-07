from lattice_search import det_analysis as D
def trace(src):
    work = [list(r) for r in src]
    claimed = [False] * len(src)
    first = -1
    second = -1
    for r in range(len(src)):
        if claimed[r]:
            continue
        if work[r][0]:
            if first < 0:
                first = r
            else:
                if second < 0:
                    second = r
    return first, second
print('via helper copy', trace([[8,0,0],[6,9,0],[1,2,8]]))
print('walk', D._walk([[8,0,0],[6,9,0],[1,2,8]], [0,1,2], 3, 3))
print('walk2', D._walk([[8,0,0],[6,9,0],[1,2,8]], [0,1,2], 3, 3))