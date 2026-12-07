import traceback
import lattice_search.det_analysis as d
r = d._minimal_pivot_echelon([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]])
print('RESULT', r)

def trace_variant(dense):
    n = len(dense); width = len(dense[0])
    d2 = [row[:] for row in dense]
    claimed = [False] * n; pivots = []
    for c in range(width):
        if len(pivots) == n: break
        piv = -1
        for r in range(n):
            if not claimed[r] and d2[r][c]: piv = r; break
        print('RT col', c, 'piv', piv, 'row', d2[piv] if piv >= 0 else None)
        if piv < 0: continue
        for r in range(n):
            if not claimed[r] and r != piv and d2[r][c]:
                print('  RT blocked by', r, d2[r].__class__, repr(d2[r][c]))
                return None
        claimed[piv] = True; pivots.append((piv, c))
        prow = d2[piv]
        for r in range(n):
            if claimed[r]: continue
            row = d2[r]; f = row[c]
            if not f: continue
            base = prow[c]
            for k in range(c, width):
                row[k] = row[k] * base - f * prow[k]
        prow[c] = 1
        for r in range(n):
            if not claimed[r]: d2[r][c] = 0
    if len(pivots) != n: return None
    return pivots
print('VARIANT', trace_variant([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]))