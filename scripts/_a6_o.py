from lattice_search import det_analysis as D
dense = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
lead, nlead = D._lead_columns(dense)
print('lead', lead, 'nlead', nlead)
print('nonzero_after row0 from -1', D._nonzero_after(dense[0], -1))
print('nonzero_after row1 from -1', D._nonzero_after(dense[1], -1))
st, cl, rk = D._walk_columns(dense, lead, 3, 3)
print('status', st, 'claimed', cl, 'rank', rk)
print('work copy independent?', D._propagate([[8,0,0],[6,9,0],[1,2,8]], lead, [False]*3, [-1]*3, 0, 3))