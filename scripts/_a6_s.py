from lattice_search import det_analysis as D
dense = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
lead, nlead = D._lead_columns(dense)
st, cl, rk = D._walk_columns(dense, lead, 3, 3)
print('status', st, 'claimed', cl, 'rank', rk)
print('tri', D.triangular_structure([type('S', (), {'poly': {(0,0):8}, 'e_power':0})(), type('S', (), {'poly': {(1,0):9,(0,0):6}, 'e_power':1})()], 'xy'))