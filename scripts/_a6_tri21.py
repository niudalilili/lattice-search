from lattice_search import det_analysis as D
dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]]
lead, nlead = D._lead_columns(dense)
print('lead', lead, nlead)
st, cl = D._walk(dense, lead, 5, 5)
print('status', st, 'cleared', cl)