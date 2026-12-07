from lattice_search import det_analysis as D
dn = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
print('walk now:', D._walk_columns(dn, [0, 1, 2], 3, 3))
work = [list(r) for r in dn]
print('propagate row0 ->', D._propagate(work, [0,1,2], [False]*3, [-1]*3, 0, 3))
print('work after propagate:', work)