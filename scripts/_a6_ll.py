def choose(dn):
    chosen = -1
    for r in range(len(dn)):
        if not (chosen < 0):
            chosen = -2
            break
        chosen = r
    return chosen
print('choose 3 rows ->', choose([[1], [1], [1]]))
def choose2(dn):
    chosen = -1
    for r in range(len(dn)):
        if chosen >= 0:
            chosen = -2
            break
        chosen = r
    return chosen
print('choose2 3 rows ->', choose2([[1], [1], [1]]))
c = -1
print('c < 0 ?', c < 0, '| not(c<0) ?', not (c < 0), '| c >= 0 ?', c >= 0)