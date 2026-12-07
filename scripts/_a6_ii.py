chosen = -1
hits = [0, 1]
pos = 0
print('A:', len(hits) < 1 or hits[0] != pos)
if len(hits) < 1 or hits[0] != pos:
    print('   -> continue taken')
print('B:', not (chosen < 0))
if not (chosen < 0):
    print('   -> conflict')
else:
    print('   -> no conflict, chosen =', chosen)
chosen = 0
print('after first row chosen =', chosen)