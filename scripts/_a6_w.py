work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
chosen = -1
hits = work[0]
if not len(hits):
    print('guard1 fired')
if hits[1] != 0:
    print('guard2 fired', hits[1])
if not (chosen < 0):
    print('guard3 fired')
chosen = 0
print('chosen after row0:', chosen)
hits = work[1]
if not len(hits):
    print('guard1 fired')
if hits[1] != 0:
    print('guard2 fired', hits[1])
if not (chosen < 0):
    print('guard3: conflict')
    chosen = -2
print('chosen after row1:', chosen)