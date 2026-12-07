def walk3(dense, lead):
    n = len(dense)
    claimed = [False] * n
    if not claimed[1]:
        print('  claimed[1] is falsy')
    row = 0
    if not (lead[row] == 0):
        print('  notlead')
    try:
        if lead[5] == 0:
            print('  key 5 exists')
    except KeyError as e:
        print('  KeyError', e)
    return 'done'
print(walk3([[1, 2], [3, 4]], {0: 0, 1: 1}))
print('---- now with if-chain ----')
def walk4(dense, lead):
    for pos in range(1):
        row = 0
        if not (lead[row] == pos):
            return 'notlead'
    return 'ok'
print(walk4([[1, 2]], {0: 0, 1: 1}))
def walk5(dense, lead):
    pos = 0
    row = 0
    if not (lead[row] == pos):
        return 'notlead'
    return 'ok'
print(walk5([[1, 2]], {0: 0, 1: 1}))