dense = [[1, 0, 0, 0], [2, 3, 0, 0], [0, 0, 4, 0], [0, 0, 0, 5]]
lead = [0, 1, 2, 3]
target = 0
owner = []
for r in range(4):
    if lead[r] == target:
        owner.append(r)
print('owners of col', target, ':', owner)
print('--- two-level ---')
for pos in range(4):
    owners = []
    for r in range(4):
        if lead[r] == pos:
            owners.append(r)
    print('pos', pos, 'owners', owners)
print('--- with matrix lookup ---')
for pos in range(4):
    owners = []
    for r in range(4):
        if lead[r] == pos:
            owners.append(r)
    if owners:
        print('pos', pos, 'owner', owners[0], 'row', dense[owners[0]])