lead2 = [0, 1, 2]
claimed2 = [False, False, False]
rhs = -1
print('claimed2[lead2[0]]:', claimed2[lead2[0]])
print('lead2[0] < 0:', lead2[0] < 0)
if lead2[0] < 0:
    print('  guard1 fired')
if claimed2[lead2[0]]:
    print('  guard2 fired')
c = -1
if not (c < 0):
    print('  conflict fired')
else:
    print('  no conflict, c stays', c)