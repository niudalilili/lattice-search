def f():
    first = -1
    second = -1
    for r in range(3):
        if [[8,0,0],[6,9,0],[1,2,8]][r][0]:
            if first < 0:
                first = r
            else:
                if second < 0:
                    second = r
    return first, second
print('f()', f())
first = -1
for r in range(3):
    if [[8,0,0],[6,9,0],[1,2,8]][r][0]:
        if first < 0:
            first = r
            print('  set first', r)
        else:
            print('  else branch at r', r)
print('first', first)