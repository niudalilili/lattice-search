status = 'ok'
for pos in range(3):
    first = -1
    second = -1
    for r in range(3):
        if first < 0:
            first = r
        else:
            if second < 0:
                second = r
    print('pos', pos, 'first', first, 'second', second)
ok = (status == 'ok')
print('ok', ok)