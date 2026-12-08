dense = [[1, 0, 0, 0], [2, 3, 0, 0], [0, 0, 4, 0], [0, 0, 0, 5]]
n = 4
k = 0
while k < n:
    print(k, dense[k])
    k = k + 1
print('---- enumerate ----')
for idx, row in enumerate(dense):
    print(idx, row)
print('---- range again ----')
for idx in range(n):
    print(idx, dense[idx][0])