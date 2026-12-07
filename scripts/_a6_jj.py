dn = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
rn1 = dn[1][0]
rn0 = dn[0][0]
print('rn1', rn1)
numeric_zero = rn1 - rn1
print('is_zero', numeric_zero == 0)
dn[1][0] = numeric_zero
print('dn after zeroing row1[0]:', dn)
zeroing_done = 0
print('zeroing_done flag set?', dn[2][0] == 0)
print('still see lt_zero?', 6 > 0)