p=(1<<511)+0x1F3B; q=(1<<511)+0x9A7D
N=p*q; phi=(p-1)*(q-1)
print('N+1-(p+q-1) == phi ?', N+1-(p+q-1)==phi)
print('N - p - q + 1 == phi ?', N-p-q+1==phi)
print('phi', phi % 1000, 'N-p-q+1', (N-p-q+1)%1000)
print('N - (p-1) - (q-1) =', N-(p-1)-(q-1)==phi)
