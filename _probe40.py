p=(1<<511)+0x1F3B; q=(1<<511)+0x9A7D
N=p*q; phi=(p-1)*(q-1)
y0=p+q-1
print('N+1-(y0-1) - phi =', N+1-(y0-1)-phi)
print('N+1-y0-phi =', N+1-y0-phi)
print('so need y0-1? y0-1 =', y0-1, 'p+q-1 =', y0)
print('N - p - q - 1 - phi =', N-p-q-1-phi)
