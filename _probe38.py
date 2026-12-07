p=(1<<511)+0x1F3B; q=(1<<511)+0x9A7D
N=p*q; phi=(p-1)*(q-1); y0=p+q-1
print('N+1-y0 - (phi+1) =', (N+1-y0)-(phi+1))
print('N+1-y0 == phi+1 ?', N+1-y0==phi+1)
print('y0 == p+q-1 ?', y0==p+q-1)
print('N - p - q + 2 - (phi+1)=', N-p-q+2-(phi+1))
