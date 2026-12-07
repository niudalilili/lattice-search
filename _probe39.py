p=(1<<511)+0x1F3B; q=(1<<511)+0x9A7D
N=p*q; phi=(p-1)*(q-1); y0=p+q-1
d=65537*4+1
while True:
    try:
        e=pow(d,-1,phi); break
    except ValueError:
        d+=2
k=(e*d-1)//phi
print('bitlen k', k.bit_length(), 'e', e.bit_length())
print('(k*(N+1-y0)+1) % e =', (k*(N+1-y0)+1) % e)
f={(1,0):N+1,(1,1):-1,(0,0):1}
def ev(pol,x,y): return sum(c*x**i*y**j for (i,j),c in pol.items())
print('f(k,y0) =', ev(f,k,y0) % e, ' f(k,y0) - (ed+k) =', ev(f,k,y0)-(e*d+k))
print('k*phi+1 == ed ?', k*phi+1==e*d, (k*phi+1-e*d))
print('e*d % e', (e*d)%e)
