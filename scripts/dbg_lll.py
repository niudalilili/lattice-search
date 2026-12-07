
from flint import fmpz_mat
B = [[1,0,0],[0,1,0],[0,0,1]]
B[0] = [a + 5*b for a,b in zip(B[0], B[1])]
B[2] = [a - 7*b for a,b in zip(B[2], B[0])]
print("in :", B)
A = fmpz_mat(B)
print("doc:", (A.lll.__doc__ or "")[:400])
A.lll()
print("after default:", A.tolist())
C = fmpz_mat(B)
C.lll(delta=0.99)
print("after delta=0.99:", C.tolist())
