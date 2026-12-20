"""Upper sums over all wall distances. Python 3.9+, integer arithmetic."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
from math import isqrt
from fractions import Fraction as F
D,N,Q,U=500,512,10**6,10**8
m=10*D
R=719
# upper cosine on each strip
W=[isqrt((Q*Q*(N*N-j*j))//(N*N))+1 for j in range(N)]
W[0]=Q
assert W==sorted(W,reverse=True)
assert all(w*w*N*N >= Q*Q*(N*N-j*j) for j,w in enumerate(W))
def upper(i):
 acc=0
 den0=(i*i+D*D)*Q + R*R*(D*D*Q//1000000)
 for w in W:
  a=2*D*((i+1)*w-D*Q)
  if a<=0:break
  b=den0-2*i*D*w
  assert b>0
  acc+=(a*U+b-1)//b
 return acc
S=N*U
B=[0]*D+[upper(i) for i in range(D,m)]+[(2*S+8)//9]
M=B.copy()
for i in reversed(range(m)):M[i]=max(M[i],M[i+1])
T=37*D//5
A,i=max((B[i]+M[max(0,T-i-1)],i) for i in range(m+1))
print('largest numerator, denominator, cell:',A,S,i)
assert A==50648396992 and A<S and M[0]<S
assert F(37,5)-F(22,7)>0 and (F(37,5)-F(22,7))**2>35*F(R,1000)**2
print('strict contradiction at and above a=37/10')

# Independent grid. Ceil instead of floor+1. Bound the two distances by
# grouping their smaller one in [0, 37/10] or putting both above it.
def second_mesh():
    H, J, P, V = 625, 625, 10**7, 10**7
    # Split at multiples of 1/H. The endpoint 37/10 need not be on the grid.
    end = 9 * H
    threshold = 37 * H // 5
    assert threshold*5==37*H
    cosines = []
    for j in range(J):
        t=P*P*(J*J-j*j)
        c=isqrt(t)//J
        if (c*J)**2<t:
            c+=1
        assert ((c-1)*J)**2 < t <= (c*J)**2
        cosines.append(c)
    values=[0]*H
    base=(719*H)**2 * P//10**6
    assert F(base,H*H*P)==F(719,1000)**2
    for k in range(H,end):
        v=0
        for c in cosines:
            num=2*H*max(0,(k+1)*c-H*P)
            den=base+(k-H)**2*P+2*k*H*(P-c)
            v-=-num*V//den
        values.append(v)
    values.append(-(-2*J*V//8))
    upper=values[:]
    for k in range(end-1,-1,-1):
        if upper[k]<upper[k+1]:
            upper[k]=upper[k+1]
    # If d <= d' and d in cell k, then d' >= max(k/H,37/5-(k+1)/H).
    answer=max(values[k]+upper[max(k,threshold-1-k)] for k in range(end+1))
    print('second grid upper sum:',answer,'/',J*V)
    assert answer<J*V
second_mesh()
