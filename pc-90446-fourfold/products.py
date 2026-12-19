"""Second representation of the linear equations. All entries are small Gaussian integers."""
from itertools import combinations
import check as k
def star(A):return [list(x) for x in zip(*[[a.conjugate() for a in row] for row in A])]
def times(A,B):return [[sum(x*y for x,y in zip(u,v)) for v in zip(*B)] for u in A]
def plus(A,B):return [[a+b for a,b in zip(x,y)] for x,y in zip(A,B)]
def Q(x):
    t,u,v,w=x
    return [[t+1j*w,1j*u-v],[1j*u+v,t-1j*w]]
def lift(L):return [[Q(L[i//2][j//2])[i%2][j%2] for j in range(8)] for i in range(8)]
def gram(s):
    F=sum((Q(k.unit(i,s if i==3 else 1)) for i in range(4)),[])
    return times(F,star(F))
def block(M,a):return [row[2*a:2*a+2] for row in M[2*a:2*a+2]]
B=[[[h[i//2]*h[j//2]*int(i%2==j%2) for j in range(8)] for i in range(8)] for h in k.h]
def compare(v,s):
    E,F=gram(1),gram(s)
    D=lift(k.block(v))
    raw=list(k.equations(s,v))
    actual=[]
    for a in range(4):
        actual.append(block(plus(times(E,D),times(D,F)),a))
        for R in B:
            words=[(R,E,D),(R,D,F),(E,R,D),(D,R,F),(E,D,R),(D,F,R)]
            M=[[0]*8 for _ in range(8)]
            for X,Y,Z in words:M=plus(M,times(times(X,Y),Z))
            actual.append(block(M,a))
    assert actual==[Q(raw[i:i+4]) for i in range(0,80,4)]
for s in (1,-1):
    for j in range(24):compare([int(i==j) for i in range(24)],s)
    print('All 24 columns agree by direct matrix products, sector',s)
# Verify the negative compression under the sign-reversing row swap.
for v in k.kernel(1):
    D=k.block(v)
    p=[0,2,1,3]
    for i,j,l in ((1,2,3),(2,3,1),(3,1,2)):
        assert k.total(D[0][p[i]],D[p[j]][p[l]])==k.zero
# Discrete action in Theorem 2, without matrices, including the fourth index.
for n in (4,8,16):
    P=lambda t:(t[1],t[0],t[3],t[2])
    R=lambda t:(t[2],t[3],t[0],t[1])
    for a in range(n):
        for b in range(n):
            for c in range(n):
                if len({a,b,c})<3:continue
                t=(a,b,c,a^b^c)
                assert len(set(t))==4 and P(P(t))==R(R(t))==t and P(R(t))==R(P(t))
print('PASS: reversed orientation and sample Walsh actions')
