"""Exact checks of the mechanical commutator, slot lift and local fourth powers."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Use assertions")

def matrix(n):
    return [[0]*n for _ in range(n)]

def product_matrix(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]

def sub(A,B):
    return [[a-b for a,b in zip(x,y)] for x,y in zip(A,B)]

def bracket(A,B):
    return sub(product_matrix(A,B),product_matrix(B,A))

def lift(A,v):
    # Sparse tensor: keys are ordered four-tuples.
    out={}
    for t,c in v.items():
        for j,k in enumerate(t):
            for i,row in enumerate(A):
                if row[k]:
                    key=t[:j]+(i,)+t[j+1:]
                    out[key]=out.get(key,0)+c*row[k]
    return {k:c for k,c in out.items() if c}

def diff(x,y):
    d={k:x.get(k,0)-y.get(k,0) for k in set(x)|set(y)}
    return {k:c for k,c in d.items() if c}

sites=slot_tests=0
# Rows of the periodic square root for (m,K)=(1,1) and (1,12)
for N,K,row in [(3,1,[F(5,3),F(-1,3),F(-1,3)]),(4,12,[F(9,2),F(-3,2),F(-1,2),F(-3,2)])]:
    Om=[[row[(j-i)%N] for j in range(N)] for i in range(N)]
    assert product_matrix(Om,Om)==[[1+2*K if i==j else -K if (j-i)%N in (1,N-1) else 0
                                    for j in range(N)] for i in range(N)]
    n=4*N
    B=matrix(n)
    for i,j,a in product(range(N),range(N),range(2)):
        u,v=2*i+a,2*N+2*j+a
        B[u][v]=Om[i][j]
        B[v][u]=-Om[i][j]
    Hs=[]
    for i in range(N):
        H=matrix(n)
        u=2*N+2*i
        H[u][u+1],H[u+1][u]=1,-1
        Hs.append(H)
    Bs=[bracket(bracket(H,B),H) for H in Hs]
    for i in range(N):
        j=(i+1)%N
        E=matrix(n)
        for a in range(2):
            u,v=2*N+2*i+a,2*N+2*j+a
            E[u][v],E[v][u]=K,-K
        assert bracket(Bs[i],Bs[j])==E
        sites+=1
        for l in range(n):
            sample={(l,(l+3)%n,(i+l)%n,(j+2*l)%n):1}
            assert diff(lift(Bs[i],lift(Bs[j],sample)),lift(Bs[j],lift(Bs[i],sample)))==lift(E,sample)
            slot_tests+=1

angles=0
for dim in (1,2):
    for v in product(range(-3,4),repeat=2*dim):
        a,b=v[:dim],v[dim:]
        A,B=sum(x*x for x in a),sum(x*x for x in b)
        C=sum(x*y for x,y in zip(a,b))
        ab=[sum((x+s*y)**2 for x,y in zip(a,b)) for s in (1,-1)]
        val=F(A*A+B*B,4)+F(ab[0]**2+ab[1]**2,16)
        assert val==F(3*(A*A+B*B)+2*A*B+4*C*C,8)
        assert val<=F(3*(A*A+B*B)+6*A*B,8)
        angles+=1
print("exact adjacent bracket identities",sites)
print("four-slot checks",slot_tests)
print("scalar and planar angle tests",angles)
