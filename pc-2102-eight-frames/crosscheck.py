"""Second rational test. Quaternion multiplication, numerical differences
with a uniform analytic Hessian bound, no interval or AD routines."""
from fractions import Fraction as F
from itertools import product
assert __debug__
b = [F(n,10**22) for n in (
 8972656290700845694741,10609647216664731506304,-41840397435216840200084,
 2509174544314464012278,1470759191583826038040448,137250005309101890301688)]
eps,dx,M=F(1,10**13),F(1,10**16),100000

def dot(v,w):
    return sum(x*y for x,y in zip(v,w))
def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
def mul(q,p):
    a,*v=q
    b,*w=p
    return [a*b-dot(v,w)]+[a*x+b*y+z for x,y,z in zip(w,v,cross(v,w))]
def axes(q):
    qc=[q[0]]+[-x for x in q[1:]]
    return [[x/dot(q,q) for x in mul(mul(q,[0]+e),qc)[1:]]
            for e in [[1,0,0],[0,1,0],[0,0,1]]]

def terms(v):
    x,y,z,p,r,s=v
    A=axes([1,F(-3,2),x,y])
    B=axes([1,4,F(-3,5),z])
    N=[cross(i,j) for i,j in zip(A,B)]
    def H(i,j):
        return r*N[0][i]*N[0][j]+s*N[1][i]*N[1][j]-N[2][i]*N[2][j]
    f=[p*a[0]*a[1]+(1-p)*w[0]*w[1] for a,w in zip(A[:2],B[:2])]
    return f+[H(0,0)-H(2,2),H(1,1)-H(2,2),H(0,2),H(1,2)],A,B,N

f,A,B,N=terms(b)
cols=[]
for j in range(6):
    a=b.copy()
    a[j]+=dx
    g=terms(a)[0]
    cols.append([(x-y)/dx for x,y in zip(g,f)])
# Exact Gauss-Jordan on the forward-difference matrix.
mat=[list(row)+[F(j==k) for k in range(6)] for j,row in enumerate(zip(*cols))]
for j in range(6):
    assert mat[j][j]
    mat[j]=[x/mat[j][j] for x in mat[j]]
    for i in range(6):
        if i!=j:
            mat[i]=[x-mat[i][j]*y for x,y in zip(mat[i],mat[j])]
C=[row[6:] for row in mat]
assert all(dot(row,v)==int(i==j) for i,row in enumerate(C) for j,v in enumerate(cols))
norm=max(sum(map(abs,row)) for row in C)
assert norm<30000
assert max(abs(dot(row,f)) for row in C)<eps/4
assert norm*6*M*(6*eps+dx)<F(1,4)
print('Contraction with rational forward differences confirmed.')
assert eps<b[3]<1-eps and eps<b[4]<148-eps and eps<b[5]<14-eps
assert min(dot(N[i],N[j]) for i,j in ((0,0),(0,1),(1,2)))>F(1,100)
frames=[[[c*t for c,t in zip(row,(i,j,i*j))] for row in zip(*R)]
        for R in (A,B) for i,j in product([1,-1],repeat=2)]
for base,W in [(0,[(0,-1,1),(2,0,0),(1,1,0)]),(4,[(3,32,-14),(-41,12,8),(1,2,9)])]:
    for i,T in enumerate(frames):
        if i==base:
            continue
        a,c=[[x-y for x,y in zip(T[k],frames[base][k])] for k in [0,1]]
        assert dot(a,[dot(row,c) for row in W])>F(3,50)
assert 6*eps*12000<F(1,100)
print('Both seed tests confirmed with a margin allowing coordinate perturbations.')
