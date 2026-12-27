"""Exact finite diagnostics for the comparison. Python standard library only."""
from fractions import Fraction as Q
from itertools import product, combinations, chain
from math import prod

assert __debug__
def mm(x, y):
    return [[sum(i*j for i,j in zip(r,c)) for c in zip(*y)] for r in x]
def power(x,n):
    r=[[int(i==j) for j in range(len(x))] for i in range(len(x))]
    for _ in range(n):
        r=mm(r,x)
    return r
def det(a):
    return a[0][0]*a[1][1]-a[0][1]*a[1][0]
def tab(f):
    return [[f(i,j) for j in range(2)] for i in range(2)]

# Counting measure. Two patches interact through a shared exterior bit c.
X=list(product(range(2),repeat=3))
K=tab(lambda i,j:1+int(i==j))
N=tab(lambda i,j:j-i)
def weight(j,x,c):
    return 1+(j+1)*int(x==c)
def v(x):
    return prod(weight(j,x[j],x[2]) for j in (0,1))
def kernel(x,y):
    return prod(K[i][j] for i,j in zip(x,y))
A=[[v(x)*kernel(x,y)*v(y) for y in X] for x in X]
def cut(h,j,c):
    if h==1:
        return K
    return tab(lambda a,b:sum(K[a][w]*weight(j,w,c)**2*K[w][b] for w in (0,1)))
def u(h,j,x,y,c):
    return Q(N[x[j]][y[j]],cut(h,j,c)[x[j]][y[j]])
def mark(h,x,y,w,z):
    c=w[2] if h==2 else 0
    if h==1:
        return v(x)*K[x[2]][y[2]]*v(y)*prod(
            K[x[j]][y[j]]+z[j]*N[x[j]][y[j]] for j in (0,1))
    return v(x)*K[x[2]][c]*K[c][y[2]]*v(y)*prod(
        cut(h,j,c)[x[j]][y[j]]+z[j]*N[x[j]][y[j]] for j in (0,1))

def trace_run(h,a,coeff):
    R=power(A,a-h)
    Z=sum(power(A,a)[i][i] for i in range(len(X)))
    e0=e1=e2=diag=Q(0)
    for i,x in enumerate(X):
        for k,y in enumerate(X):
            outer=R[k][i]
            for w in ([None] if h==1 else X):
                c=w[2] if w else 0
                base=A[i][k] if h==1 else A[i][X.index(w)]*A[X.index(w)][k]
                s,t=[coeff[j]*u(h,j,x,y,c) for j in (0,1)]
                p=Q(outer*base,Z)
                e0+=p
                e1+=p*(s+t)
                e2+=p*(s+t)**2
                diag+=p*(s*s+t*t)
            direct=outer*sum((A[i][k] if h==1 else A[i][X.index(w)]*A[X.index(w)][k])*
                prod(1+coeff[j]*u(h,j,x,y, w[2] if w else 0) for j in (0,1))
                for w in ([None] if h==1 else X))
            block=outer*sum(mark(h,x,y,w,coeff) for w in
                ([None] if h==1 else [(0,0,0),(0,0,1)]))
            assert direct==block
    assert e0==1 and e1==0
    # For a positive two by two matrix D, ||D^(-1/2) N D^(-1/2)||^2=1/det D.
    cost=sum(coeff[j]**2*max(Q(1,det(cut(h,j,c))) for c in (0,1)) for j in (0,1))
    assert 0<e2<=diag+cost
    return e2-diag
for h in (1,2):
    cross=[trace_run(h,a,c) for a in (4,6,8) for c in ((1,2),(2,-3),(1,0))]
    assert min(cross)<0<max(cross)
    print('periodic skew calculation, thickness',h,':',len(cross),'runs, nonzero cross terms',sum(bool(x) for x in cross))

# Independent copies with three momentum blocks. Match complex characters
# with conjugates by the exact cyclic character orthogonality relation.
q=[Q(19,20),Q(7,10),Q(7,10)]
ratios=[]
for w1,w2 in product(range(6),repeat=2):
    if not w1+w2:
        continue
    weights=[0,w1,w2]
    vals=[sum(a*a*r**(2*n) for a,r in zip(weights,q)) for n in (0,2)]
    ratios.append(vals[1]/vals[0])
assert max(ratios)==q[1]**4<q[0]**4
print('two-copy ratio outside momentum zero:',max(ratios),'including centered zero mode:',q[0]**4)

# Walsh monomials on a 2 x 2 x 3 spatial array. C flips all signs.
# A nonzero symmetry average of a monomial survives in its eigenspace.
sites=list(product(range(2),range(2),range(3)))
rho=Q(3,4)
def avg(A):
    return {tuple(sorted(((i+x)%2,(j+y)%2,k) for i,j,k in A))
            for x,y in product(range(2),repeat=2)}
sets=list(chain.from_iterable(combinations(sites,i) for i in range(1,len(sites)+1)))
assert len(sets)==4095
full=max(rho**len(S) for S in sets)
even=max(rho**len(S) for S in sets if len(S)%2==0 and avg(S))
assert full==rho and even==full**2 and even<full
pair=(sites[0],sites[1])
assert len(avg(pair))==4
for n in range(15):
    W=rho**(2*n)/len(avg(pair))
    assert W==even**n/4 and (rho**n)**2==4*W
print('Walsh example, complement and projected norms:',full,even,'monomials:',len(sets))

# Hidden global sign with eigenvalue tending to one. Independent fast sign.
# The even complement ignores the global sign. An odd probe detects it.
for m in (8,32,128,512):
    r=1-Q(1,m)
    vals=[1,r,rho,r*rho]
    assert max(vals[1:])==r and max(vals[2:3])==rho
    assert all(1-r**n<=Q(n,m) for n in range(17))
w=[Q(1),Q(2),Q(-3)]
assert all((a*b)*(c*d)==(a*d)*(c*b) for a,b,c,d in product(w,repeat=4))
assert all(a*a>0 for a in w)
print('conjugate-pair test: even gap fixed, largest odd transfer 511/512, rank-one limiting plateau')

runs=0
for spec in ((Q(9,10),Q(2,3),Q(1,5)),(Q(1,9),)*50,(Q(0),),(Q(1,2),)):
    for j in range(1,18):
        R=sum(t**j for t in spec)
        S=sum(t**(2*j) for t in spec)
        deficit=(1+R)**2/(1+S)-1
        assert max(spec)**j<=R<=deficit<=2*R+R**2
        runs+=1
print('projected trace inequalities:',runs,'exact comparisons')
