"""Rational finite polynomial spaces on a symmetry axis. No matrix library."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
if not __debug__:raise RuntimeError("assertions required")
def add(*seq):
    return tuple(sum((p[i] if i<len(p) else 0) for p in seq) for i in range(max(map(len,seq))))
def mul(*seq):
    o=(Q(1),)
    for p in seq:
        a=[Q(0)]*(len(o)+len(p)-1)
        for i,u in enumerate(o):
            for j,v in enumerate(p):a[i+j]+=u*v
        o=tuple(a)
    return o
def moment(p):
    return sum((a/(i+1) for i,a in enumerate(p) if i%2==0),Q(0))
def posdef(K,N,t):
    # Exact unpivoted elimination up to the first failed Sylvester test.
    X=[[a-t*b for a,b in zip(r,s)] for r,s in zip(K,N)]
    while X:
        if X[0][0]<=0:return False
        X=[[row[j]-row[0]*X[0][j]/X[0][0] for j in range(1,len(X))] for row in X[1:]]
    return True
def bounds(tau,R,weight,c,zconn,d):
    # weight = b^(-1), zconn multiplies dz. z is cosine of polar angle.
    plus=(Q(1,2),Q(tau,2))
    minus=(Q(1,2),-Q(tau,2))
    def Tf(f):
        der=tuple(i*a for i,a in enumerate(f) if i)
        return add(f,mul((tau,1),add(der,mul((Q(1,2),),zconn,f))))
    basis=[(0,)*i+(1,) for i in range(d)]
    K=[];N=[]
    for f in basis:
        K.append([R*(moment(mul(weight,Tf(f),Tf(g),minus))-moment(mul(c,f,g,plus))) for g in basis])
        N.append([2*moment(mul(weight,f,g,plus)) for g in basis])
    assert all(isinstance(x,Q) for row in K+N for x in row)
    assert posdef(N,N,0)
    a,b=Q(-4),Q(4)
    assert posdef(K,N,a) and not posdef(K,N,b)
    for _ in range(44):
        t=(a+b)/2
        if posdef(K,N,t):a=t
        else:b=t
    return a,b
one=(1,)
zero=(0,)
def each(R,w,c,z,d=6):
    return [bounds(tau,R,w,c,z,d) for tau in (1,-1)]
def display(pair):
    return " ".join("%.10f"%float((a+b)/2) for a,b in pair)
print("Finite Ritz tests. Each column gives a rounded midpoint for tau=+1 or -1.")
print("Exact bracketing width before rounding =",Q(8,2**44))
for tau,d in product((1,-1),(1,3,6)):
    a,b=bounds(tau,1,one,one,zero,d)
    assert a<0<=b
print("Minkowski round zero enclosed at d=1,3,6 in both sectors.")
eps=Q(1,10)
c=(-eps/2,0,3*eps/2)
for d in (1,3,6):
    pair=each(1,one,c,zero,d)
    print("Quadrupole d=%d"%d,display(pair))
    if d==1:assert all(a<Q(1,2)<=b for a,b in pair)
    else:assert all(b<Q(1,2)-eps**2/70 for a,b in pair)
for t in (Q(1,32),Q(1,256),Q(1,2048)):
    pair=each(1,one,zero,(t,))
    slope=(pair[0][0]-pair[1][0])/(2*t)
    assert abs(slope-Q(1,3))<t*t
    print("Connection t=%s"%t,display(pair),"slope %.9f"%float(slope))
# m=2+3z/5, w=(9/10)grad z. b^{-1}=1+(2m-div w)/r.
for R in (100,1000,10000,100000):
    weight=(1+Q(4,R),Q(3,R))
    good=each(R,weight,one,(Q(9,10*R),))
    bad=each(R,weight,one,zero)
    for j,tau in enumerate((1,-1)):
        target=2-Q(tau,5)
        assert abs(good[j][1]-target)<24/R
        assert abs(bad[j][1]-(target-Q(3*tau,10)))<24/R
    print("Cut r=%d"%R,display(good),"dropped Z",display(bad))
print("Expected limits (1.8, 2.2), dropped Z (1.5, 2.5).")
print("These brackets concern finite subspaces, without a continuum truncation estimate.")
