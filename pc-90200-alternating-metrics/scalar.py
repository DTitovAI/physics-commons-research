"""Independent implementation of the classical estimate from Zhang-Cui #2079.
Integer grid interpolation and dyadic subdivision. Python 3.9+, NumPy.
Run with assertions enabled. See proof.md for the mathematical reduction.
"""
import itertools as it
from math import comb, factorial, prod
from fractions import Fraction
from collections import Counter
import numpy as np

def reps(d):
    n=2**d
    unseen = set(range(2**n))
    perms=[]
    for perm in it.permutations(range(d)):
        image=[sum(((x>>i)&1)<<j for i,j in enumerate(perm)) for x in range(n)]
        for v in range(n):
            perms.append([1<<(y^v) for y in image])
    # Ascending canonical representatives under all bit flips and permutations.
    for a in range(2**n):
        if a in unseen:
            bits = [i for i in range(n) if a>>i&1]
            orbit = {sum(row[i] for i in bits) for row in perms}
            assert orbit <= unseen
            unseen.difference_update(orbit)
            yield a
    assert not unseen

def linear(T,p,i):
    return np.moveaxis(np.tensordot(T,p,axes=(1,i)),0,i)

def matrices(r):
    # Ascending powers. Multiplying interpolation by r! clears denominators.
    V = np.array([[x**j for j in range(r+1)] for x in range(r+1)],object)
    W = np.array([[Fraction(int(t)) for t in row] for row in V],object)
    W = np.hstack((W,np.eye(r+1,dtype=object)))
    for i in range(r+1):
        W[i] = W[i]/W[i,i]
        for j in range(r+1):
            if i!=j: W[j] -= W[j,i]*W[i]
    T = np.vectorize(int,otypes=[object])(W[:,r+1:]*factorial(r))
    assert np.array_equal(T@V,factorial(r)*np.eye(r+1,dtype=object))
    # p(x) -> (1+v)^r p(v/(1+v)), then lower/upper half
    # subdivision of sum c_i u^i (1-u)^(r-i) multiplied by 2^r.
    A = np.array([[comb(r-i,j-i) if i<=j else 0 for i in range(r+1)] for j in range(r+1)],object)
    B = np.array([[A[j,i]*2**(r-j) for i in range(r+1)] for j in range(r+1)],object)
    return T,A,B

def grid(d,r,T):
    dims=(r+1,)*d
    X = np.indices(dims,dtype=np.int64).reshape(d,-1)
    # Entries at 0,...,6. Only multiaffine polynomials and pair products
    # are evaluated in fixed precision. Their absolute values fit in int64.
    assert 2*(5*(r+1)**d)**2*(r+1) < 2**62
    def v(s):return np.prod([X[i] for i in range(d) if s>>i&1],axis=0,dtype=np.int64) if s else np.ones(X.shape[1],dtype=np.int64)
    val = [v(s) for s in range(2**d)]
    sig = [(p,(-1)**sum(p[i]>p[j] for i in range(d) for j in range(i+1,d))) for p in it.permutations(range(d))]
    def poly(mask):
        t = [1+4*((mask>>s)&1) for s in range(2**d)]
        deriv = [sum(t[s]*val[s^b] for s in range(2**d) if (s&b)==b) for b in range(2**d)]
        z=deriv[0]
        g=[deriv[1<<i] for i in range(d)]
        M = [[(g[i]*(z-X[i]*g[i]) if i==j else X[j]*(g[i]*g[j]-z*deriv[2**i+2**j])).astype(object) for j in range(d)] for i in range(d)]
        a=sum(e*prod(M[i][j] for i,j in enumerate(p)) for p,e in sig).reshape(dims)
        for i in range(d):
            a=linear(T,a,i)
            assert not np.any(a%factorial(r))
            a=a//factorial(r)
        return a
    return poly

def squares(p):
    # Pay a negative coefficient from symmetric pairs of positive ones.
    a = p.copy()
    r=p.shape[0]-1
    for idx in zip(*np.where(a<0)):
        center=tuple(map(int,idx))
        need=-a[center]
        for step in it.product(*[range(-min(i,r-i),min(i,r-i)+1) for i in center]):
            if step <= (0,)*a.ndim:continue
            x=tuple(i+j for i,j in zip(center,step))
            y=tuple(i-j for i,j in zip(center,step))
            c=min(a[x],a[y],(need+1)//2)
            if c>0:
                a[x]-=c
                a[y]-=c
                a[center]+=2*c
                need-=2*c
                if need<=0:break
        if need>0:return False
    return np.all(a>=0)

def corner(p):
    # Power coefficients at a zero. Look for a strictly positive quadratic
    # bound, then charge higher terms at radius 1/255.
    d=p.ndim
    if p[(0,)*d]<0: return False
    def e(i):return tuple(int(i==j) for j in range(d))
    if any(p[e(i)]<0 for i in range(d)):return False
    def matrix(i,j):
        return (p[tuple(u+v for u,v in zip(e(i),e(j)))]*(2 if i==j else 1)
                - (4000000 if i==j else 0))
    for n in range(1,d+1):
        det=sum((-1)**sum(pm[i]>pm[j] for i in range(n) for j in range(i+1,n))*prod(matrix(i,pm[i]) for i in range(n)) for pm in it.permutations(range(n)))
        if det<=0:return False
    return sum(Fraction(-p[a],255**(sum(a)-2)) for a in it.product(range(p.shape[0]),repeat=d) if sum(a)>2 and p[a]<0) < 2000000

def run(d):
    r=2*d-2
    T,A,B=matrices(r)
    poly=grid(d,r,T)
    stats=Counter()
    def certify(p,raw,depth=0):
        if np.all(p>=0):
            stats["nonnegative"]+=1
            return
        if squares(p):
            stats["squares"]+=1
            return
        if depth==8*d and raw is not None and corner(raw):
            stats["corner"]+=1
            return
        assert depth<12*d, (d,mask,flips,depth)
        i=depth%d
        certify(linear(B,p,i),raw,depth+1)
        certify(linear(B[::-1,::-1],p,i),None,depth+1)
    for mask in reps(d):
        stats["orbits"]+=1
        a=poly(mask)
        for flips in it.product((1,-1),repeat=d):
            raw=a[tuple(slice(None,None,f) for f in flips)]
            p=raw
            for i in range(d):p=linear(A,p,i)
            if d==4 and mask==385: p=p[::-1,::-1,::-1,:]
            certify(p,p)
    print(d,2**(2**d),dict(stats),flush=True)

if __name__=='__main__':
    assert __debug__
    for d in range(2,5):run(d)
