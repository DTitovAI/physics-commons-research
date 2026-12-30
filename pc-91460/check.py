"""Independent finite diagnostics only. Run with Python 3 and NumPy."""
import math
import numpy as np

def jacobi(b):
    return np.diag(b, 1)+np.diag(b, -1)

def design(x):
    n = len(x)
    z = np.r_[-x[:0:-1], x]
    diff = np.abs(z[:,None]-z)
    np.fill_diagonal(diff,1)
    logw = -np.log(diff).sum(axis=1)
    v = np.exp((logw-logw.max())*.5)
    v /= np.linalg.norm(v)
    vec = [v.copy()]
    b = []
    for k in range(1,len(z)):
        y = z*v
        if b:
            y -= b[-1]*vec[-2]
        for u in vec:
            y -= (y@u)*u
        b.append(np.linalg.norm(y))
        v = y/b[-1]
        vec.append(v.copy())
    b = np.array(b)
    h = np.cumsum(np.r_[0,2*np.log(b)])
    logm = np.r_[0,np.cumsum(2*np.log(b[::2]/b[1::2]))]
    logk = logm[:-1]+2*np.log(b[::2])
    pars = np.ravel(np.column_stack([logm[:-1],logk])).tolist()+[logm[-1]]
    alt = (-1.)**np.arange(len(z))
    assert max(abs(h[0]-2*np.cumsum(alt*h)+alt*h-pars)) < 5.e-11
    assert max(abs(b-b[::-1])) < 1.e-8
    assert abs(2*b[n-2]**2-sum((-1)**(n-1-i)*t*t for i,t in enumerate(x))) < 1.e-9
    return logw,np.array(vec),b,np.array(pars)

def run(n,rng):
    N = 2*n-1
    d = 8*n/math.sqrt(.25)+N/2
    ell = np.arange(1,N)
    b = np.sqrt(1-((ell-N/2)/d)**2)
    x = np.r_[0.,np.linalg.eigvalsh(jacobi(b))[n:]]
    r = math.ceil(10*d*math.sqrt(1+math.log(n)))
    start = x.copy()
    assert min(np.diff(x))>2/d
    idx = np.arange(1-n,n)
    w,u,b,p = design(x)
    assert max(abs(p)) < .25/16
    for parity in [n%2,1-n%2]:
        ids = np.arange(1 if parity else 2,n,2)
        acc = np.cumsum((r*x[ids]-ids)/2)
        h = np.floor(acc+rng.random(len(ids)))
        new = x.copy()
        new[ids] = (ids+2*np.diff(np.r_[0.,h]))/r
        a,v,b,q = design(new)
        fixed = np.where((idx%2)!=parity)[0]
        diff = a[fixed]-w[fixed]
        assert max(abs(diff)) < 64*d/r
        for mat in (u,v):
            f = math.sqrt(2)*mat[:n-1,fixed]
            assert np.max(abs(f@f.T-np.eye(n-1))) < 1.e-8
        if parity == n%2:
            small = np.where(idx%2==parity)[0]
            T = 2*u[:n-1,small].T@u[:n-1,fixed]
            H = 2*v[:n-1,small].T@v[:n-1,fixed]
            assert np.linalg.norm(T-H,ord=2)<80*d/r
        for cut in set([1,n-1,(n+1)//2]):
            F = math.sqrt(2)*u[:cut,fixed]
            sign = (-1.)**np.arange(cut)
            assert max(abs((F*F*sign[:,None]).sum(0)-(F*F[:,::-1]).sum(0)))<1.e-8
        w,u,x,p = a,v,new,q
    assert max(abs(x-start))<4/r
    t = np.rint(x*r).astype(int)
    assert np.all(np.diff(t)%2==1) and min(np.diff(t))>0
    assert max(abs(p))<.2
    m,k = np.exp(p[::2]),np.exp(p[1::2])
    D = np.diff(np.eye(n),axis=0)/np.sqrt(m)
    B = (D.T*k)@D
    mu,V = np.linalg.eigh(B)
    assert np.max(abs(mu-x*x))<1.e-8
    assert max(abs((V*((-1.)**t))@V[0,:]-np.eye(n)[-1])) < 1.e-7
    return max(abs(p))

if __name__ == '__main__':
    rng = np.random.default_rng(460)
    for lo,hi in [(2,9),(10,25),(26,50),(51,80)]:
        vals = [run(n,rng) for n in range(lo,hi+1) for _ in range(3)]
        print('n = %d..%d, %d designs, max absolute log parameter = %.6f'%(lo,hi,len(vals),max(vals)))
    print('Finite checks passed. These test neither an asymptotic rate nor a universal constant.')

"""Reconstruct a small integer-grid chain by exact rational moments."""
from fractions import Fraction as Q
from math import prod

def test(x):
 n=len(x)
 z=[-a for a in x[:0:-1]]+x
 s=[(-1)**(n-1-i) for i in range(1-n,n)]
 w=[1/abs(prod(a-b for b in z if b!=a)) for a in z]
 m=lambda r:[sum(c*a**k for c,a in zip(r,z))for k in range(4*n-3)]
 u=m(w)
 for sign in (1,-1):
  v=m([2*a if t==sign else 0 for a,t in zip(w,s)])
  assert u[:2*n-2]==v[:2*n-2]
 assert u[2*n-2]!=v[2*n-2]
 def norms(s,k):
  p,q=[Q(1)],[];h=[]
  for j in range(k):
   h.append(sum(a*b*s[c+d] for c,a in enumerate(p)for d,b in enumerate(p)))
   v=[Q(0)]+p
   if q:
    for l,t in enumerate(q): v[l]-=t*h[-1]/h[-2]
   q,p=p,v
  return h
 h=norms(u,2*n-1)
 b=[y/x for x,y in zip(h,h[1:])]
 assert b==b[::-1]
 assert 2*b[n-2]==sum(a*a*t for t,a in zip(s[n-1:],x))
 param=[Q(1)]
 for j,k in enumerate(b):param.append(param[-1]*(1/k if j%2 else k))
 assert param==param[::-1]
 for j,c in enumerate(param):
  assert h[0]*prod(h[t]**(-2*(-1)**t) for t in range(j))*h[j]**(-(-1)**j)==c
for n in range(2,19):
 test([Q((64*i-2*(i**3//(3*n*n))+(i%2)),16*n) for i in range(n)])
print('Exact quadratures, alternating norms and middle trace identity passed at n=2..18')
