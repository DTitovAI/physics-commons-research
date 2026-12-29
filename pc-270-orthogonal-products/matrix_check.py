"""Finite-dimensional consistency tests of the exterior-square identities.
Uses only block-positive examples known by construction. No inference from sampling.
"""
from itertools import combinations
import numpy as np
rng=np.random.default_rng(70303)
sq=lambda t: float(np.vdot(t,t).real)
def draw(shape):return rng.normal(size=shape)+1j*rng.normal(size=shape)
def psd(d):
    y=draw((d,int(rng.integers(1,d+1))))
    x=y@y.conj().T
    return x/x.trace().real
def partial(w,a,b):
    z=w.reshape(a,b,a,b)
    return z.trace(axis1=1,axis2=3)
def defect(w,a,b,delta):
    x=partial(w,a,b)
    h=partial(w-w@w,a,b)
    z=w.reshape(a,b,a,b).transpose(0,2,1,3)
    d=(np.einsum('ik,lj->ijkl',x,x)-np.einsum('ijab,klab->ijkl',z,z.conj())).reshape(a*a,a*a)
    assert np.linalg.eigvalsh(h).min()>-1e-10
    assert abs(h.trace()-delta)<1e-10 and sq(d)<=delta**2+1e-10
    assert sq(partial(d,a,a)-h)<1e-20
    assert sq(d.reshape(a,a,a,a).trace(axis1=0,axis2=2)-h.conj())<1e-20
    return sq(h),sq(d)
def geometry(a,b):
    n=a*b
    i,j=np.array(list(combinations(range(n),2))).T
    rows=i*n+j
    idx=np.arange(n*n).reshape(a,b,a,b).transpose(2,1,0,3).ravel()[rows]
    # matrix of swap on wedge basis
    R=(idx[:,None]==rows[None,:]).astype(float)-(idx[:,None]==(j*n+i)[None,:])
    assert sq(R@R-np.eye(len(i)))==0
    return i,j,R
def test(w,a,b,g):
    n=a*b
    delta=1-sq(w)
    da,qa=defect(w,a,b,delta)
    db,qb=defect(w.reshape(a,b,a,b).transpose(1,0,3,2).reshape(n,n),b,a,delta)
    i,j,R=g
    M=len(i)
    u=w[np.ix_(i,i)]*w[np.ix_(j,j)]-w[np.ix_(i,j)]*w[np.ix_(j,i)]
    Omega=u+R@u@R
    for d,q,sign in [(da,qa,1),(db,qb,-1)]:
        A=(np.eye(M)+sign*R)/2
        assert 16*sq(A@u@A)<=delta**2+2*d+q+1e-10
    wvals=np.linalg.eigvalsh(w)[::-1]
    z=np.sort(wvals[i]*wvals[j])
    t=z+z[::-1]
    assert sq(t)<=sq(Omega)+1e-10 and sq(Omega)<=delta**2+(da+db)/2+1e-10
    p=(da+db)/(2*delta**2) if delta>1e-9 else 0.
    assert t[:3].sum()<=delta*(3/M+np.sqrt((1.5-9/M)*(1+p-1/M)))+1e-8
    if M==6 or p<=.5+4/(M-6):
        assert sum(wvals[:3])<=1.5+1e-10
    if a==b==5:assert wvals[3:15].sum()>=-1e-10
    return p,sum(wvals[:3])
for a,b,trials in [(2,2,10),(3,3,55),(3,4,30),(5,5,8)]:
    g=geometry(a,b)
    n=a*b
    for _ in range(trials):
        v=psd(n).reshape(a,b,a,b).transpose(2,1,0,3).reshape(n,n)
        l=rng.random()
        w=l*psd(n)+(1-l)*v
        test(w,a,b,g)
    print(a,b,'checked',trials,'random decomposable witnesses')
    x=np.zeros((a,b))
    x[0,0]=x[1,1]=2**(-.5)
    w=np.einsum('ij,kl->kjil',x,x).reshape(n,n)
    p,s=test(w,a,b,g)
    assert abs(s-1.5)<1e-10
    print('Bell equality',s)
    x=np.zeros((n,n))
    x[0,0]=x[1,1]=.5
    assert abs(test(x,a,b,g)[0]-.75)<1e-10
# Choi map, in the cyclic convention with two positive diagonal entries in each row.
w=np.zeros((9,9))
for i in range(3):
    w[i*4,i*4]=w[3*i+(i+1)%3,3*i+(i+1)%3]=1
    for j in range(3):
        if i!=j:w[4*i,4*j]=-1
print('Choi witness (mean purity and s)',test(w/6,3,3,geometry(3,3)))
