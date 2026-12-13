"""Exact spatial tests, with skew-symmetric integer Fourier coefficients times i.
Fields here are test polynomials, not purported stationary solutions.
"""
from itertools import product
from random import Random

def add(a,b): return tuple(x+y for x,y in zip(a,b))
def neg(a): return tuple(-x for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def square(a): return dot(a,a)
def sub(a,b): return add(a,neg(b))
def mul(s,a): return tuple(s*x for x in a)
def skew(p,q): return tuple(p[j]*q[k]-p[k]*q[j] for j,k in [(1,2),(2,0),(0,1)])

def polynomial(seed):
    rng=Random(seed)
    v={}
    for x,y,z in product(range(-2,3),range(-2,3),range(3)):
        p=x,y,z
        if p>(0,0,0): v[p]=skew(p,tuple(rng.randrange(-5,6) for _ in range(3)))
    for x in (7,8,9,10,15,16):
        for y,z in product(range(-1,2),(0,1)):
            p=x,y,z
            v[p]=skew(p,tuple(rng.randrange(-2,3) for _ in range(3)))
    v.update({neg(p):neg(q) for p,q in v.items()})
    assert all(dot(p,q)==0 for p,q in v.items())
    return v

def check(seed):
    v=polynomial(seed)
    N=8
    horizontal=sum(square(q[:2]) for q in v.values())
    observed=sum((N*N-square(p))*square(q[:2])
                 for p,q in v.items() if not p[2] and square(p)<N*N)
    cap=sum((N*N if p[2] else min(square(p),N*N))*square(q[:2]) for p,q in v.items())
    assert cap==N*N*horizontal-observed
    def pair(k):
        # Sum the three components of the vertically averaged advective flux divergence.
        bare=base=err=(0,0,0)
        for p,P in v.items():
            q=sub(k,p)
            if q not in v: continue
            Q=v[q]
            beta=not p[2] and square(p)<=N*N
            gamma=not q[2] and square(q)<=N*N
            t=mul(-dot(k,P),Q)
            bare=add(bare,t)
            if beta and gamma: base=add(base,t[:2]+(0,))
            if beta: base=add(base,(0,0,t[2]))
            if p[2] or ((not beta or not gamma) and min(square(p),square(q))>N*N//4):
                err=add(err,t[:2]+(0,))
            if not beta: err=add(err,(0,0,t[2]))
        assert bare==add(base,err)
        return dot(v.get(k,(0,0,0)),err)
    x=[pair((i,j,0)) for i,j in product(range(-2,3),repeat=2) if i*i+j*j<=4]
    assert any(x)
    # Exact cancellation on a closed spectral test field (no aliasing).
    a={p:P for p,P in v.items() if not p[2] and square(p)<=4}
    for group in (slice(0,2),slice(2,3)):
        assert sum(dot(k,P)*dot(a[sub(k,p)][group],W[group])
                   for k,W in a.items() for p,P in v.items() if sub(k,p) in a)==0
    return len(x)

if __name__=='__main__':
    if not __debug__: raise RuntimeError("enable assertions")
    count=sum(check(seed) for seed in range(12))
    print("12 divergence-free fields: spectral measurement identity exact")
    print(count,"projected flux coefficients: all three components exact")
    print("24 horizontal or vertical transport cancellations exact")
