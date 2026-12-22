"""PC-14213. Direct small-system checks, no third-party packages. Run with assertions."""
from itertools import product
from math import sqrt, isclose
from fractions import Fraction as F

assert __debug__
def near(a,b):
    assert isclose(a,b,rel_tol=3e-11,abs_tol=3e-12),(a,b)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))
def scale(t,x):
    return tuple(t*a for a in x)
def weight(x):
    return dot(x,x)
def merge(vs):
    return tuple(sum(t) for t in zip(*vs))
g=(1.,0.,0.)
z=(0.,1.,0.)
x=(0.,sqrt(.5),sqrt(.5))
def run(m,e):
    psi=merge((scale(sqrt(1-e),g),scale(sqrt(e),x)))
    t=scale(sqrt(.5),merge((g,x if m%2 else z)))
    def split(j,v):
        axis=t if j==m else (z if j%2==0 else x)
        a=scale(dot(axis,v),axis)
        if j<m:
            a=merge((a,scale(v[0],g)))
        return a,sub(v,a)
    def paths(times):
        d={():psi}
        for j in times:
            d={h+(i,):u for h,v in d.items() for i,u in enumerate(split(j,v))}
            near(sum(map(weight,d.values())),1)
            near(weight(sub(merge(d.values()),psi)),0)
        return d
    merged=paths(range(m+1))
    for parity in (0,1):
        times=list(range(parity,m+1,2))
        v=paths(times)
        for a,u in v.items():
            coarse=merge([w for h,w in merged.items() if tuple(h[i] for i in times)==a])
            near(weight(sub(coarse,u)),0)
            for b,w in v.items():
                if a!=b:
                    near(dot(u,w),0)
        wrong={h:(weight(u) if any(b for b,i in zip(h,times) if i<m) else 0) for h,u in v.items()}
        mass=sum(wrong.values())
        assert mass<=e+1e-11
        # Extra product sector factors out. Check every original conditional.
        for h,u in v.items():
            pi=.5/len(v)+.5*(wrong[h]/mass if mass else 1/len(v))
            assert pi>0
            assert wrong[h]/(weight(u)+pi)<=2*e+1e-11
    for j in range(m):
        near(weight(split(j,psi)[1]),e/2 if j%2==0 else 0)
        near(sum(weight(u) for h,u in merged.items() if h[j]),e/2)
    N=2**m
    a,b=sqrt((1-e)/2),sqrt(e/N)/2
    keep=[]
    for h in product((0,1),repeat=m):
        sign=(-1)**dot(h[:-1],h[1:])
        amp=dot(merged[h+(0,)],t)
        near(amp,(a if not any(h) else 0)+sign*b)
        if sign>0:
            keep.append(merged[h+(0,)])
    H=len(keep)
    assert 2*H == N+2**((m+1)//2)
    d=weight(merge(keep))-sum(map(weight,keep))
    near(d,2*a*b*(H-1)+b*b*H*(H-1))
    half=H//2
    near(dot(merge(keep[:half]),merge(keep[half:])),(a+half*b)*(H-half)*b)
    budget=N*2*e
    assert .5*d+1e-11>=sqrt(budget)/(16*sqrt(2))+budget/128
    return d
def binary_identity():
    # Noncommuting rational projections and nonunit inputs.
    for i,j in product(range(-3,4),repeat=2):
        a,b=map(F,(i,j))
        u=(F(3,5),F(4,5))
        y=scale(dot(u,(a,b)),u)
        z1=sub((a,b),y)
        assert weight(sub(y,(a,0)))+weight(sub(z1,(0,b)))==2*(y[1]**2+z1[0]**2)
    # An intentionally false extension of (3) to a general PVM.
    v=(F(1,3),F(2,3),F(2,3))
    cols=[sub(tuple(F(i==j) for j in range(3)),scale(2*v[i],v)) for i in range(3)]
    u=(1,1,1)
    paths=[scale(dot(col,u),col) for col in cols]
    lhs=sum(weight(sub(w,tuple(F(i==j) for j in range(3)))) for i,w in enumerate(paths))
    rhs=2*sum(weight(w)-w[i]**2 for i,w in enumerate(paths))
    assert lhs!=rhs
    print("Binary identity: 49 exact inputs. Ternary control:",lhs,"!=",rhs)
if __name__=="__main__":
    binary_identity()
    for m in range(1,11):
        for e in (0.,2.**(-m-10),2.**(-m-1),.125,.5):
            run(m,e)
    print("Direct paths, parents, coarse sums, overlaps and padded conditionals: 50 cases passed.")
    for m in (2,4,6,8,10):
        print("m =",m,"  padded discrepancy at epsilon = 2^(-m):",round(.5*run(m,2.**(-m-1)),9))
