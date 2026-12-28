"""Internal checks by alternative identities, using no floating point."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement as cwr
from math import isqrt
from pathlib import Path
from certificate import NODES,operators
from obstruction import witness

def fourier_times_x(q):
    # -Delta/(4 pi), acting on exp(-x) q(x) for x = pi |xi|^2
    out=[F()]*(len(q)+1)
    for j,t in enumerate(q):
        if j:
            out[j-1]-=j*(j+F(1,2))*t
        out[j]+=(2*j+F(3,2))*t
        out[j+1]-=t
    return out

def monomial_test():
    even,odd=operators(NODES)
    n=len(even)
    basis=[[F(1)]]
    for j in range(1,n):
        basis.append(fourier_times_x(basis[-1]))
    for j,(e,o) in enumerate(zip(zip(*even),zip(*odd))):
        p=[(a+b)/2 for a,b in zip(e,o)]
        q=[(a-b)/2 for a,b in zip(e,o)]
        assert all(sum(p[k]*basis[k][i] for k in range(i,n))==q[i] for i in range(n))
        for i,z in enumerate(NODES):
            for poly,weight in [(p,1),(q,0)]:
                assert sum(c*z**r for r,c in enumerate(poly))==weight*(i==j)
                assert sum(r*c*z**(r-1) for r,c in enumerate(poly) if r)==weight*(i+len(NODES)==j)
    print('PASS Fourier transform from radial Laplacian and all 18 basis jets')

def cyclotomic():
    # cos(pi/14) is in (.97,.98) by the first three terms of cosine.
    # T_7(x)/x is increasing there. Bisect at high integer precision.
    D=10**48
    def poly(t):
        u=t*t
        return ((64*u-112*D**2)*u+56*D**4)*u-7*D**6
    l,r=D*97//100,D*98//100
    assert poly(l)<0<poly(r)
    while r>l+1:
        m=(l+r)//2
        if poly(m)<0:
            l=m
        else:
            r=m
    lo=[D,l]; hi=[D,r]
    for j in range(2,15):
        products=[2*x*y for x in (l,r) for y in (lo[-1],hi[-1])]
        prev=lo[-2]
        lo.append(min(products)//D-hi[-2])
        hi.append(-((-max(products))//D)-prev)
    assert lo[7]<=0<=hi[7] and lo[14]<=-D<=hi[14]
    return D,lo+lo[-2:0:-1],hi+hi[-2:0:-1]

def direct():
    # Group the complete DFT by dot-product residue. There are no
    # successive one-dimensional transforms or Taylor approximations here.
    upper=witness()
    q=28
    u=dict(zip(cwr(range(15),3),map(int,Path(__file__).with_name('grid.txt').read_text().split())))
    raw=[]
    for a,b,c in product(range(q),repeat=3):
        w=u[tuple(sorted(min(k,q-k) for k in (a,b,c)))]
        if w:
            raw.append((a,b,c,w))
    D,lo,hi=cyclotomic()
    root=isqrt(D*D*q)
    for v in u:
        x,y,z=v
        bins=[0]*q
        for a,b,c,w in raw:
            bins[(a*x+b*y+c*z)%q]+=w
        assert bins[1:]==bins[:0:-1]
        L=q*root*u[v]+sum(i*j for i,j in zip(lo,bins))
        H=q*(root+1)*u[v]+sum(i*j for i,j in zip(hi,bins))
        if v==(0,0,0):
            base=L
        assert 0<L<=H and F(H,base)<=upper[v]
    print('PASS all 680 direct character sums and upper weights via the seventh Chebyshev polynomial')

if __name__=='__main__':
    assert __debug__
    monomial_test()
    direct()
