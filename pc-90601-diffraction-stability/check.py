"""Finite stress tests. Python 3 standard library. Keep assertions enabled."""
from itertools import product
from random import Random
from cmath import exp
from math import pi, sqrt, log2, ceil
from fractions import Fraction as Q

rng=Random(90601)
def eq(x,y):
    assert abs(x-y) < 2e-9*max(1,abs(x),abs(y)),(x,y)
def avg(x):
    return sum(x)/len(x)
def ip(x,y):
    return sum(a.conjugate()*b for a,b in zip(x,y))
def norm2(x):
    return ip(x,x).real
def unit(x):
    return [v/sqrt(norm2(x)) for v in x]
def vector(n):
    return [complex(rng.gauss(0,1),rng.gauss(0,1)) for _ in range(n)]
def cols(n):
    return [[exp(2j*pi*k*i/n) for i in range(n)] for k in range(n)]
def forward(v,D,F):
    return [ip(f,[a*b for a,b in zip(v,d)]) for d in D for f in F]
def expect():
    # d = (1+i) u. All real and imaginary parts are integers.
    n=4
    vals=(0,1,-1,1j,-1j)
    T=[[1,2+1j,0,-1j],[2-1j,0,1,0],[0,1,-2,2j],[1j,0,-2j,3]]
    acc=[[0j]*n for i in range(n)]
    quad=0
    for seq in product(vals,repeat=n):
        a=[(1+1j)*z for z in seq]
        w=4**seq.count(0)
        v=ip(a,[sum(x*y for x,y in zip(row,a)) for row in T])
        assert v.imag==0
        quad+=w*int(v.real)**2
        for i,j in product(range(n),repeat=2):
            acc[i][j]+=w*v*a[i]*a[j].conjugate()
    trace=sum(T[i][i] for i in range(n))
    for i,j in product(range(n),repeat=2):
        assert acc[i][j]==8**n*(T[i][j]+trace*(i==j))
    assert Q(quad,8**n)==sum(int((z.conjugate()*z).real) for r in T for z in r)+trace**2
    print('Fourth moments: all 625 masks, matrix and quadratic identities passed.')
def tail(z,K):
    return max(0,abs(z)-K)**2
def gradient(z,K):
    return 2*z*(1-K/abs(z)) if abs(z)>K else 0j
def blocks(v,D,F,K):
    n=len(v)
    L=len(D)
    I=sorted(range(n),key=lambda i:(-abs(v[i]),i))
    J=n.bit_length()
    lag=ceil(log2(J))
    a=[]
    y=[0j]*(n*L)
    grad=[[0j]*(n*L)]
    total=0.0
    tested=0
    for j in range(J):
        m=2**j
        indices=set(I[m-1:2*m-1])
        w=[z if i in indices else 0j for i,z in enumerate(v)]
        a.append(sqrt(m)*max(map(abs,w)))
        u=forward(w,D,F)
        eq(avg([abs(z)**2 for z in u]),avg([norm2([d[i]*w[i] for i in range(n)]) for d in D]))
        g=grad[-1]
        old=max(0,j-lag+1)
        s=ip(grad[old],u)
        for t in range(old,j):
            s+=ip([b-c for b,c in zip(grad[t+1],grad[t])],u)
        eq(s,ip(g,u))
        q=[[sum(F[k][i]*g[l*n+k] for k in range(n))/n for i in range(n)] for l in range(L)]
        eq(sum(map(norm2,q)),norm2(g)/n)
        c=[avg([q[l][i].conjugate()*D[l][i] for l in range(L)]) for i in range(n)]
        eq(s/(L*n),sum(c[i]*w[i] for i in range(n)))
        loss=0
        for z,b,t in zip(y,u,g):
            left=tail(z+b,K)-tail(z,K)-(t.conjugate()*b).real
            right=abs(b)**2*(max(abs(z),abs(b))>K/2)
            assert -1e-9<=left<=right+1e-9
            loss+=right
            tested+=1
        total+=(loss+s.real)/(n*L)
        y=[z+b for z,b in zip(y,u)]
        grad.append([gradient(z,K) for z in y])
    assert sum(z*z for z in a)<=3+1e-9
    assert avg([tail(z,K) for z in y])<=total+1e-9
    return tested
def psd(n,D,F):
    x=unit(vector(n))
    C=[unit(vector(n)) for _ in range(n)]
    # Deliberately adapt one column to a measured row.
    a=[z.conjugate() for z in D[0]]
    if norm2(a):
        C[0]=unit(a)
    p=[[z-xi*ip(x,c) for z,xi in zip(c,x)] for c in C]
    hx=[sum(c[i]*ip(c,x) for c in C)-x[i] for i in range(n)]
    v=[z-xi*ip(x,hx)/2 for z,xi in zip(hx,x)]
    eq(ip(x,v).imag,0)
    tn=0.
    for i,j in product(range(n),repeat=2):
        h=sum(c[i]*c[j].conjugate() for c in C)-x[i]*x[j].conjugate()
        t=x[i]*v[j].conjugate()+v[i]*x[j].conjugate()
        eq(h,t+sum(c[i]*c[j].conjugate() for c in p))
        tn+=abs(t)**2
    eq(tn,2*norm2(v)+2*abs(ip(x,v))**2)
    mass=sum(avg([abs(z)**2 for z in forward(c,D,F)]) for c in p)
    assert mass<=2*sum(map(norm2,p))+1e-9
def tests():
    expect()
    count=0
    cases=0
    for n in [2,3,4,5,8,9,13,16,17,31,32,33,65]:
        L=7
        F=cols(n)
        D=[[rng.choice([0]*4+[1+1j,1-1j,-1+1j,-1-1j]) for _ in range(n)] for _ in range(L)]
        psd(n,D,F)
        for v in [unit(vector(n)),unit([exp(1j*i)/sqrt(i+1) for i in range(n)]),
                  unit([1]*n),[1]+[0]*(n-1),[0]*n,
                  unit([D[0][i].conjugate()*F[1][i] for i in range(n)]) if norm2(D[0]) else unit([1]*n)]:
            for K in (0.4,1.3,3.5):
                count+=blocks(v,D,F,K)
                cases+=1
    print('Dyadic decompositions:',cases,'Rowwise Taylor tests:',count)
    print('PSD decompositions including mask-dependent choices:',13)
    # A single adaptive row captures exactly 1/L for a unit direction
    # aligned with a mask having n/2 nonzero entries.
    n,L=32,7
    d=[1+1j]*(n//2)+[0]*(n//2)
    u=forward(unit([z.conjugate() for z in d]),[d],cols(n))
    eq(abs(u[0])**2/(n*L),1/L)
    print('Single adaptive row obstruction verified. All tests passed.')
if __name__=='__main__':
    assert __debug__
    tests()
