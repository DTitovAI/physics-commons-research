"""Exact jet-polynomial and exponent checks, with boundary and sign controls."""
from collections import Counter
from fractions import Fraction as F
from math import pi,sin,cos

# Jet j for u is 2*j, for conjugate u is 2*j+1.
def term(*j):
    return {tuple(sorted(j)):1}
def add(*terms):
    a=Counter()
    for t in terms: a.update(t)
    return {k:v for k,v in a.items() if v}
def scale(a,t):
    return {k:a*x for k,x in t.items() if a*x}
def mul(t,h):
    p=Counter()
    for x,a in t.items():
        for y,b in h.items(): p[tuple(sorted(x+y))]+=a*b
    return {k:v for k,v in p.items() if v}
def dx(t):
    p=Counter()
    for x,a in t.items():
        for i,j in enumerate(x):
            p[tuple(sorted(x[:i]+(j+2,)+x[i+1:]))]+=a
    return {k:v for k,v in p.items() if v}
def cube(q):
    return term(0,1,q)
def dz_i(t):
    # derivative divided by i, using u_z/i = u''-2u^2 v.
    p=Counter()
    for x,a in t.items():
        for i,j in enumerate(x):
            q=j%2
            c=cube(q)
            for _ in range(j//2): c=dx(c)
            h=add(term(j+4),scale(-2,c))
            p.update(scale(a*(1-2*q),mul(term(*(x[:i]+x[i+1:])),h)))
    return {k:v for k,v in p.items() if v}
def euler(p,q):
    s=Counter()
    for x,a in p.items():
        for i,j in enumerate(x):
            if j%2!=q: continue
            h=term(*(x[:i]+x[i+1:]))
            for _ in range(j//2): h=scale(-1,dx(h))
            s.update(scale(a,h))
    return {k:v for k,v in s.items() if v}

def hierarchy():
    r=[{},term(1)]
    for n in range(1,16):
        r.append(add(scale(-1,dx(r[n])),scale(-1,mul(term(0),add(*(mul(r[i],r[n-i]) for i in range(1,n)))))))
    for n in range(1,16):
        f=mul(term(0),r[n])
        flux=add(mul(term(0),r[n+1]),mul(term(2),r[n]))
        assert dz_i(f)==dx(flux)
        for s in f: assert sum(x//2+1 for x in s)==n+1
    assert not r[0]
    e=add(term(4,5),scale(8,term(0,1,2,3)),term(1,1,2,2),term(0,0,3,3),scale(2,term(0,0,0,1,1,1)))
    difference=add(mul(term(0),r[5]),scale(-1,e))
    for q in (0,1):
        assert not euler(difference,q)
        assert not euler(dz_i(e),q)
        assert euler(dz_i(add(e,term(0,1,2,3))),q)
    print('15 formal local laws, weight checks and the positive energy at order 2 passed')
    print('both Euler tests detect the altered mixed coefficient')

def scales():
    # N=R^beta. Every exponent below must be strictly negative.
    beta=F(3,4)
    margins=(beta-1,F(3,5)-beta,F(1,5)+F(1,2)-3*beta/2,1-3*beta)
    assert max(margins)<0
    assert 1-3*F(1,4)>0 and 1+F(1,4)-3*F(2,5)>0
    # Use an intentionally inadequate order and a weaker bracket estimate.
    assert 1+F(1,6)-3*F(2,5)<0
    assert 1+F(1,4)-5*F(2,5)<0
    print('flux and commutator relative exponents',*[str(x) for x in margins])
    print('logarithmic locality margin',1+F(1,4)-3*F(2,5))
    for b in range(3,304,2):
        ks=[F(4*j*j,b*b) for j in range(-(b//2),1+b//2)]
        assert sum(ks)/b==(1-F(1,b*b))/3
        assert sum(k*k for k in ks)/b==F(1,5)-F(2,3*b*b)+F(7,15*b**4)
        assert sum((k-F(1,3))**2 for k in ks)/b<=F(4,45)
    for p,d,r in [('.036','.003100285',353),('.016','.000321880',563)]:
        assert (F(p)/F(d))**100>2**r
    from math import factorial
    e=sum(F(-1,30)**k/factorial(k) for k in range(10))
    for p,v,j,r,d,bits in [('.036','.001','.002310443','.93','.003132635',347),('.016','.0001','.000228717','.984','.000324985',557)]:
        p,v,j,r,d=map(F,(p,v,j,r,d))
        H=p**2+(p+v)/3+2*p*v+v**2
        extra=(1-r)*(r*H-97*p/300)/10
        assert extra>0 and j<H
        assert (p*e/d)**100>2**bits
        assert r*j+(1-r)*(p-r*(p+v))+r*r*v+extra<d
    print('two filtered distortion and determinant tests passed')
    print('151 periodic moment tests and rounded rate checks passed')

def kernels():
    def k(x):
        return sin(pi*x)/(pi*x),cos(pi*x)/x-sin(pi*x)/(pi*x*x)
    def kernel(x,b):
        p=pi*x
        return sin(p)/(b*sin(p/b)),pi*cos(p)/(b*sin(p/b))-pi*sin(p)*cos(p/b)/(b*sin(p/b))**2
    def error(b,t):
        rows=[(k(t-i),kernel(t-i,b)) for i in range(b)]
        # Full sinc norms include indices outside the driven b-slot block.
        return tuple(c-sum(a[j]**2 for a,_ in rows)+sum((a[j]-r[j])**2 for a,r in rows)
                     for j,c in enumerate((1,pi*pi/3)))
    for b in (31,127,511,2047):
        middle=error(b,b//2+.25)
        edge=error(b,.25)
        assert max(middle)<12/b and min(edge)>0.1
        print('kernel squared row errors',b,'interior',*(round(x,7) for x in middle),'edge',*(round(x,7) for x in edge))
if __name__=='__main__':
    assert __debug__
    hierarchy()
    scales()
    kernels()
