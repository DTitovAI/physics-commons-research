"""Small finite sublists, exact simplex integration, and error coefficients."""
from itertools import permutations,product
from fractions import Fraction as R
from math import factorial as fac, sqrt,inf
def homogeneous(v,r):
    a=[1]+[0]*r
    for x in v:
        for j in range(1,r+1):
            a[j]+=a[j-1]*x
    return a[r]
def simplices(b,d):
    cells={tuple(a-b for a,b in zip(j,t)) for j in b for t in product(range(2),repeat=d)}
    for j in cells:
        for perm in permutations(range(d)):
            i=list(j)
            v=[b.get(j,0)]
            for k in perm:
                i[k]+=1
                v.append(b.get(tuple(i),0))
            yield v
def audit(b,d,p,q,h):
    a=1/p-1/q
    s=1-d*a
    vol=h**d/fac(d)
    e=m=z=0
    for v in simplices(b,d):
        g2=sum(((v[i+1]-v[i])/h)**2 for i in range(d))
        e+=vol*g2**(p//2)
        if q!=inf:
            f=vol*R(fac(d)*fac(q),fac(d+q))
            m+=f*homogeneous(v,q)
            z+=f*homogeneous([v[0]-x for x in v],q)
        else:
            m=max(m,*v)
            z=max(z,*[abs(x-v[0]) for x in v])
    assert e>0
    if p==2:
        # Independent sum over axial edges, including those leaving the support.
        t=0
        for j,x in b.items():
            for k in range(d):
                i=list(j)
                i[k]+=1
                t+=2*x*(x-b.get(tuple(i),0))
        assert e==h**(d-2)*t
    B=(h**d*sum(x**q for x in b.values()))**(1/q) if q!=inf else max(b.values())
    if q!=inf:
        m=m**(1/q)
        z=z**(1/q)
    assert abs(B-m)<=z+1e-10
    assert z<=sqrt(d)*fac(d)**a*h**s*e**(1/p)+1e-10
    return B/e**(1/p)
for d,p,q in [(2,2,4),(2,4,inf),(3,2,4),(3,4,inf)]:
    h=R(1,4)
    support=list(product(range(2),repeat=d))
    # Subtables contained in the cube of side h, allowed by the hull test at n=1.
    # Integer nodal values 0,1,2 are multiples of eta here.
    r=3 if d==2 else 2
    vals=[audit({k:x for k,x in zip(support,row) if x},d,p,q,h)
          for row in product(range(r),repeat=len(support)) if any(row)]
    print("sublist",d,p,q,"tables",len(vals),"max ratio %.9f"%max(vals))
for d,p,q in [(2,2,12),(3,2,5.99),(3,3,101),(4,5,inf),(5,9,11)]:
    a=1/p-1/q
    s=1-d*a
    A,G=2*d*(d+1),d*d+2*d
    c,C=2**(-d-1),d+1+sqrt(d)/s
    D,H=sqrt(d)*fac(d)**a,sqrt(d)/s+2*d+1
    U=(1+3*sqrt(d))*C+D
    W=(A+G+A*G+3*sqrt(d))*U+(1+A)*H+D
    for n in range(1,21):
        x=2**(-n)
        h=x*x
        for T in [0,c,1,C,U]:
            l=(T-D*h**s)/(1+sqrt(d)*(x+2*h))**s
            u=(1+A*x)*((1+G*x)*T+H*x**s)
            assert 0<=u-l<=W*x**s+1e-8
print("500 width coefficient tests OK. No full table enumeration.")

# Exact cost comparison. Each factor in F increases in sqrt(2) and 2^(1/4).
N=33**2
entries=3*16*1600+1
assert 10**5320 < entries**N-1 < 10**5321
def coefficient(t,r):
    return 1024*((116+3*t)*((1+3*t)*(3+2*t)+t*r)+13*(2*t+5)+t*r)
lo,hi=R(14142135,10000000),R(14142136,10000000)
low,high=R(11892071,10000000),R(11892072,10000000)
assert lo**2<2<hi**2 and low**4<2<high**4
assert 4075300<coefficient(lo,low)<coefficient(hi,high)<4075500
assert 63<64-1/(3+2*lo)**2<64-1/(3+2*hi)**2<64
assert 4075300**2>87**2*2**31 and 4075500<63*2**16
print("n=1, 76801^1089 - 1 arrays before hull test. Width estimate first improves at n=32.")
