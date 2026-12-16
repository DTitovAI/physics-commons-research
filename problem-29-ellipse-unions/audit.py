"""Separate finite tests on identities used by the two certificates."""
from upper import *
from lower import PI,pattern
from math import factorial
def arctan(q,n):
    return sum(Q((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
assert PI<16*arctan(5,12)-4*arctan(239,13)
assert PI_UP>16*arctan(5,13)-4*arctan(239,12)
def plus(f,g,b=1):
    h=defaultdict(int,f)
    for i,x in g.items():h[i]+=b*x
    return {i:x for i,x in h.items() if x}
def poly(n,m):
    return {(i,j):t for i,j,t in disk(n,m)}
def diff(f,j):
    return {(a-1+j,b-j):v*(b if j else a) for (a,b),v in f.items() if (b if j else a)}
def inner(f,g):
    return sum((Q(u*v,a+d+1) for (a,b),u in f.items() for (c,d),v in g.items() if a+d==b+c),Q(0))
for n in range(39):
    for m in range(-n,n+1,2):
        f=plus(poly(n,m),poly(n+2,m),-1)
        for j in (0,1):
            assert diff(f,j)=={i:-(n+2)*v for i,v in poly(n+1,m+2*j-1).items()}
for p in (0,1):
    for s in (1,-1):
        d=9
        I=[(n,m) for n in range(p,d+1,2) for m in range(n+1) if m%2==p and (s==1 or m>0)]
        N,t=pattern(d,p,s);assert N==len(I)
        P={(i,j):(a,b,c) for i,j,a,b,c in t}
        def v(n,m):
            z=plus(poly(n,m),poly(n+2,m),-1)
            if m:z=plus(z,plus(poly(n,-m),poly(n+2,-m),-1),s)
            return z
        for i,(n,m) in enumerate(I):
            f=v(n,m)
            for j in range(i,N):
                g=v(*I[j])
                X,Y=(inner(plus(diff(f,0),diff(f,1),q),plus(diff(g,0),diff(g,1),q)) for q in (1,-1))
                charge=Q(1+(m!=0),n+3) if i==j and n+2>d else Q(0)
                assert (X,Y,inner(f,g)+charge)==P.get((i,j),(0,0,0))
for k,p,d,T,c,V in json.loads(Path(__file__).with_name('witness.json').read_text())[:2]:
    assert p==1 and c==[1000000]
    for i,(r,v) in enumerate(V):
        modes=[m for n in range(d+1) for m in range(-n,n+1,2)]
        assert {abs(m) for m,t in zip(modes,v) if t}=={int(i>0)}
print('Machin bounds, monomial derivatives to n=38, all four block forms through n=9, and disk trial sectors passed')
