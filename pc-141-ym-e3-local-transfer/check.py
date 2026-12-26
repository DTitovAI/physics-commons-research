"""Internal checks for the finite trace formulas. Standard Python, assertions on."""
from fractions import Fraction as F
from math import cos, sin, pi, log, sqrt, exp, cosh, ceil
from itertools import combinations, product
from collections import deque

if not __debug__:
    raise SystemExit("Assertions must be enabled")

def tr(a):
    return sum(row[i] for i, row in enumerate(a))

def mul(a,b):
    cols=list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]

def plus(a,b,q=1):
    return [[x+q*y for x,y in zip(r,s)] for r,s in zip(a,b)]

def scale(a,q):
    return [[x*q for x in row] for row in a]

def diag(xs):
    return [[F(x) if i==j else F(0) for j in range(len(xs))] for i,x in enumerate(xs)]

def kron(a,b):
    return [[x*y for x in r for y in s] for r in a for s in b]

def trans(a):
    return list(map(list,zip(*a)))

def power(a,k):
    if not k:
        return diag([1]*len(a))
    h=power(a,k//2)
    z=mul(h,h)
    return mul(z,a) if k%2 else z

def cheb(x,k):
    u,v=F(1),x
    for _ in range(k):
        u,v=v,2*x*v-u
    return u

def square_coefficients(k):
    u,v=[1],[0,1]
    for _ in range(k):
        w=[0]+[2*x for x in v]
        for i,x in enumerate(u):
            w[i]-=x
        u,v=v,w
    out=[0]*(2*k+1)
    for i,x in enumerate(u):
        for j,y in enumerate(u):
            out[i+j]+=x*y
    assert not any(out[1::2])
    return out

def endpoint(mom,k,s):
    return sum(c*mom[j+2]/s**j for j,c in enumerate(square_coefficients(k)) if c)/mom[2]

def endpoints():
    a=[F(1),F(7,10),F(4,10),F(4,10)]
    b=[F(1),F(6,10),F(6,10),F(3,10)]
    for j in (1,2):
        assert sum(x**j for x in a)==sum(x**j for x in b)
    assert a[1]!=b[1]
    count=0
    for spec in [a,b,[F(11,7),F(3,2),F(1,3),F(0)],[F(1),F(999,1000),F(1,1000)]]:
        z=lambda j:sum(x**j for x in spec)
        for k in [1,3,9,21]:
            w=[x*y for x,y in combinations(spec,2)]
            for xs,fun in [(spec,z),(w,lambda j:(z(j)**2-z(2*j))/2)]:
                mom={j:fun(j) for j in range(2,2*k+3,2)}
                assert all(sum(x**j for x in xs)==v for j,v in mom.items())
                L=max(xs)
                assert mom[2]**2/mom[4]>=mom[2]/L**2
                for s in [L/2,L,L*F(5,4)]:
                    A=endpoint(mom,k,s)
                    assert A==sum(x*x*cheb(x/s,k)**2 for x in xs)/mom[2]
                    if s<L:
                        assert A>=L**2*cheb(L/s,k)**2/mom[2]
                    else:
                        assert A<=1
                    count+=1
            assert max(w)==spec[0]*spec[1]
    print("Exact: exterior and ordinary polynomial readings",count,"including multiplicities and a zero level.")
    print("Exact: two short powers can agree while the second levels differ.")

def marked():
    t=[F(1),F(2,3),F(1,5)]
    a=[[F(5,4),F(2),F(1,3)],[F(3,5),F(0),F(1)],[F(-4,5),F(-1),F(-1,2)]]
    marks=0
    for w in (0,1,3):
        tw=diag([x**w for x in t])
        s=[x*y for x in t for y in t]
        X=plus(kron(a,tw),kron(tw,a),-1)
        # For u=1/4 the upper tail in energy overwhelms the in-band weight.
        old=sum(t[i]*a[i][0]**2*(t[i]**2-F(1,4))*(F(3,4)-t[i]**2) for i in (1,2))
        assert F(1,4)<t[1]**2<F(3,4) and old<0
        u,v=F(1,8),F(3,4)
        l,m=1,2
        h=2*w+l+2*m
        D=diag([x**h for x in s])
        F0=scale(D,F(0))
        d=F(0)
        for j,c in enumerate([-u*v,u+v,-1]):
            lag=l+m*j
            p=(h-2*w-lag)//2
            Xpad=mul(X,diag([x**p for x in s]))
            pair=scale(mul(trans(Xpad),mul(diag([x**lag for x in s]),Xpad)),F(1,2))
            B=sum(t[i]**lag*a[i][0]**2 for i in (1,2))
            assert pair[0][0]==B
            F0=plus(F0,pair,c)
            d+=c*B
            marks+=1
        assert trans(F0)==F0 and F0[0][0]==d
        assert d==sum(t[i]**l*a[i][0]**2*(t[i]**m-u)*(v-t[i]**m) for i in (1,2))
        assert d>0 and 4*d/(v-u)**2<=t[1]**l*a[1][0]**2
        for n in (2,6,14):
            f=[x*x*cheb(x/t[1],n)**2 for x in s]
            top=f[0]
            assert all(y<=x*x for x,y in zip(s[1:],f[1:]))
            den=tr(mul(diag(f),D))
            num=tr(mul(diag(f),F0))
            assert den>=top and abs(num/den-d)<=sum(f[i]*abs(F0[i][i]-d*D[i][i]) for i in range(1,len(s)))/top
        # Exact sufficient check of a strictly positive lower source bound.
        # A strict rational Schur complement test gives a norm majorant.
        tau=F(1,1000)
        minus=plus(D,F0,-tau)
        plusmark=plus(D,F0,tau)
        for sign in (-1,1):
            slack=plus(scale(diag([1]*len(D)),1-tau*d/2),minus,sign)
            while slack:
                assert slack[0][0]>0
                slack=[[slack[i][j]-slack[0][j]*slack[i][0]/slack[0][0]
                    for j in range(1,len(slack))] for i in range(1,len(slack))]
        for Y in (minus,plusmark):
            for k in (2,4):
                mom={j:tr(power(Y,j)) for j in range(2,2*k+3,2)}
                val=endpoint(mom,k,F(1))
                c0,c1=diag([1]*len(Y)),Y
                for _ in range(k):
                    c0,c1=c1,plus(scale(mul(Y,c1),2),c0,-1)
                assert val==tr(power(mul(Y,c0),2))/mom[2]
        assert minus[0][0]==1-tau*d and plusmark[0][0]==1+tau*d
    print("Exact: replica centering, unequal lag padding, band weights and signed matrix moments,",marks,"pair tests.")

def trees(n,m):
    sites=list(product(range(n),range(m)))
    def step(x,j,r=1):
        a=list(x)
        a[j]=(a[j]+r)%(n,m)[j]
        return tuple(a)
    faces={x:{(x,0),(x,1),(step(x,0),1),(step(x,1),0)} for x in sites}
    assert all(len(f)==4 for f in faces.values())
    root=sites[0]
    q=deque([root])
    seen={root}
    edges=[]
    while q:
        x=q.popleft()
        for j in range(2):
            y=step(x,j)
            if y not in seen:
                q.append(y)
                seen.add(y)
                edges.append((x,y))
    assert len(edges)==len(sites)-1
    active=set(edges)
    for x,y in reversed(edges):
        assert sum(y in e for e in active)==1
        active.remove((x,y))
    active=set(sites)-{root}
    for x,y in edges:
        e=next(iter(faces[x]&faces[y]))
        assert [a for a in active if e in faces[a]]==[y]
        active.remove(y)
    assert not active

def displacement(m):
    # Floating-point illustration of the contraction, not an exact root certificate.
    d=m/3
    n=ceil(16*m*m*exp(d))
    theta=[(i+.5)*pi/m for i in range(m)]
    v=[0.0]*m
    for _ in range(10):
        rhs=[]
        for j in range(1,m+1):
            rhs.append((cosh(j*d/m)-1)/(j*n)+sum((cos(j*(a+b))-cos(j*a))/j+b*sin(j*a) for a,b in zip(theta,v)))
        v=[sum(sin(j*a)*rhs[j-1]*(2 if j<m else 1)/m for j in range(1,m+1)) for a in theta]
    assert max(map(abs,v))<=1/(4*m*m)
    for j in range(1,m+1):
        res=sum(cos(j*(a+b))-cos(j*a) for a,b in zip(theta,v))+(cosh(j*d/m)-1)/n
        assert abs(res)<1.e-11

def quat(a,b):
    t,x,y,z=a
    u,r,s,w=b
    return (t*u-x*r-y*s-z*w,t*r+x*u+y*w-z*s,t*s+y*u+z*r-x*w,t*w+z*u+x*s-y*r)

def inv(a):
    t,x,y,z=a
    return t,-x,-y,-z

def chart(t,j):
    q=[(1-t*t)/(1+t*t),F(0),F(0),F(0)]
    q[j]=2*t/(1+t*t)
    return tuple(q)

def plaquette(x):
    a,b,c,d=x
    return quat(quat(a,b),quat(inv(c),inv(d)))[0]

def chord(x,y):
    return sum((i-j)**2 for a,b in zip(x,y) for i,j in zip(a,b))

def common_rotation():
    for den in [1,17,10**9]:
        delta=F(1,den)
        x=[chart(delta*F(i+1,7),1+i%3) for i in range(4)]
        y=[chart(delta*F(i+2,11),1+(i+1)%3) for i in range(4)]
        center=plaquette(x)-delta**9
        assert plaquette(x)-center==delta**9
        readings=[]
        for j in range(13):
            t=delta*F(j-6,16)
            gs=[chart(t,1+(i+2)%3) for i in range(4)]
            xx=[quat(g,a) for g,a in zip(gs,x)]
            yy=[quat(g,b) for g,b in zip(gs,y)]
            assert chord(xx,yy)==chord(x,y)
            if j==0:
                assert chord(xx,y)!=chord(x,y)
            readings.append((plaquette(xx)-center)*(1+t*t)**4)
        assert len(set(readings))>1
        for j in range(9):
            readings=[b-a for a,b in zip(readings,readings[1:])]
        assert not any(readings)
    print("Exact: common rotations, unilateral failure and degree bound on nearly centered plaquettes at three scales.")

def controls():
    assert 12+2*log(160)<23 and 4**4*exp(-81/pi**2)<.5
    assert 89**2/2+log(10*256*44**3)<4100
    assert 8*1024+log(8*64)<9000 and exp(-.5)/(16**4*10)>2**-21
    for x,y in product(range(2,9),repeat=2):
        trees(x,y)
    print("Combinatorial: both tree orders on 49 rectangles, sides 2 through 8.")
    for m in [2,4,7,12,20]:
        displacement(m)
    print("Floating controls: five cosine-node displacements and elementary constants.")
    # Compare Fourier log densities in dimension 4p at the splice.
    for p,L in product((1,4,12),(2,11,99)):
        r2=4*L*log(4**(p+1))
        assert abs(2*p*log(2)-r2/(4*L)+log(4))<1.e-11
        assert -2*p*log(L)+r2*(1-1/L)/2<=2*L*log(4**(p+1))
    print("Floating controls: Fourier comparison thresholds on nine choices of support and narrowing.")

if __name__=="__main__":
    endpoints()
    marked()
    common_rotation()
    controls()
    print("Internal checks passed. No continuum or Wilson integral test is claimed.")
