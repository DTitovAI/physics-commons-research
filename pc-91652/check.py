"""Exact algebra diagnostics for PC-91652, not spectral discretization."""
from fractions import Fraction as F

def add(*p):
    return [sum(r[i] for r in p if i<len(r)) for i in range(max(map(len,p)))]
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c
def sm(k,a):
    return [k*v for v in a]
def sub(a,b):
    return add(a,sm(-1,b))
def mon(n):
    return [0]*n+[1]
def deriv(a):
    return [i*x for i,x in enumerate(a) if i]
def D(a):
    # Gaussian derivative, removing exp(-xi^2/2) again.
    return sub(deriv(a),[0]+a)
def L(a):
    return add([0]+sm(F(1,4),a),[0]+D(D(a)),D(a))
def expect(p,t):
    # Divide by the zeroth integral of |xi|^(2t) exp(-xi^2).
    c=1
    v=0
    for j,b in enumerate(p[::2]):
        v+=c*b
        c*=t+F(1,2)+j
    return v
def flow():
    tested=0
    for m in range(0,16,2):
        for k in range(1,17,2):
            a,b=mon(m),mon(k)
            lhs=sm(-2,sub(mul(a,L(b)),mul(b,L(a))))
            rhs=sm(4,sub(mul(a,D(b)),mul(b,D(a))))
            for j in range(1,26):
                t=F(25+j,50)
                assert expect(lhs,t)==t*expect(rhs,t)
                tested+=1
    print("Fourier flow identity, Gaussian monomial cross terms:",tested)

def check_F():
    # c = cos(2 pi x). On p(c) the second derivative is
    # 4 pi^2 ((1-c^2) p'' - c p'). Remove the common pi factors.
    p=[F(1,8),F(1,4),F(1,8)]
    q=sm(4,sub(mul([1,0,-1],deriv(deriv(p))),mul([0,1],deriv(p))))
    assert q==[1,-1,-2]  # -cos(4 pi x)-cos(2 pi x)
    assert p[0]-p[1]+p[2]==0
    print("Local double primitive check: exact")
    # Unit mass with matching barycentre. Test both hinge representations
    # and the identity for second moments by exact trapezoid quadrature.
    count=0
    xs=[F(j,24) for j in range(-12,13)]
    for i,x in enumerate(xs):
        for j in range(i+2,len(xs)):
            y=xs[j]
            for z in xs[i+1:j]:
                signed=[(x,(y-z)/(y-x)),(y,(z-x)/(y-x)),(z,-1)]
                v=[]
                for r in xs:
                    a=sum(w*max(r-b,0) for b,w in signed)
                    assert a==sum(w*max(b-r,0) for b,w in signed)
                    assert (a>0)==(x<r<y) and a>=0
                    v.append(a)
                assert sum(w*b*b for b,w in signed)==2*sum(v)/24
                count+=1
    print("Hinge and second-moment identities:",count)

def strip():
    # eta=1/8. For d<=eta the limiting mode difference is at least d
    # since sin(pi d)>=2d and cos(pi d)>=cos(pi/6). Use c=1.
    # Worst strip lower bound is r^2/(2 (3r)^(5/2)).
    # Worst negative tail upper bound is 2/(eta-r)^3.
    eta=F(1,8)
    r=F(1,2**40)
    assert 4*r<eta
    assert r**4/(4*(3*r)**5)>(2/(eta-r)**3)**2
    print("Strip versus far term, r=2^-40, t in [3/4,1): strict (conditional on the strip lower bound)")

if __name__=="__main__":
    assert __debug__
    flow()
    check_F()
    strip()
