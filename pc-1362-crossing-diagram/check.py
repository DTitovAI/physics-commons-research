"""Exact arithmetic for the crossing diagram and escaping time. Python 3 standard library."""
from fractions import Fraction as Q
from math import comb

# Ascending powers of q. The response F is (C+B*z)/(V-R*z*(4-z)).
C = [0,1,-4,2,-12,-3]
B = [0,0,4,-2,4,2]
V = [2,0,12,0,18,0]
R = [0,0,4,0,4,0]
upper = Q(3,10)

def image(k,d,i,a,b):
    # coefficient at i of (a+b*t)^k (1+t)^(d-k)
    return sum(comb(k,o)*b**o*a**(k-o)*comb(d-k,i-o)
               for o in range(k+1) if o<=i)

def coefficients(P,d,e,u,v,r,s):
    assert all(0<=i<=d and 0<=j<=e for i,j in P)
    A = [[image(i,d,a,u,v) for i in range(d+1)] for a in range(d+1)]
    T = [[image(j,e,b,r,s) for j in range(e+1)] for b in range(e+1)]
    return [sum(c*row[i]*col[j] for (i,j),c in P.items()) for row in A for col in T]

def response_tests():
    def n(i,j,k):
        return (C[j]*V[i],B[j]*V[i]-4*C[j]*R[i],C[j]*R[i]-4*B[j]*R[i],B[j]*R[i])[k]
    def verify(why,weights,sign):
        P = {}
        for i in range(6):
            for j in range(6):
                c = sum(w*(n(i,j,k)+sign*n(j,i,k)) for k,w in enumerate(weights))
                if sign==-1:
                    # Divide x^i y^j - x^j y^i by y-x for j>i.
                    if j<=i:
                        continue
                    for h in range(j-i):
                        e = (i+h,j-1-h)
                        P[e] = P.get(e,0)+c
                else:
                    P[i,j] = c
        d = 5 if sign>0 else 4
        cert = coefficients(P,d,d,Q(0),upper,Q(0),upper)
        assert min(cert)>=0 and cert[-1]>0
        print(why,"min",min(cert),"top",cert[-1])
    verify("diff(1)",[1,1,1,1],-1)
    for sg,t in ((-1,4),(1,1)):
        verify(str(sg)+" start",[0,1,0,0],sg)
        verify(str(sg)+" middle",[0,1,t,0],sg)
        verify(str(sg)+" end",[0,1,2*t,3*t*t],sg)
    P = {}
    for k,X in enumerate([C,B]):
        for l,Y in enumerate([V,[-4*t for t in R],R]):
            for i,x in enumerate(X):
                for j,y in enumerate(Y):
                    e = i+j,k+l
                    P[e] = P.get(e,0)+(3+j-i)*x*y
    for z0,z1 in ((0,2),(2,4)):
        cert = coefficients(P,10,3,Q(23,100),upper,Q(z0),Q(z1))
        assert min(cert)>Q(3,4)
        print("scaled derivative z in",z0,z1,"min",min(cert))
    # Elementary logarithm enclosures: log a = 2 atanh((a-1)/(a+1)).
    def ln(a):
        r = (a-1)/(a+1)
        assert 0<r<1
        l = sum(2*r**(2*i+1)/(2*i+1) for i in range(32))
        return l,l+2*r**65/(65*(1-r*r))
    w = 4-Q(3,4096)
    assert Q(69,100)<ln(Q(2))[0]<ln(Q(2))[1]<Q(7,10)
    assert Q(138,100)<ln(w)[0]<ln(w)[1]<Q(139,100)
    assert 43*3 < Q(199,100)*64+3 and w>Q(199,100)**2
    assert Q(138,100)-10*Q(1,43)>1 and Q(138,100)-10*Q(1,5000)>Q(4,3)
    assert (2+Q(3,64))/4 < Q(7,13)
    assert Q(200,91)*Q(100,43)*2 < 11
    print("label and atom bounds passed")

class Box:
    def __init__(self,l,r=None):
        self.l,self.r = Q(l), Q(l if r is None else r)
        assert self.l <= self.r
    def __add__(self,b):
        b = box(b)
        return Box(self.l+b.l,self.r+b.r)
    __radd__ = __add__
    def __neg__(self):
        return Box(-self.r,-self.l)
    def __sub__(self,b):
        return self+-box(b)
    def __rsub__(self,b):
        return box(b)+-self
    def __mul__(self,b):
        b = box(b)
        w = [x*y for x in (self.l,self.r) for y in (b.l,b.r)]
        return Box(min(w),max(w))
    __rmul__ = __mul__
    def __truediv__(self,b):
        b = box(b)
        assert b.l>0
        return self*Box(1/b.r,1/b.l)
def box(t):
    return t if isinstance(t,Box) else Box(t)

def pol(q):
    p = 2*q/(1+q*q)
    v,A = p*q,(p-q)/2
    return ((1+v)*(A-v),v*(1-A)),((1+v)*(1+v),-4*v,v)
def mult(u,v):
    return [sum(x*y for i,x in enumerate(u) for j,y in enumerate(v) if i+j==k)
            for k in range(4)]
def K(q):
    return q*(1-4*q-q*q)/(2*(1+3*q*q))
def slope(q):
    return (1-8*q-6*q*q-3*q*q*q*q)/(2*(1+3*q*q)*(1+3*q*q))
def jet(q):
    u,v = pol(q)
    return (u[1]*v[0]-u[0]*v[1])/(v[0]*v[0])
def run():
    lo,hi = Q(265,1000),Q(266,1000)
    x = Q(1,5)
    assert K(x)==Q(1,70) and K(lo)>-K(x)>K(hi)
    print("K(x) =",K(x),"K endpoints =",K(lo),K(hi))
    u0,v0 = pol(box(x))
    margins = []
    for i in range(100):
        q = Box(lo+Q(i,100000),lo+Q(i+1,100000))
        u,v = pol(q)
        assert slope(q).r < -Q(1,2)
        assert u[1].l > 0 and (u[0]+u[1]).l > 0
        for sign in (-1,1):
            a,b,c,d = [w+sign*z for w,z in zip(mult(u,v0),mult(u0,v))]
            if sign==-1:
                margins.extend([-a.r,(a+b+c+d).l,
                                b.l+8*min(0,c.l)+48*min(0,d.l)])
            else:
                margins.append(b.l+2*min(0,c.l)+3*min(0,d.l))
    assert min(margins)>Q(1,100)
    print("100 rational boxes, all stated polynomial margins above 1/100")
    for _ in range(72):
        mid = (lo+hi)/2
        if K(mid)+K(x)>0:
            lo = mid
        else:
            hi = mid
    q = Box(lo,hi)
    assert Q(265063,10**6)<lo<hi<Q(265064,10**6)
    c = (jet(q)+jet(box(x)))/(-4*slope(q))
    assert 0<c.l<=c.r and c.r-c.l<Q(1,10**14)
    print("threshold q %.12f, escape constant %.12f" % (float(lo),float(c.l)))
    print("outward interval for escape constant in millionths",
          c.l*10**6//1,1+c.r*10**6//1)
def response_smoke_tests():
    # Separate evaluation via the reflecting cosine transform of the raw
    # initial correlations, with deterministic quadrature. No sign certificates
    # or threshold numbers above depend on this illustrative calculation.
    from math import exp, log, cos, pi, fsum
    from cmath import exp as cexp
    s1,s0 = 4-3/4096,1/4096
    def W(t):
        return (s1**t+3*s0**t)/4
    def mean(t):
        return (s1**t*log(s1)+3*s0**t*log(s0))/(4*W(t))
    m1 = mean(1.)
    def params(q,sg):
        a,b = .5,2.
        target = (1+sg*q)/(1-sg*q)
        for _ in range(70):
            z = (a+b)/2
            if W(z)>target:
                b = z
            else:
                a = z
        assert abs(W(a)-target)<1.e-13
        return 2*q/(1+q*q),mean(a)
    def profile(q,sg,t,N):
        p,m0 = params(q,sg)
        v,A = p*q,(p-q)/2
        # Sum from the geometric initial series without using the cleared polynomials.
        total = []
        for k in range(N):
            theta = (k+.5)*pi/N
            y = cexp(.5j*theta)
            f = (A*y-v*y**3)/(1+v*y**4)
            total.append(exp(-4*t*(1-cos(theta)))*cos(.5*theta)*f.real)
        corr = 2*fsum(total)/N
        atom = 1.5*m1*(p+q)+sg*(m0-m1)*(3+sg*(2*p+q))
        return (m1*corr+atom*exp(-2*t))/4
    for sg,kind in ((-1,'cooling'),(1,'heating')):
        for q in (.2,.266,.3):
            p,m0 = params(q,sg)
            initial = sg*(m0*(3+sg*(2*p+q))-3*m1)/4
            assert abs(initial-profile(q,sg,0,256))<1.e-12
        times = [0,10,60,100]
        for n in (512,1024):
            delta = [abs(profile(.266,sg,t,n))-abs(profile(.2,sg,t,n)) for t in times]
            assert delta[0]>0 and delta[1]<0 and delta[2]<0 and delta[3]>0
        print(kind,"absolute order at",times,": + - - +")

if __name__=='__main__':
    response_tests()
    run()
    response_smoke_tests()
