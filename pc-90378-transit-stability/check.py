"""Deterministic checks of the geometry, sign and linear endpoint terms. Python 3.9+."""
from math import sqrt, pi, exp, fsum, ceil
from cmath import exp as cexp
R = 1/40
a = R/sqrt(2)
C = sqrt(pi/8)
Q = 2*sqrt(2)/R
D = 2*C*(sqrt(1.6+2*a)-sqrt(1.6-2*a))
signs = (1,-1)
cells = [(s,t) for s in signs for t in signs]

def u(s,x):
    return -.8+s*x

def v(t,x,K=4):
    return .8+t*sqrt(R*R-x*x)-K*(x*x-a*a)**2/(8*a*a)

def slope(t,y,x,K=4):
    # divided difference (v(t,y)-v(t,x))/(y-x), including y=x
    return -(x+y)*(t/(sqrt(R*R-x*x)+sqrt(R*R-y*y))+K*(x*x+y*y-2*a*a)/(8*a*a))

def q(t,x,K=4):
    return -t*slope(t,x,x,K)

def shift(s,t):
    return -D if s==t==1 else 0.

def proj(x,k,K=4):
    P = E = 0j
    for s,t in cells:
        L = v(t,x,K)-u(s,x)
        d = shift(s,t)/slope(t,x,x,K)
        row = .5*sqrt(pi*L/k)*cexp(-1j*s*pi/4)
        col = .5*sqrt(pi*q(t,x,K)*L/k)*cexp(-1j*t*pi/4)
        P += s*t*(row-col+1j*k*d)
        E += s*t*(.5*(k*d)**2+1j*k*d*col)
    return P,E

def slope_p(K):
    z = 1.e-7
    return (proj(a+z,1,K)[0]-proj(a-z,1,K)[0])/(2*z)

def algebra():
    assert 30/1.05**3 > 20 and 50/.95**3 < 80
    assert .01+4*a*a/8<R and R+4*a*a/8<.05
    for k in (1,3,5,7,9,11):
        assert abs(proj(a,k)[0]-1j*D*(k-k**(-.5)))<1.e-13
    z=1.e-5
    dk=(proj(a,1+z)[0]-proj(a,1-z)[0])/(2*z)
    assert abs(-1j*dk-1.5*D)<1.e-9
    print('D %.9f, transport derivative %.9f'%(D,(-1j*dk).real))
    for K in (0,2,4,8):
        r1,r2=sqrt(1.6+2*a),sqrt(1.6-2*a)
        exact=.5*C*(K*(r1-r2)-Q*(2*sqrt(1.6)-r1-r2))
        assert abs(slope_p(K).real-exact)<1.e-7
        print('shear %d  real slope %.9f'%(K,exact))
    assert slope_p(0).real<0<slope_p(4).real
    for depth in (1,2,3,4):
        support={1,-1,3,-3,5,-5}
        for i in range(2*depth):
            support={p+k for p in support for k in (-5,-3,-1,1,3,5)}
        assert 0 not in support and all(k%2 for k in support)

# Positive nodes and weights of the eight-point Gauss-Legendre rule.
rule=((.1834346424956498,.3626837833783620),(.5255324099163290,.3137066458778873),
      (.7966664774136267,.2223810344533745),(.9602898564975363,.1012285362903763))
def quad(fun,h,density,span):
    # z=h^2 b^2. Integrate until the scaled envelope has argument at least 8.
    end=sqrt(span/h)
    n=ceil(density*span/h)
    step=end/n
    def terms():
        for j in range(n):
            for node,wt in rule:
                yield wt*(fun(step*(j+.5+.5*node))+fun(step*(j+.5-.5*node)))
    val=list(terms())
    return step*.5*complex(fsum(z.real for z in val),fsum(z.imag for z in val))

def linear(h,X,density,profile=lambda y:exp(-y*y),corr=None,span=9):
    # Apply (7) and (8) directly, independent of the gamma-function expansion.
    x=a+h*X
    total=0j
    for s,t in cells:
        c=shift(s,t)
        r=0.
        for _ in range(6):
            r=-c/slope(t,x+h**3*r,x)
        root=x+h**3*r
        row0=profile(X)
        col0=q(t,x)/q(t,root)*cexp(1j*h*r)*profile(X+h*h*r)
        def difference(b):
            z=(h*b)**2
            y=x-s*z
            gap=v(t,y)+h**3*c-u(s,x)
            row=h*cexp(-1j*s*b*b)*profile(X-s*h*b*b)*(sqrt(gap)-z/sqrt(gap))
            y=root-t*z
            gap=v(t,x)-u(s,y)
            m=-t*slope(t,y,root)
            col=h*q(t,x)*cexp(1j*(h*r-t*b*b))*profile(X+h*h*r-t*h*b*b)
            col*=sqrt(gap/m)-z*sqrt(m/gap)
            return row-col
        weight=s*t if corr is None else s*t+h*corr[cells.index((s,t))]
        total+=weight*(row0-col0+quad(difference,h,density,span))
    return total

def test_endpoint():
    X=.4
    g=exp(-X*X)
    expected=(X*slope_p(4)+proj(a,1)[1]-2*X*1.5*D)*g
    print('projected coefficient at X=.4  %.7f %+.7fi'%(expected.real,expected.imag))
    err=[]
    for inv in (2000,4000,8000):
        h=1/inv
        calc=linear(h,X,.6)/h**2
        if inv==2000:
            assert abs(calc-linear(h,X,1.)/h**2)<.00001
        err.append(abs(calc-expected))
        print('1/h %d  %.7f %+.7fi  error %.7f'%(inv,calc.real,calc.imag,err[-1]))
    assert err[2]<.65*err[1] and err[1]<.65*err[0]

def transport():
    def B(b):
        r=[0j]*4
        for m,(s,t) in enumerate(cells):
            d=shift(s,t)/slope(t,a,a)
            val=.5*sqrt(pi*(v(t,a)-u(s,a)))
            r[signs.index(s)]+=b[m]*val*cexp(-1j*s*pi/4)
            r[2+signs.index(t)]+=b[m]*(val*cexp(-1j*t*pi/4)-1j*d)
        return r
    e=[s*t for s,t in cells]
    b=B(e)
    corr=[-(b[signs.index(s)]+b[2+signs.index(t)])/2+sum(b)/8 for s,t in cells]
    for j in range(4):
        assert abs(b[j]+sum(corr[i] for i,cell in enumerate(cells)
                            if cell[j//2]==signs[j%2]))<1.e-12
    assert abs(sum(z*t for z,t in zip(e,corr)))<1.e-12
    f=B(corr)
    gamma=proj(a,1)[1]+sum(f[:2])-sum(f[2:])
    beta=slope_p(4)
    G=lambda x:cexp(-(.5*beta*x*x+gamma*x)/(1.5*D))
    print('gamma %.7f %+.7fi'%(gamma.real,gamma.imag))
    err=[]
    for inv in (4000,8000,16000):
        h=1/inv
        combined=linear(h,.15,.45,G,corr,14)/h**2
        if inv==4000:
            assert abs(combined-linear(h,.15,.7,G,corr,14)/h**2)<.00001
        err.append(abs(combined))
        print('1/h %d  corrected projection / h^2 at X=.15  %.7f'%(inv,err[-1]))
    assert err[2]<.65*err[1] and err[1]<.65*err[0]

if __name__=='__main__':
    algebra()
    test_endpoint()
    transport()
    print('Finite checks only. No test here establishes the all-orders construction.')
