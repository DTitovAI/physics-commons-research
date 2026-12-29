"""Checks of constants and signs. The finite graph below is a separate model."""
from math import atan, cos, exp, fsum, hypot, log, pi, sin, sqrt, tan
from fractions import Fraction as Q
from itertools import product

def simpson(f, a, b, n=4096):
    h = (b-a)/n
    return h/3 * (f(a)+f(b)+fsum((4 if j%2 else 2)*f(a+h*j) for j in range(1,n)))

# Direct integration in y of a Gaussian times the derivative of a second one.
def G(t,y): return exp(-y*y/(4*t))/sqrt(4*pi*t)
def first(t,T): return sqrt(t/T)/(4*pi*(t+T))
def bound(S,T):
    x = sqrt(S/T)
    return (x-atan(x))/(2*pi)
err=[]
for t,T in product([.002,.04,.5,1.,3.,20.,200.], repeat=2):
    L=14*sqrt(t*T/(t+T))
    z=simpson(lambda y:G(t,y)*G(T,y)*y/(2*T),0,L)
    err.append(abs(z/first(t,T)-1))
    a=sqrt(t/T)
    # Integrate at tau=T*tan(theta)^2 so both extremes are tested.
    end=atan(a)
    z=simpson(lambda p:first(T*tan(p)**2,T)*2*T*tan(p)/cos(p)**2,0,end,32768)
    err.append(abs(z/bound(t,T)-1))
print('First-pass integrals:',len(err),'max relative discrepancy',max(err))
assert max(err)<2.e-6

# Independent discrete Fourier evaluation of the zero-mean steps and derivatives.
e=[]
for r,j in product([1.01,1.04,1.4,2,7,50],range(1,20)):
    eta=pi*j/40
    t=2*eta
    nmax=2500
    k=fsum(sin(n*t)*r**(-2*n)/n for n in range(1,nmax))
    kr=2*fsum(sin(n*t)*r**(-2*n) for n in range(1,nmax))
    e.extend([abs(k-atan(sin(t)/(r*r-cos(t)))),
              abs(kr-2*r*r*sin(t)/(r**4-2*r*r*cos(t)+1))])
    assert kr>=k>0
print('Poisson series and log derivatives:',len(e),'max absolute discrepancy',max(e))
assert max(e)<1.e-11

# Ellipses g(w)=w+d/w. Include an intentionally wrong orientation and a lost factor.
def test_map(r,d):
    X=lambda t:t+d/t
    Xp=lambda t:1-d/(t*t)
    def velocity(x):
        t=(x+sqrt(x*x-4*d))/2
        return (1-t**-2)/Xp(t)
    T=simpson(velocity,X(1),X(r),4096)
    S=simpson(lambda t: 2*sin(t)/hypot((1+d)*sin(t),(1-d)*cos(t))*
                hypot((1+d)*sin(t),(1-d)*cos(t)),0,pi)
    assert abs(T-(r-1)**2/r)<2.e-9 and abs(S-4)<1.e-10
    w=velocity(X(r))
    return 2*w/(1-w)*bound(S,T)
vals=[test_map(r,d) for r,d in product([1.01,1.1,1.5,2.0,4.0,8.0],[0,.15,.3,.5])]
wrong=test_map(1.05,-.65)
assert min(vals)>4/pi and wrong<1
print('Conformal tests (ellipses, not vortex patches):',len(vals),'min ratio',min(vals))
print('Swapping the long axis gives',wrong,'and halving the first pass gives',min(vals)/2)
assert min(vals)/2<1
ratios=[]
for j in range(-750,751):
    r=1+10**(j/100)
    # tan(theta)=1/sqrt(r); z=tan(2 theta).
    x=1/sqrt(r)
    diff=(x/(1-x*x)-atan(x)) if x>.04 else fsum((1-(-1)**n/(2*n+1))*x**(2*n+1) for n in range(1,12))
    val=2*(r-1)*(r+1)*diff/pi
    ratios.append(val)
    assert val>4/pi-1.e-7
    assert 4*r*(x-atan(x))>0
print('Radius tests:',len(ratios),'small-gap ratio',ratios[0],'limit',4/pi)
# Constant curl in the unit disk with psi = |x|^2-1. Divide (7) by pi.
assert -4*2*2 == -(-4)**2


# Separate finite transport experiment. Use the implicit reflecting heat step
# (Id - dt Laplacian)^{-1} with exact fractions, and independent direct
# solution of the 4-block system for U1, L1, C, and the outgoing trace.
def solve(a,b):
    n=len(b)
    a=[list(map(Q,row))+[Q(y)] for row,y in zip(a,b)]
    for i in range(n):
        j=next(j for j in range(i,n) if a[j][i])
        a[i],a[j]=a[j],a[i]
        a[i]=[z/a[i][i] for z in a[i]]
        for j in range(n):
            if j!=i and a[j][i]:
                q=a[j][i]
                a[j]=[x-q*y for x,y in zip(a[j],a[i])]
    return [row[-1] for row in a]

N=8
def test(a,b):
    S=Q(2); H=Q(1)
    m=4*N
    mat=[[Q(0)]*m for _ in range(m)]
    rhs=[Q(0)]*m
    inc=[Q(-j,(j*j+4)**2) for j in range(1-N,N,2)]
    for col,t in [(0,S),(N,S),(2*N,H)]:
        for i in range(N):
            row=mat[col+i]
            row[col+i]=1
            for j in (i-1,i+1):
                if 0<=j<N:
                    row[col+i]+=t
                    row[col+j]-=t
    for i in range(N):
        # Forward routing by incoming edge, with threshold between indices.
        iu=i if i>=a else N+i
        rhs[iu]=inc[i]
        mat[iu+N if iu<N else iu-N][2*N+i]-=1
        mat[2*N+i][i if i<b else N+i]-=1
        mat[3*N+i][3*N+i]=1
        mat[3*N+i][N+i if i<b else i]-=1
    z=solve(mat,rhs)
    u,l,c,o=(z[j*N:(j+1)*N] for j in range(4))
    assert max(map(abs,z))<=max(map(abs,inc)) and sum(o)==sum(inc)
    au=[S*u[i]+H*c[i] for i in range(min(a,b))]
    al=[S*l[i]+H*c[i] for i in range(max(a,b),N)]
    assert len(set(au))==len(set(al))==1
    total=[S*u[i]+S*l[i]+H*c[i] for i in range(N)]
    for i in range(N):
        lap=sum(total[j]-total[i] for j in (i-1,i+1) if 0<=j<N)
        assert lap==o[i]-inc[i]
    return au[0],al[-1]

tests={(a,b):test(a,b) for a in range(1,N) for b in range(1,N)}
for (a,b),(u,l) in tests.items():
    assert tests[(N-a,N-b)]==(-l,-u)
    if a==b==N//2: assert u==-l<0
    if a==b!=N//2: assert (a-N//2)*(u+l)<0
print('Finite graph (rational arithmetic), exact balance and reflection:',len(tests))
print('Equal thresholds in order, sums of the two means:',
      [round(float(sum(tests[(i,i)])),7) for i in range(1,N)])
print('Checks complete. No claim of numerical validation of the continuum limit.')


# Independent check of (15)-(16) on a smooth whole-plane stream
# psi=(x+lambda*y) exp(-x^2-y^2). The y-part cancels. At radius r,
# integrate the first cosine coefficient of log(|z-Q|/|z-P|) analytically.
def axis_kernel(r,x): return r/x if r<=x else x/r
def density(r,a,b):
    return .5*(axis_kernel(r,a)-axis_kernel(r,b))*(8-4*r*r)*r*r*exp(-r*r)
err=[]
for a,b in [(.08,.28),(.25,1.),(.65,1.1),(1.,2.),(2.,3.)]:
    v2=simpson(lambda x:(2*x*x-1)*exp(-x*x),a,b)
    direct=a*exp(-a*a)-b*exp(-b*b)
    pot=sum(simpson(lambda r:density(r,a,b),x,y)
            for x,y in [(0,a),(a,b),(b,12.)])
    err.extend([abs(v2-direct),abs(pot-direct)])
assert max(err)<1.e-10
print('Axis velocity and logarithmic potential checks:',len(err),'max error',max(err))

