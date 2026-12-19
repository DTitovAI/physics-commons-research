"""Finite diagnostics for the constant-prefactor construction. Python 3, mpmath 1.3.0."""
from mpmath import mp
if not __debug__:
    raise RuntimeError("Run without -O")
mp.dps=120
pi=mp.pi
A=8*mp.catalan/pi
def C(t):
    return mp.cospi(t/2)
def close(x,y):
    assert abs(x-y)<mp.mpf("1e-75")*(1+abs(x)+abs(y))

def U(x):
    if x<=0:return mp.mpf(0)
    if x>mp.mpf("0.5"):return A-U(1-x)
    # Integral of log cot by Clausen's sine series and its odd part.
    z=pi*(mp.mpf("0.5")-x)
    integral=2*(mp.clsin(2,z)-mp.clsin(2,2*z)/4)
    return A/2-2*integral/pi

close(U(mp.mpf("0.5")),A/2)
close(U(mp.mpf("0.25")),mp.quad(lambda s:2*mp.atanh(mp.sinpi(s)),[0,mp.mpf("0.25")]))
print("sigma",mp.nstr(2*A,15))

for n in (4,9,16,32):
    h=mp.mpf(1)/(2*n)
    a=h/2
    grid=[(j+mp.mpf("0.5"))*h for j in range(-n,n)]
    def P(x):
        return mp.fprod(C(x+v)/C(v) for v in grid)
    b=P(1)
    # Coefficients by pairing the opposite shifts.
    coef={0:mp.mpf(1)}
    for t in grid[n:]:
        c=mp.cospi(t)
        nxt={}
        for j,x in coef.items():
            for k,y in [(-1,mp.mpf("0.5")),(0,c),(1,mp.mpf("0.5"))]:
                nxt[j+k]=nxt.get(j+k,0)+x*y/(1+c)
        coef=nxt
    def F(t):
        return 2*mp.fsum(x*mp.sincpi(2*n*t-j) for j,x in coef.items())
    def H(t):
        return (C(t-a)*F(t-a)+C(t+a)*F(t+a))/2
    def g(t):
        def w(x):
            return P(x) if abs(x)<=1 else 0
        return C(t)*(w(t+a)+w(t-a))/2
    for t in [mp.mpf("0.137"),mp.mpf("0.5"),1-h,mp.mpf("1.2"),mp.mpc(".23",".017")]:
        close(mp.fsum(x*mp.expjpi(t*j) for j,x in coef.items()),P(t))
        close(P(t)*P(1-t),b*mp.cospi(2*n*t))
        close(C(t-.5)*P(t+a),C(t+.5)*P(t-a))
    largest=mp.mpf(0)
    for j in range(39):
        t=mp.mpf(j)/38
        if t+h<=1:
            res=abs(C(t+h-.5)*F(t+h)-C(t+.5)*F(t))
            assert res < 20*h*mp.exp(-A*n)
        value=mp.sqrt(n)*abs(F(t))*mp.exp(n*U(max(0,t-a)))
        largest=max(largest,value)
    for t in [mp.mpf(1),1+a,1+1/mp.sqrt(n),mp.mpf("1.73"),mp.mpf("3.11")]:
        assert mp.sqrt(n)*(1+mp.sqrt(n)*(t-1))*abs(F(t))*mp.exp(n*A)<20
    assert largest<20
    assert 1<abs(b)*mp.exp(n*A)<4
    if n==4:
        # Independently integrate the filtered pulse with jumps at the two cutoff shifts.
        t=mp.mpf(".387")
        observed=2*mp.quad(lambda x:g(x)*mp.cospi(2*n*t*x),[0,1-a,1+a])
        close(observed,H(t))
        assert abs(observed-C(t)*(F(t-a)+F(t+a))/2)>mp.mpf("0.00001")
    print("N",n,"scaled endpoint",mp.nstr(abs(b)*mp.exp(n*A),9),
          "largest sampled shifted Fourier ratio",mp.nstr(largest,9))
print("Reflection, recurrence, exterior samples, shift order and direct quadrature passed")

for n in [8,24,64,160]:
    theta=pi/(4*n)
    c=mp.fprod(mp.cos(theta*j) for j in range(1-n,n+1))
    K=mp.mpf(4*n)/2**(4*n-1)
    trace=0
    for l in range(n):
        j=l+mp.mpf(".5")
        trace+=2*c*c/(K*mp.cos(2*theta*j))
        c*=mp.cos(pi/4+theta*(l+1))/mp.cos(pi/4-theta*(l+1))
    print("n",n,"scaled trace",mp.nstr(trace*mp.sqrt(n)*mp.exp(-A*n),9))
