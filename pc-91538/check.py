"""Independent finite-difference and quadrature checks. Python 3, standard library."""
from math import sqrt, exp, log


def wall(z, strength, width):
    # Smooth version of a wall with a jump in w' near z=1.
    # Rationalize the difference of square roots at the origin.
    b = sqrt(1 + width**2)
    a = sqrt((z-1)**2 + width**2)
    w = z * (1 + strength * ((z-2)/(a+b) + 1/b))
    wp = 1 + strength * ((z-1)/a + 1/b)
    return w, wp/w


def integrate(f, start, end, ini, n):
    y = ini
    h = (end-start)/n
    def inc(y,k,s):
        return tuple(a+s*b for a,b in zip(y,k))
    for j in range(n):
        x = start+h*j
        a = f(x, y)
        b = f(x+.5*h, inc(y,a,.5*h))
        c = f(x+.5*h, inc(y,b,.5*h))
        d = f(x+h, inc(y,c,h))
        y = tuple(u+h*(v+2*w+2*r+s)/6 for u,v,w,r,s in zip(y,a,b,c,d))
    return y


def cap(T, e, strength, width, l, n):
    """Compute P(l), Q(l) and the components on the right of (9)."""
    t = exp(l)
    def wh(z):
        return wall(z,strength,width)
    def dg(z):
        w,h=wh(z)
        return 3*(z/w)**3*(1-z*h)
    ht = wh(T)[1]
    tip = (2/(3*ht))*dg(T)/T**2
    # Inverse coordinate, followed by the square root of log depth.
    r0 = 1.e-6*T
    stop = .045/ht
    def inv(r,y):
        z,v=y[:2]
        a=sqrt(1-v*v)
        chi = 3*wh(z)[1]*r*a/(-v)
        return v/a, -v/r-3*wh(z)[1]*a, t*t*r/(a*wh(t*z)[0]**3), (2-chi)/v*dg(z)/z**2
    y0=(T-.75*ht*r0*r0,-1.5*ht*r0,.5*t*t*r0*r0/wh(t*T)[0]**3,0.)
    z,v,area,bulk=integrate(inv,r0,stop,y0,n//5)
    H=stop*sqrt(1-v*v)/(-v)
    maxchi=[0.]
    def curve(x,y):
        z=T*exp(-x*x)
        r,H=y[:2]
        s=H/r
        chi=3*wh(z)[1]*H
        maxchi[0]=max(maxchi[0],chi)
        q=sqrt(1+s*s)
        return tuple(2*x*k for k in (z*s, -z*(chi-1+s*s*(chi-2)),
                z*t*t*r*q/wh(t*z)[0]**3, s*q*(chi-2)*dg(z)/z))
    r,H,A,bulk=integrate(curve,sqrt(log(T/z)),sqrt(log(t*T/e)),(stop,H,area,bulk),n)
    z=e/t
    w,h=wh(z)
    s=H/r
    chi=3*h*H
    uv=-(z/w)**3*s*sqrt(1+s*s)*(chi-2)/z
    return dict(Q=t*r,P=A,uv=uv,tip=tip,bulk=bulk,s=s,sp=(1+s*s)*(3*h*s-1/r),maxchi=maxchi[0])


def test(T, cut, strength, width, n):
    e=cut*T
    dl=0.002
    a,b,c,d,f=[cap(T,e,strength,width,k*dl,n) for k in (-2,-1,0,1,2)]
    def d1(y):
        return (a[y]-8*b[y]+8*d[y]-f[y])/(12*dl)
    def d2(y):
        return (-a[y]+16*b[y]-30*c[y]+16*d[y]-f[y])/(12*dl**2)
    R=c['Q']
    P=c['P']
    Q1=R+e*c['s']
    Q2=Q1-e**2*c['sp']
    assert abs(d1('Q')-Q1)<2e-7 and abs(d2('Q')-Q2)<1e-5
    assert c['maxchi']<2 and c['bulk']>=-1.e-9 and c['tip']<=1.e-9
    lhs=d2('P')-P
    rhs=c['uv']+c['tip']-c['bulk']
    pr=R*c['s']/sqrt(1+c['s']**2)/wall(e,strength,width)[0]**3
    assert abs(d1('P')/Q1-pr)<1e-6*max(1,abs(pr))
    assert abs(lhs-rhs)*R<1e-5, (T,cut,strength,width,n,lhs,rhs)
    theta=(R/Q1)**2
    bound=.5*R*(theta*rhs+(theta-1)*(P-R*pr)+theta*(R-Q2)*pr)
    return bound,abs(lhs-rhs)*R,c


if __name__=='__main__':
    largest=0.
    for strength,width in ((0.,1.),(.25,.7),(2.,.08),(1.4,.035)):
        for T in (.48,1.,2.5):
            x,err1,_=test(T,.08,strength,width,2700)
            y,err2,c=test(T,.08,strength,width,5400)
            largest=max(largest,err1,err2)
            assert abs(x-y)<1.e-6
            if T==1. and strength:
                assert abs(c['tip'])*T>.01 and c['bulk']*T>.001
            print('strength=%.2f width=%.3f T=%.2f   dilation upper value at e/T=.08  %.7f' %
                  (strength,width,T,y))
    print('24 integration runs of (9), each using five dilations')
    print('all radius-weighted second-variation discrepancies below 1e-5:',largest<1.e-5)
    for cut in (.1,.04,.02,.01):
        c=cap(1.,cut,0.,1.,0.,9000)
        R,s=c['Q'],c['s']
        sr=R*s/sqrt(1+s*s)/cut**3
        theta=(R/(R+cut*s))**2
        val=.5*R*(theta*c['uv']+(theta-1)*(c['P']-R*sr)
                    +theta*(-cut*s+cut**2*c['sp'])*sr)
        print('pure AdS, e/T=%.3f  normalized curvature %.9f' % (cut,val))
    assert abs(val-.125)<.001
