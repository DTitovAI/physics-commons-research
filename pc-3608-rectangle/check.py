"""Independent spectral recovery and shape checks. No quadrature is used as proof."""
from math import pi, sin, cos, sqrt, log, fsum

def integrate(g, b=pi/2, n=512):
    d = b/n
    return d/3 * fsum((1 if i in (0,n) else 2 if i%2==0 else 4)*g(i*d)
                       for i in range(n+1))

def wall(k,theta):
    q = (1-k*k)*sin(theta)**2
    s = sqrt(k*k+q)
    return s, q/s if s else 0

def geometry(k, X, n=512):
    if k == 1:
        return 1., 0., X
    e = integrate(lambda t:k*k*cos(t)**2/sqrt(1-k*k*sin(t)**2),n=n)
    h = integrate(lambda t:wall(k,t)[1],n=n)
    return e,h,exterior(k,X,e,n)

def exterior(k,x,e,n):
    return e+integrate(lambda t:sqrt(1-k*k/(1+t*t)),sqrt(x*x-1),n)

def spectral(k,a,b,d,r,n):
    X,M = (a+b)/(b-a),2*a*b/(b-a)
    e,h,f = geometry(k,X,n)
    c = d/f
    def layer(t):
        s,wt = wall(k,t)
        return wt*log((r+M/(X-s))/(r+M/(X+s)))
    return d+c*M/r+c*integrate(layer,n=n)/pi

def solve(X,D,A):
    lo,hi = 0.,1.
    for _ in range(48):
        k=(lo+hi)/2
        e,h,f=geometry(k,X)
        if D*h/f>A:
            lo=k
        else:
            hi=k
    return k

if __name__ == '__main__':
    cases=0
    worst=0.
    for a,b,d in [(1.,4.,1.),(1.,1.1,2.),(.25,4.,.37)]:
        X,M = (a+b)/(b-a),2*a*b/(b-a)
        assert abs(X-M/a+1)<1e-13 and abs(X-M/b-1)<1e-13
        E0,Astar=d/X,d/sqrt(X*X-1)
        before=(-1.,2*Astar)
        for j in range(33):
            k=j/32
            e,h,f=geometry(k,X,2048)
            E,A=d*e/f,d*h/f
            assert E>before[0] and A<before[1]
            assert E/E0+A/Astar<=1+1e-10
            before=(E,A)
            for rel in (.3,1.,7.):
                r=a*rel
                S=X+M/r
                assert abs((S-1)/(S+1)-a*(b+r)/(b*(a+r)))<1e-13
                model=d*exterior(k,S,e,4096)/f
                found=spectral(k,a,b,d,r,4096)
                err=abs(model-found)/model
                worst=max(worst,err)
                assert err<1e-8,(a,b,k,rel,err)
                cases+=1
    k=solve(5/3,1.,3/8)
    e,h,f=geometry(k,5/3,2048)
    assert abs(h/f-3/8)<1e-10 and 0<e/f<.3
    print('D=1, band [1,2], A=0.375')
    print('k=%.10f E=%.10f, endpoint mixture E=0.3000000000'%(k,e/f))
    print('plateau on squared frequencies [%.10f, %.10f]'%(8/(5+3*k),8/(5-3*k)))
    print('spectral recovery cases',cases,'max relative discrepancy %.2g'%worst)
    print('PASS: internal floating-point checks')

# Test the real part on the cut, including both edges and both plateau junctions.
# Integrate log distances to the moving endpoints of each spectral layer.
def boundary(k,u,n):
    from math import asin
    X,M=5/3,8/3
    x=M/(X-u)
    e,h,f=geometry(k,X,2048)
    split=asin(sqrt(max(0.,(u*u-k*k)/(1-k*k))))
    def piece(l,r):
        if r<=l:
            return 0.
        def integrand(v):
            if v<=0 or v>=pi/2-1e-14:
                return 0.
            s,wt=wall(k,l+(r-l)*sin(v)**2)
            return ((r-l)*sin(2*v)*wt*
                    log(abs((M/(X-s)-x)/(M/(X+s)-x))))
        return integrate(integrand,n=n)
    real=1-M/(x*f)+(piece(0.,split)+piece(split,pi/2))/(pi*f)
    target=e if abs(u)>=k else integrate(
        lambda t:k*k*cos(t)**2/sqrt(1-k*k*sin(t)**2),asin(abs(u)/k),2048)
    return abs(real-(-1 if u<0 else 1)*target/f)

if __name__=='__main__':
    for n in (256,1024,4096):
        emax=max(boundary(k,u,n) for u in (-1.,-.9,-k,-.2,0.,.2,k,.9,1.))
        print('on-cut recovery, steps %d, max error %.4g'%(n,emax))
    assert emax<5e-7
    print('PASS: band endpoints, plateau and shoulders')
