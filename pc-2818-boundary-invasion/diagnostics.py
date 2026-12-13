"""Check the Jacobian and entropy signs for the limiting single pulse."""
from math import sin,cos,cosh,sinh,tanh,log,pi,fsum
for a in (.04,.25,.75,1.5):
    # y'=2cos(y). The map on sin(y) is a fractional linear transformation.
    c,s=cosh(2*a),sinh(2*a)
    def flow(x,y):
        d=c+s*y
        return (x/d,(s+c*y)/d)
    N=8192
    grid=[2*pi*(i+.5)/N for i in range(N)]
    logs=[]
    err=0
    for th in grid:
        x,y=cos(th),sin(th)
        X,Y=flow(x,y)
        assert Y>y and abs(X*X+Y*Y-1)<1.e-12
        # d/dtheta followed by oriented projection onto the unit tangent
        den=c+s*y
        dx=(-y*den-s*x*x)/den**2
        dy=(c*x*den-(s+c*y)*s*x)/den**2
        jac=X*dy-Y*dx
        assert jac>0
        err=max(err,abs(1/den-jac))
        logs.append(-log(jac))
    rate=fsum(logs)/N
    assert err<1.e-10 and abs(rate-2*log(cosh(a)))<2.e-12
    print('pulse',a,'uniform input mean negative log Jacobian',format(rate,'.10f'))
