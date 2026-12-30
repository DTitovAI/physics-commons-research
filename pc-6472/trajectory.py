"""Floating point diagnostics for the actual sqrt(3) example, not certified bounds.
Integrate the KG momenta divided by sqrt(V), rather than velocity vs log a.
No imports from either power-series script. Python 3 standard library only.
"""
import math as m

A = (2+m.sqrt(3))/2
D = (2-m.sqrt(3))/2
k = 4/(3*A)
nu = 1/3

def matter(x,y):
    th = m.tanh(k*x)
    ell = A*th+D*th*th
    L = (A/k)*m.log(m.cosh(k*x))+D*(x-th/k)
    e = m.exp(-x*x)
    p = x*x*e/100
    pp = x*(1-x*x)*e/50
    w = m.atan(y)
    logV = m.log(3)-L-p*w-m.log1p(nu*y*y)
    return (logV,ell+pp*w,2*nu*y/(1+nu*y*y)+p/(1+y*y))

def read(X):
    x,y,rx,ry,integral,lam,tau = X
    lv,bx,by = matter(x,y)
    W2 = (1+(rx*rx+ry*ry)/2)/3
    logH = (lv+m.log(W2))/2
    eps = (rx*rx+ry*ry)/(2*W2)
    return eps,2*eps/3-1,logH,abs(logH-integral)

def rhs(z,X):
    x,y,rx,ry = X[:4]
    lv,bx,by = matter(x,y)
    W = m.sqrt((1+(rx*rx+ry*ry)/2)/3)
    vx,vy = rx/W,ry/W
    drag = -3+(vx*bx+vy*by)/2
    # Only assemble the two lengths for the early interval ending at z=-1.
    # The later entries of these accumulators are ignored.
    dist = m.exp(z-lv/2)/W if z<=-0.5 else 0.0
    return vx,vy,rx*drag+bx/W,ry*drag+by/W,-(vx*vx+vy*vy)/2,dist,dist/m.hypot(1,m.exp(z))

def offset(X,D,h):
    return tuple(x+h*d for x,d in zip(X,D))

def advance(z,X,h):
    s1 = rhs(z,X)
    s2 = rhs(z+h/2,offset(X,s1,h/2))
    s3 = rhs(z+h/2,offset(X,s2,h/2))
    s4 = rhs(z+h,offset(X,s3,h))
    return tuple(x+h*(a+2*b+2*c+d)/6 for x,a,b,c,d in zip(X,s1,s2,s3,s4))

def run(sign,start,steps):
    a = m.exp(-start)
    B,E = D*k*k/2, 3/(100*(10-6*nu))
    x,y = sign*a+B*a*a,E*a*a
    vx,vy = sign*a+2*B*a*a,2*E*a*a
    W = 1/m.sqrt(3-(vx*vx+vy*vy)/2)
    X = (x,y,vx*W,vy*W,-a*a/4,a+a**3/12,a-a**3/12)
    h = 1/steps
    seen = {}
    maxresid = 0
    crossing = None
    prev = read(X)[0]
    for n in range(-start*steps,96*steps):
        z = n/steps
        Y = advance(z,X,h)
        eps,w,logH,resid = read(Y)
        maxresid = max(maxresid,resid)
        assert sign*Y[0]>0 and sign*Y[2]>0 and Y[1]>0 and Y[3]>0 and eps<3
        if crossing is None and prev<1<=eps:
            lo,hi = 0,h
            for _ in range(40):
                mid=(lo+hi)/2
                if read(advance(z,X,mid))[0]<1:
                    lo=mid
                else:
                    hi=mid
            crossing=z+(lo+hi)/2
        if n+1==-steps:
            assert eps<1
            length,proper = Y[5:]
            avg=m.exp(-1)/length
            assert 0<proper<length and m.exp(logH)<=avg<=1
        if n+1 in (8*steps,32*steps,96*steps):
            seen[(n+1)//steps]=w
        X,prev=Y,eps
    assert crossing is not None and eps>1
    return (crossing,length,proper,avg,seen[8],seen[32],seen[96]),maxresid

def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    print("sqrt(3) and 2 tails, nu=1/3, z=log(a), |C|=P=1")
    print("sign start steps per unit z  first sampled exit (refined)  null length  proper length  Havg at z=-1  w(8) w(32) w(96)  max logH residual")
    for sign in (-1,1):
        prev = None
        for start,steps in ((12,32),(14,64),(16,128),(18,256)):
            values,err = run(sign,start,steps)
            print(sign,-start,steps,*(format(x,".8f") for x in values),format(err,".2e"))
            if prev is not None:
                gap=max(abs(x-y) for x,y in zip(prev,values))
            prev=values
        assert gap<1e-6 and err<1e-7
        expected = (0 if sign<0 else 1/3)
        errors = [abs(w-expected) for w in values[-3:]]
        # Negative control. Finite samples refute the monotone-convergence guess.
        assert errors[1] > max(errors[0],errors[2])
        print("monotone approach at all three samples?",errors[0]>=errors[1]>=errors[2])
        assert errors[2]<0.01
        print("last two grids agree within 1e-6 at the reported diagnostics")
    print("Limits, monotonicity of H and eventual exit are analytical, not inferred from samples.")

if __name__=="__main__":
    main()
