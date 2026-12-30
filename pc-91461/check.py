"""Finite checks, independent of asymptotic error bounds. Python 3.9+ and NumPy."""
from math import pi, log, sqrt
import numpy as np

def circular(n,depth,amount):
    # Nonzero derivative of log weight inside the cut; a symmetric smooth bump
    # at each endpoint. Compare both signs of the tilt in the loop equation.
    D=4.
    q=pi/D
    z=.24+.18j
    width=.35
    nodes,mass=np.polynomial.legendre.leggauss(120)
    def grid(b):
        edges=np.array([-2,0,b*width,b*(1-width),b,2.])
        x=np.concatenate([l+(r-l)*(1+nodes)/2 for l,r in zip(edges,edges[1:])])
        dx=np.concatenate([(r-l)*mass/2 for l,r in zip(edges,edges[1:])])
        active=(x>0)&(x<b)
        y=np.minimum(x,b-x)/(b*width)
        m=(y>0)&(y<1)
        t=y[m]
        h=np.zeros_like(x); dh=np.zeros_like(x)
        h[m]=(4*t*(1-t))**3
        dh[m]=192*(t*(1-t))**2*(1-2*t)*np.sign(b-2*x[m])/(b*width)
        w=np.exp(-depth*active.astype(float)+amount*h)
        B=np.exp(2j*q*np.outer(x,np.arange(n)))/sqrt(D)
        def gram(v):
            return B.conj().T@((dx*w*v)[:,None]*B)
        return x,dx,w,dh,B,gram
    def det(b):
        return np.log(np.linalg.eigvalsh(grid(b)[-1](1))).sum()
    x,dx,w,dh,B,gram=grid(1.)
    inv=np.linalg.inv(gram(1))
    dens=w*np.sum((B@inv)*B.conj(),axis=1).real
    edge=np.exp(2j*q*np.outer([0.,1.],np.arange(n)))/sqrt(D)
    p=(1-np.exp(-depth))*np.diag(edge@inv@edge.conj().T).real
    assert abs(p[0]-p[1])<1.e-10
    y=q/np.tan(q*(z-x))
    A=inv@gram(y)
    var=np.trace(inv@gram(y*y)-A@A)
    complex_var=(np.trace(inv@gram(abs(y)**2))-
                 np.trace(inv@gram(y.conj())@A)).real
    assert 0<=complex_var<=(q+1/z.imag)**2
    left=np.trace(A)**2+var+(n*q)**2
    rhs=p[0]*q*(1/np.tan(q*z)-1/np.tan(q*(z-1)))
    tilt=amount*np.dot(dx*dens,dh*y)
    right=rhs-tilt
    error=abs(left-right)
    assert error<2.e-8 and abs(left-rhs-tilt)>.01
    expected=-p[1]-amount*np.dot(dx*dens,x*dh)
    step=1.e-5
    slope=(det(1+step)-det(1-step))/(2*step)
    assert abs(slope-expected)<3.e-7
    print("modes",n,"loop error < 2e-8; reversed sign rejected; dilation error < 3e-7")

def line():
    # Continuum pressure under dilation via two distinct Nyström evaluations:
    # vary length in sine kernel vs. evaluate jumps and tilt directly.
    t=32.
    a=.9
    s=.4
    r=.16
    nodes,mass=np.polynomial.legendre.leggauss(48)
    x=np.concatenate([l+(b-l)*(1+nodes)/2 for l,b in [(0,r),(r,1-r),(1-r,1)]])
    dx=np.concatenate([mass*u/2 for u in [r,1-2*r,r]])
    y=np.minimum(x,1-x)/r
    h=np.zeros_like(x); hp=np.zeros_like(x)
    z=y[y<1]
    h[y<1]=(4*z*(1-z))**3
    hp[y<1]=192*(z*(1-z))**2*(1-2*z)*np.sign(1-2*x[y<1])/r
    w=np.exp(-4*a+s*h)
    def kernel(t):return t/(2*pi)*np.sinc(t*(x[:,None]-x[None,:])/(2*pi))
    def logdet(t):
        v=np.sqrt(dx*(1-w))
        return np.log1p(-np.linalg.eigvalsh((v[:,None]*kernel(t))*v)).sum()
    K=kernel(t)
    inv=np.linalg.inv(np.eye(x.size)+K*(dx*(w-1)))
    density=w*np.diag(inv@K)
    k=t/(2*pi)*np.sinc(t*x/(2*pi))
    p=(1-np.exp(-4*a))*(t/(2*pi)+np.dot(k*dx*(1-w),inv@k))
    s0=2.e-5
    result=(logdet(t*(1+s0))-logdet(t*(1-s0)))/(2*s0)
    assert abs(result+p+s*np.dot(x*hp,dx*density))<1.e-6
    print("continuum dilation error < 1e-6")

def constant():
    # Integrate the subtracted tail after sqrt(1-alpha/x)=1-u^4.
    alpha=8/pi
    z,w=np.polynomial.legendre.leggauss(100)
    u=(1+z)/2
    y=1-u**4
    val=alpha*(1-log(alpha)+log(alpha)**2/4)
    val-=2*alpha*np.dot(w,u**3*y*np.log(alpha/(u**4*(1+y)))/(1+y)**2)
    b=1.5-log(2/pi)
    d=log(4)
    direct=4/pi**2*(d*d+(2*b-1)*d)+4/3+2*val/pi
    closed=4/pi**2*((1+log(2*pi))**2+1)
    assert abs(direct-closed)<1.e-11
    print("subtracted edge integral %.11f, requested coefficient %.11f"%(val,closed))
    print("coefficient D* %.11f, Barnes log(a) coefficient -1/6"%((1-log(2/pi))**2+1))

if __name__=="__main__":
    for n in (8,23,40):
        circular(n,2.1,.45)
    line()
    constant()
