"""Numerical controls. NumPy, no external inputs. These are not rigorous error bounds."""
import numpy as np
from math import sqrt

if not __debug__:
    raise SystemExit('Run with assertions enabled.')

def integrate(k,g,q,A,B,C,nu,T,mode,N,steps):
    # Direct sideband evolution for velocity Re[exp(i(k x+g z)) sum c_n exp(i n q z)].
    n=np.arange(-N,N+1)
    r2=k*k+(g+q*n)**2
    if mode=="angle":
        weight=np.maximum(1-25*(r2-1)**2,0)**8
    else:
        weight=((r2>=.25)&(r2<=1)).astype(float)
    c=np.zeros(2*N+1,dtype=complex)
    c[N]=B
    c[N-1]=c[N+1]=.5j*C
    # last three variables: nonlinear outward transfer, viscous loss, full loss
    m=len(c)
    state=np.r_[c,0.,0.,0.]
    def rhs(t,v):
        f=v[:m]
        # convolution by cos with zero exterior
        s=np.zeros_like(f)
        s[1:]+=f[:-1]
        s[:-1]+=f[1:]
        nl=-.5j*k*A*np.exp(-nu*q*q*t)*s
        loss=2*nu*r2*abs(f)**2
        result=np.empty_like(v)
        result[:m]=nl-nu*r2*f
        result[m:]=(-2*np.vdot(weight*f,nl).real,weight@loss,loss.sum())
        return result
    dt=T/steps
    for j in range(steps):
        t=j*dt
        a=rhs(t,state)
        b=rhs(t+dt/2,state+dt*a/2)
        d=rhs(t+dt/2,state+dt*b/2)
        e=rhs(t+dt,state+dt*d)
        state+=dt/6*(a+2*b+2*d+e)
    e0=weight@abs(c)**2
    et=weight@abs(state[:m])**2
    export,loss,full=state[m:].real
    assert abs(et-e0+export+loss)<2e-9
    assert abs((abs(state[:m])**2).sum()+full-(abs(c)**2).sum())<2e-9
    return np.array([e0,et,export,loss])

def run(*args):
    lo=integrate(*args,12,192)
    hi=integrate(*args,24,384)
    assert np.max(abs(hi-lo))<3e-9
    return hi

def short(T,nu):
    k=.9997
    q=.03
    A,B,C=.59,.5,.625
    def modes(r):
        return run(k,0,q,A*r,B*r,C*r,nu,T,'short')
    def gap(x,y,total,j):
        assert abs(x[0]-y[0])<1e-14
        d=abs(x-y)/(2*total*T**(j-1))
        assert d[2]+1e-12>=d[1]
        assert d[1]>{2:.229,3:.047,4:.0072}[j]
        return d[1]
    u,v=modes(1),modes(-1)
    h=A**2+B**2+C**2/2
    r2=gap(u,v,h,2)
    r4=gap((u+8*modes(-.5))/9,(v+8*modes(.5))/9,h/3,4)
    A,B,C=.70,.57,0
    r3=gap(modes(1),run(k,0,q,0,B*sqrt(2),0,nu,T,'short')/2,A*A+B*B,3)
    print('short  t=%g  nu=%g  scaled energy half gaps %.8f %.8f %.8f'%(T,nu,r2,r3,r4))

def angle(g):
    k=sqrt(1-g*g)
    T=4.8096
    nu=1e-6
    v=run(k,g,.5,.5,.5,0,nu,T,'angle')/.25
    assert abs(v[0]-1)<1e-14
    if g==0:assert v[2]>.99998
    if g==1:assert abs(v[2])<1e-14
    x=np.arange(32)*(2*np.pi/32)
    # evaluate the derivative statistic by averaging both phases
    M=np.mean((.5**2*.5*g*np.sin(x[:,None])*np.sin(x[None,:]))**2)
    assert abs(M-g*g/256)<1e-16
    print('angle  gamma=%.2f  M1=%.10f  remaining=%.10f  export=%.10f  viscous=%.10f'%
          (g,M,*v[1:]))

if __name__=='__main__':
    for time in (.015625,.0625,.125):
        for viscosity in (1e-6,.01):
            short(time,viscosity)
    for gamma in (0,.4,.9,1):
        angle(gamma)
    print('Floating-point cross-checks passed.')
