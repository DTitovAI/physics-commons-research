"""Independent forms of a scalar + cold matter + ideal radiation crossing.
Units have reduced Planck mass 1. Perturbations are linear response amplitudes.
No likelihood or observed data enter this test.
"""
from math import sqrt

def potential(x, r):
    if abs(x) >= r:
        return (0.5*x*x, x, 1.)
    u=x/r
    t=1-u*u
    b=1-t**4
    db=8*u*t**3/r
    ddb=8*t*t*(1-7*u*u)/(r*r)
    return (0.5*x*x*b*b, x*b*b+x*x*b*db,
            b*b+4*x*b*db+x*x*(db*db+b*ddb))

def rhs(x,y,r,k,s,clock):
    t,a,v,eta,dm,dr,theta,f,w=y
    V,V1,V2=potential(x,r)
    if clock:
        E=v
        q=s*sqrt(2*(E-V))
    else:
        q=v
        E=.5*q*q+V
    assert s*q>.24
    dust=.35/a**3
    rad=.15/a**4
    H=sqrt((dust+rad+E)/3)
    dH=-.5*(dust+4*rad/3+q*q)
    if clock:
        phi_density=w-3*H*q*q*f
        phi_momentum=q*q*f
        dv=-3*H*q*q
    else:
        phi_density=q*w+V1*f
        phi_momentum=q*f
        dv=-3*H*q-V1
    dh=(2*k*k*eta/a**2+dust*dm+rad*dr+phi_density)/H
    de=.5*(a*(4*rad/3)*theta/k**2+phi_momentum)
    if clock:
        df=w/q**2
        dw=-3*H*w+(3*dH-k**2/a**2)*q*q*f-q*q*dh/2
    else:
        df=w
        dw=-3*H*w-(k**2/a**2+V2)*f-q*dh/2
    return tuple(z/q for z in (1.,a*H,dv,de,-.5*dh,-4*theta/(3*a)-2*dh/3,k*k*dr/(4*a),df,dw))

def advance(y,c,v):
    return tuple(a+c*b for a,b in zip(y,v))

def solve(r,k,s,n,clock):
    # Same physical input at a common entrance, compare all nine outputs.
    start=-.2*s
    q=s*sqrt(2*(.6-.5*start**2))
    H=sqrt(1.1/3)
    f=.03
    w=-.05
    y=(0.,1.,.6 if clock else q,.07,.1,.2,-.01)
    y+= (f/q, q*w+(3*H*q+start)*f) if clock else (f,w)
    points=[start,-s*r,s*r,-start] if r else [start,-start]
    for l,u in zip(points,points[1:]):
        dx=(u-l)/n
        for j in range(n):
            x=l+j*dx
            A=rhs(x,y,r,k,s,clock)
            B=rhs(x+dx/2,advance(y,dx/2,A),r,k,s,clock)
            C=rhs(x+dx/2,advance(y,dx/2,B),r,k,s,clock)
            D=rhs(x+dx,advance(y,dx,C),r,k,s,clock)
            y=tuple(z+dx*(a+2*b+2*c+d)/6 for z,a,b,c,d in zip(y,A,B,C,D))
    if not clock:
        return y
    t,a,E,eta,dm,dr,theta,Q,W=y
    q=s*sqrt(2*(E-.5*start**2))
    H=sqrt((.35/a**3+.15/a**4+E)/3)
    return (t,a,q,eta,dm,dr,theta,q*Q,W/q+(-3*H*q+start)*Q)

def norm(a,b):
    return max(abs(x-y) for x,y in zip(a,b))

def test():
    worst=0.
    refinement=0.
    for k,s in [(0.35,-1),(1.,1),(4.,1)]:
        print("k=%.2f sign=%d, radius, full transfer difference, matter/radiation difference, ratio"%(k,s))
        ref=solve(0.,k,s,1024,True)
        prev=None
        for r in [.08,.04,.02,.01]:
            x=solve(r,k,s,1024,True)
            y=solve(r,k,s,1024,False)
            z=solve(r,k,s,512,True)
            worst=max(worst,norm(x,y))
            refinement=max(refinement,norm(x,z))
            a=norm(x,ref)
            b=norm(x[4:7],ref[4:7])
            ratio=prev/a if prev else 0
            print("%.3f %.6e %.6e %s"%(r,a,b,"%.4f"%ratio if prev else "-"))
            if r<=.02:
                assert 7.<ratio<9.
            prev=a
    assert worst<2e-9 and refinement<2e-9
    print("Direct / clock and coarse / fine discrepancies below 2e-9")

if __name__=="__main__":
    test()

# Optional numerical demonstration of compensation in three selected readings.
# Restore the direct potential after each call.
import numpy as np
base_potential=potential

def perturbed(x,r,coeff):
    V,d,dd=base_potential(x,r)
    width=.03
    for b,c in zip(coeff,(-.15,-.08,.12)):
        u=(x-c)/width
        if abs(u)<1:
            t=1-u*u
            V+=b*t**4
            d-=8*b*u*t**3/width
            dd-=8*b*(1-7*u*u)*t**2/width**2
    return V,d,dd

def experiment():
    global potential
    def readings(c,r=.02,n=128,transformed=True):
        global potential
        try:
            potential=lambda x,h:perturbed(x,h,c)
            t,a,q,eta,dm,dr,theta,f,w=solve(r,4.,1,n,transformed)
            return np.array([a,q,dm])
        finally:
            potential=base_potential
    def target(n):
        return readings(np.zeros(3),0.,3*n)
    c=np.zeros(3)
    ref=target(128)
    eps=1e-6
    J=np.column_stack([(readings(u)-readings(-u))/(2*eps) for u in eps*np.eye(3)])
    assert np.linalg.cond(J)<1e5
    first=max(abs(readings(c)-ref))
    for j in range(5):
        c-=np.linalg.solve(J,readings(c)-ref)
    # Compensations preserve monotonicity even with a conservative derivative bound.
    assert max(abs(c))*8/.03 < .05
    direct=max(abs(readings(c,n=2048,transformed=False)-target(2048)))
    improved=max(abs(readings(c,n=1024)-target(1024)))
    print("Three readings at the same exit: scale, field speed and matter amplitude")
    print("Before compensation %.5e"%first)
    print("Control coefficients",*(("%.5e"%u) for u in c))
    print("Residual in refined direct and clock calculations below 2e-9")
    assert first>1e-6 and max(direct,improved)<2e-9

if __name__=="__main__":
    experiment()
