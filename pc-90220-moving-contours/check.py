"""Regression tests on regular contours with nonzero measurement error.
Python 3 and NumPy. These are fixed-time consistency checks, not solutions
on all of R. All arrays use physical component order x,z.
"""
import numpy as np
from numpy import sin, cos, pi, mean, sqrt, abs, max

n=96
grid=np.arange(n)*2*pi/n
x,s=np.meshgrid(grid,grid,indexing="ij")
freq=1j*np.fft.fftfreq(n)*n
def d(u,j):
    return np.fft.ifft(np.fft.fft(u,axis=j)*freq.reshape((-1,1) if j==0 else (1,-1)),axis=j).real

# Change of variables z=z(x,s). S(x,z)=s.
z=s+.19*sin(x)*cos(s)+.29*cos(s)+.06*sin(2*x)
jac=1-.19*sin(x)*sin(s)-.29*sin(s)
zx=.19*cos(x)*cos(s)+.12*cos(2*x)
assert jac.min()>.5
def dx(u):return d(u,0)-zx*d(u,1)/jac
def dz(u):return d(u,1)/jac
def grad(u):return np.array([dx(u),dz(u)])
def dot(u,v):return np.sum(u*v,axis=0)
def J(u):return np.array([-u[1],u[0]])
def adv(u,f):return dot(u,grad(f))
def div(u):return dx(u[0])+dz(u[1])
def curl(u):return dx(u[1])-dz(u[0])
def lap(u):return div(grad(u))
def bracket(u):return mean(jac*u,axis=0,keepdims=True)
def integral(u):return mean(jac*u)
def near(x,y,tol=2.e-8):
    err=max(abs(x-y))
    assert err<tol,(err,tol)
    return err
def norm(x):return sqrt(integral(dot(x,x)))

g=np.array([-zx/jac,1/jac])
b=J(g)
A=dot(g,g)
H=div(g)
M,P,C,D,E=map(bracket,(1,A,A*A,A*H,H*H))
q=d(P,1)/P
delta=D/C
V=E-D*D/C
cost=V*(M-P*P/C)/P**2-(q-delta)**2
assert cost.min()>-1.e-10
print("P derivative identity, maximum error %.3g"%near(d(P,1),bracket(H)))
print("covariance slack min %.7g, max absolute q %.7g"%(cost.min(),max(abs(q))))
nu,kappa,mu,beta,gamma=.3,.21,.07,1.1,1.4
r=1+kappa/nu
u1=J(grad(.5*sin(x+z)+.2*cos(2*x-z)))
u2=J(grad(.7*cos(z)+.13*cos(2*x+z)))
xi=.3*cos(2*x-z)+.1*sin(x)
pr=sin(3*x+z)
w=u1-u2
U=(u1+u2)/2
e=dot(w,g)
zeta=curl(w)
Y=bracket(dot(w,b))
f=Y/P
R=w-f*b
rho=dot(R,b)/A
near(dot(R,g),e)
near(bracket(dot(R,b)),0)
near(adv(b,rho)+div(e*g/A),0)
print("tangential split, physical L2 remainder %.8f"%norm(R))
St=kappa*H-dot(u1,g)
wt=np.array([nu*lap(w[i])-mu*w[i]-adv(U,w[i])-adv(w,U[i]) for i in (0,1)])-grad(pr)
wt[1]+=beta*xi
# Pressure is arbitrary in an instantaneous pairing with a solenoidal test.
cR=curl(R)
F=bracket(sum(R[i]*adv(b,U[i])-b[i]*adv(R,U[i]) for i in (0,1))+
          beta*xi*b[1]+e*zeta/2+nu*div(g*cR)-nu*r*H*cR)
h=1+.2*cos(s)
for eta in (np.ones_like(s),cos(s)+.31*sin(2*s),h*Y**3):
    ep=d(eta,1)
    test=eta*b
    dt_test=ep*St*b+eta*J(grad(St))
    left=integral(dot(wt+mu*w,test)+dot(w,dt_test))
    main=integral((d(f,1)*A+f*H)*(ep*A+r*eta*H))
    right=-nu*main+mean(eta*F)
    print("weak identity %.10g, direct vs projected error %.3g"%(left,near(left,right)))
missing=abs(mean(eta*bracket(e*zeta/2)))
assert missing>1.e-6
print("discrepancy if the moving-label defect is dropped %.7g"%missing)
m=3
tau=r*delta+d(h,1)/h
a=C/P
d0=delta-q
square=mean(h*Y**2*(a*m*(d(Y,1)+(m*d0+tau)*Y/(2*m))**2+
                          (r*V/P-a*(tau-m*d0)**2/(4*m))*Y**2))
print("completion error %.3g"%near(square,main))
assert abs(main)>1.e-4 and abs(mean(eta*F))>.001
shift=delta-q
wrong=mean(h*Y**2*(a*m*(d(Y,1)+(m*shift+tau)*Y/(2*m))**2+
                        (r*V/P-a*(tau+m*shift)**2/(4*m))*Y**2))
assert abs(wrong-main)>1.e-7
print("discrepancy on reversing shift in the discriminant %.7g"%abs(wrong-main))
print("PASS")
