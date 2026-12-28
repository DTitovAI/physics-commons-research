"""Re-evaluate the analytic bounds. Uses only Python's standard library."""
from math import exp,pi,sqrt,fsum,log,factorial
from fractions import Fraction as F
# Use rational upper bounds for exp(-1), pi and sqrt(2/pi).
q=F(46,125)
assert q*sum(F(1,factorial(j)) for j in range(9))>1
a=F(11,10)
sig=F(3,5)
lam=F(1,20)
h=F(1,1000)
# moments of a geometric law supported on 0,1,...
m=[F(1),q/(1-q),q*(1+q)/(1-q)**2,q*(1+4*q+q**2)/(1-q)**3]
def poly(u,v):
 return (1,u+v*m[1],u*u+2*u*v*m[1]+v*v*m[2],
         u**3+3*u*u*v*m[1]+3*u*v*v*m[2]+v**3*m[3])
_,z1,z2,z3=poly((2*a+lam/2)/sig,(a+lam/2)/sig)
D=(1+F(8,5)*z1+z2+F(4,15)*z3)/(1-q)
ell=F(22,7)*16/640
b=((2+8*D)*lam/640+a*ell)
gamma=1-(F(1,2)+2*b)
print('D upper, B upper, gamma lower (eta=2)',float(D),float(b),float(gamma))
assert D<128 and gamma>F(4,25)
# R+B <= Y + (j+2)B pre-pulse for Y thermal and j=floor(age)
mu0=F(21,20)
assert mu0**2>3*sig**2
def bound(A,nu=F(1,200)):
 assert A>=F(3,4)
 B=A+lam/2
 _,x,y,_=poly(2*B,B)
 m1=mu0+x
 m2=3*sig**2+2*mu0*x+y
 p=A*A/4
 eps=h*(A*(lam/2+2*A*ell*m2)+(1+nu)*(A*(m1+mu0)+p))
 e=h*(A*ell*m1+2*A*(1+nu))
 # At r=1, 2W <= 2 kappa D (K-Kperp), with Kperp >= sig**2.
 drain=2*lam/640*D*(sig**2/2+p+eps)
 print('A, uniform field drain cap from the current',float(A),float(drain))
 assert drain<F(1,100)<lam/4
 print('A, work error, excess K interval, W1 step defect',float(A),float(eps),
       float(p-eps-lam/4),float(p+eps),float(lam/2+e))
 return p-eps-lam/4,p+eps,e
assert bound(F(9,10))[1]<F(6,25)<bound(a)[0]
lo,hi,err=bound(F(1))
assert lo>F(23,100) and hi<F(258,1000)
# The next lines are floating-point diagnostics, not interval bounds.
xi=1.5
v0=exp(-.5*(float(sig)*xi)**2)
J=fsum((-xi*xi/4)**n/factorial(n)**2 for n in range(36))
chi=(1-exp(-1))*v0/(1-exp(-1)*J)
rad=(xi*float(lam/2+err)+2*exp(-1)*(1-exp(-.005)))/(1-exp(-1))
print('cos at 1.5 ideal, radius, range, injection',chi,rad,chi-rad,chi+rad,v0)
assert chi+rad<v0
for beta in (4,8):
 width=F(beta,beta-1)*F(3,4000)
 cost=F(beta,beta-1)/width
 print('beta, h, E[1/d], limiting positive cost', beta,float(width),float(cost),beta)
 assert cost==F(4000,3)
# Negative control. A missing factor of m in the sawtooth response is detectable.
for k in (1,3,8):
 n=8192
 from math import sin,cos
 num=fsum((.5-i/n)*(-sin(2*pi*k*i/n)) for i in range(1,n))/n
 print('mode, kernel sine integral, correct, incorrect unit-mode control',k,num,-1/(2*pi*k),-1/(2*pi))
 assert abs(num+1/(2*pi*k))<2e-7
 if k!=1:assert abs(num+1/(2*pi))>.09
print('OK')
