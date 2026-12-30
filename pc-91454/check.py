"""Deterministic diagnostics of normalization, dispersion and scaling."""
from math import sqrt,pi,exp,lgamma,log,prod
import numpy as np
# Check the ordered-gap density against the original wavefunction.
def exponent(x,y):
    t=np.concatenate([x,y])
    return -(t.sum()+np.abs(t[:,None]-t[None,:]).sum()/2)/2
def count_distance(x,y):
    mesh=np.unique(np.r_[x,y])
    diff=np.searchsorted(x,mesh,side="right")-np.searchsorted(y,mesh,side="right")
    return np.sum(np.diff(mesh)*diff[:-1]**2)
for n in (3,7,16,25,31,64):
    j=np.arange(1,n+1,dtype=float)
    a=n/((j-.5)*(n+1-j))
    for seed in range(20):
        x=np.cumsum(a*(1+.7*np.cos(j+seed)))/(2*n)
        y=np.cumsum(a*(1+.7*np.sin(2*j+seed)))/(2*n)
        gap=np.diff(np.r_[0.,x])
        rate=(n+1-j)*(2*j-1)
        assert abs(exponent(x,x)+rate@gap)<1.e-10
        assert abs(exponent(x,y)-(exponent(x,x)+exponent(y,y))/2+
                   count_distance(2*n*x,2*n*y)/(4*n))<1.e-10
        assert np.allclose(a*rate,2*n)
    logtr=lgamma(2*n+1)/2+lgamma(n+1)-np.log(rate).sum()
    assert abs(logtr-(n*log(2)+lgamma(n+1)-lgamma(2*n+1)/2))<1.e-10
print("120 ordered chamber / overlap tests passed")

# Finite log-density derivatives via quadrature of the centered CF.
grid=np.linspace(0,50,2001)
pmax=1/sqrt(2*pi*exp(1))
for n in (10000,1000000,100000000):
    m=int(n**.4)
    cf=np.ones(grid.size,complex)
    for j in range(1,m+1):
        a=n/((j-.5)*(n+1-j))
        cf*=np.exp(-1j*a*grid)/(1-1j*a*grid)
    def density(x,r):
        v=(cf*np.exp(-1j*grid*x)*(-1j*grid)**r).real
        return (v.sum()-(v[0]+v[-1])/2)*.025/pi
    z=-1.27
    for _ in range(7):
        z-=density(z,1)/density(z,2)
    height=density(z,0)
    curvature=-density(z,2)/(2*height)
    assert abs(curvature-.25)<.02 and abs(height-pmax)<.01
    print("m, early peak, relative potential coefficient",m,
          format(height,".8f"),format(curvature,".8f"))

x,w=np.polynomial.legendre.leggauss(60)
p=(x+1)/2
v=p*(1-p)
norm=w@v/2
assert abs(norm-1/6)<1.e-13
A=np.column_stack([x**j for j in range(7)])
dv=np.column_stack([np.zeros_like(x)]+[2*j*x**(j-1) for j in range(1,7)])
mass=A.T@((w*v/2)[:,None]*A)
stiff=dv.T@((w*v*v/2)[:,None]*dv)
ev=np.sort(np.linalg.eigvals(np.linalg.solve(mass,stiff)).real)
assert max(abs(ev-np.arange(7)*(np.arange(7)+3)))<1.e-9
print("Projected inverse covariance",np.rint(ev).astype(int).tolist())

u=np.linspace(-70,70,5601)
def fourier(k):
    return (np.exp(-norm*u*u/4)*np.cos(k*u)).sum()*.025
assert abs(fourier(0)-sqrt(24*pi))<1.e-11
for k in (.02,.05,.1,.2):
    assert abs(fourier(k)/fourier(0)-exp(-6*k*k))<1.e-12
print("Translation curvature",round(1/norm,10))

# Evaluate both finite normalization products before taking the limit.
J=20000
r=[1/(j*(j+1)-1+sqrt(j*(j+1)*(j*(j+1)-2))) for j in range(2,J+1)]
D=4*sqrt(6*pi)/exp(1)*prod(1-y*y for y in r)
kappa=sqrt(24*pi)*prod(1-y for y in r)
D2=sqrt(2*pi)*(pmax*kappa)**2*sqrt(J/(J+2))
assert abs(D-D2)<5.e-11
print("D and scaled gap",format(D,".10f"),format(4*sqrt(3)*D,".10f"))
# Independent Hermite check in a fixed oscillator basis.
a=np.diag(np.sqrt(np.arange(1.,48)),1)
X=(a+a.T)/sqrt(2)
P=(a-a.T)/sqrt(2)
lev=np.linalg.eigvalsh(-6*(P@P)+.25*(X@X))[:2]
print("Truncated oscillator spacing",format(lev[1]-lev[0],".8f"))
assert abs(lev[1]-lev[0]-sqrt(6))<1.e-5
