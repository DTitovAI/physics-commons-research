"""Finite diagnostics only. Run with Python 3.9+ and no optional libraries."""
from cmath import exp
from math import pi, cos, sin, sqrt

def require(ok):
    if not ok:
        raise ArithmeticError("diagnostic failed")

# Hermite recurrence, independently of the large-index expansions.
p = [pi**(-0.25)*exp(-pi*pi/2).real]
p.append(sqrt(2)*pi*p[0])
for j in range(1, 300020):
    p.append(sqrt(2/(j+1))*pi*p[-1] - sqrt(j/(j+1))*p[-2])
def deriv(j):
    return sqrt(2*j)*p[j-1]-pi*p[j]
def entry(j,k):
    return (deriv(j)*p[k]-p[j]*deriv(k))/(2*(j-k))
c0 = 2**(-0.25)/sqrt(pi)
for J in (1200,12000,120000,300000):
    theta = pi*sqrt(2*J-1)-(J-1)*pi/2
    high = max(abs(entry(J,J-l)-sin(l*pi/2)/(pi*l)) for l in range(-8,9) if l)
    low = max(abs((J+r+1)**.75*entry(J+r,k)-c0*cos(theta-r*pi/2)*p[k])
              for r in range(-5,6) for k in range(8))
    print("J=%d  max near error %.6f  max injection error %.6f"%(J,high,low))
require(high < .002 and low < .007)
require(abs(entry(J,J-1)+1/pi) > .60)

# Use a step control with coefficients on a grid in units pi/(2*120).
# Evaluate both ray phases by quadrature exactly on their constant pieces.
h=pi/2
dt=h/120
u=[.16*cos(7*(i+.5)*dt)+.033*(i%9-4) for i in range(275)]
def rays(t,theta):
    def along(sign):
        return dt*sum(u[i] for i in range(t,len(u))
                      if cos(2*(i+.5-t)*dt+sign*h)>0)
    return tuple(along(sign) for sign in (1,-1))
def det(a,b):
    return a[0]*b[1]-a[1]*b[0]
def col(flights,angle,j):
    def row(r):
        return (-1)**(j*r)*sum(exp(1j*(s*(angle-r*h)-x))
                                  for s,x in zip((1,-1),flights))/2
    return row(0)+1j*row(1),row(0)-1j*row(1)

for t in range(36,120):
    A=dt*sum(u[t:t+120])
    B=dt*sum(u[t+120:])
    for theta in (-A/4, .42, pi/4):
        l,r = rays(t,theta),rays(t+120,theta)
        require(max(abs(z) for z in (l[0]-B,l[1]-A,r[0],r[1]-B))<1.e-12)
        x,y=col(l,theta,0),col(r,theta,1)
        require(abs(det(x,y)-exp(-1j*B)*(exp(2j*theta)-exp(-2j*theta-1j*A)))<1.e-12)
        # Independently recover real even/odd vectors after scalar dephasing.
        def eo(z,phase):
            return exp(1j*phase)*(z[0]+z[1])/2,exp(1j*phase)*(z[0]-z[1])/(2j)
        e1=eo(x,(A+B)/2)
        e2=eo(y,B/2)
        require(max(abs(z.imag) for z in e1+e2)<1.e-12)
        require(abs(det(e1,e2)+sin(2*theta+A/2))<1.e-12)
        if theta==-A/4:
            require(abs(det(x,y))<1.e-12 and abs(det(x,(1j,-1j)))>1.8)
        if theta==pi/4:
            require(abs(det(x,y))>1.9 and abs(det(x,col(r,theta,0)))<.2)
x=col((0,0),pi/4,0)
y=col((0,0),pi/4,1)
require(abs(det([a+b for a,b in zip(x,y)],(1j,-1j)))>2.8)
print("84 centers, three angles, zero-shift test and wrong-fold negative control passed")

# y_j = w_j z_j. Check exact phase conventions in the packet rows.
for K in (1,4,37,192):
    s=.933
    e=[(-1)**q*exp(2j*(2*q+1)*s)/sqrt(2*K+1) for q in range(-K,K+1)]
    O=sum((-1)**q*exp(-2j*(2*q+1)*s)*z for q,z in zip(range(-K,K+1),e))/sqrt(2*K+1)
    require(abs(O-1)<1e-12)
for k in range(2,22):
    delta=2**(-k)
    cost=2**k*delta**1.5
    require(abs(cost-sqrt(delta))<1e-12)
print("packet normalization and squared mesh cost passed")
print("finite checks passed")
