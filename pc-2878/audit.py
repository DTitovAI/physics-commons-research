"""Independent checks against the unreduced Hamiltonian. Diagnostic, not an interval proof."""
import math as m
from fractions import Fraction as Q
from random import Random

def cross(a,b):
    return (a.conjugate()*b).imag
def dot(a,b):
    return (a.conjugate()*b).real

rng=Random(2878)
def test(k,u,r,theta,psi):
    # u is the cube root of the chosen primary mass
    a=16/k**3
    A=a*r
    q=m.sqrt(r)*m.cos(theta)+1j*m.sqrt(r)*m.sin(theta)
    Z=(1-u**3)*A*A
    x=8*u*r/k**2
    co,si=m.cos(2*theta),m.sin(2*theta)
    d=m.sqrt(1+2*x*co+x*x)
    f=(1/d-1+x*co)/x**2
    g=(co-(x+co)/d**3)/x
    fp=si*(1/d**3-1)/x
    U=1/r-1+a+A*A+2*Z*f
    if U<=0:return None
    X=m.cos(psi)*m.sqrt(U)
    s=m.sin(psi)*m.sqrt(U)
    y=A+s
    p=(X+1j*y)*q
    L=cross(q,p)
    h=1+2*L
    def H(z,w):
        # Undo the scaling. Use equation (5) in K, without f, g or their derivatives.
        mass=u**3
        z=z*m.sqrt(8*mass)/(u*k)
        w=w*m.sqrt(8*mass)
        E=u*u*(k*k/4-4/k)
        tide=(1-mass)*(1/abs(1+z*z)-1+(z*z).real)
        return (.5*abs(w)**2+2*E*abs(z)**2-4*mass
                -2*abs(z)**2*cross(z,w)-4*abs(z)**2*tide)/(8*mass)
    assert abs(H(q,p))<2e-12
    def deriv(z,w):
        def b(t):
            return H(q+z*t,p+w*t)
        t=0.00015
        return (b(-2*t)-8*b(-t)+8*b(t)-b(2*t))/(12*t)
    dq=deriv(0,1)+1j*deriv(0,1j)
    dp=-deriv(1,0)-1j*deriv(1j,0)
    D=dot(dq,p)-dot(dp,q)
    V=dot(dq,p)+dot(dp,q)
    diff=[D-(1-2*A*L-2*r*Z*g),V-(2*r*(U+A*s)-D),
          2*(cross(dq,p)+cross(q,dp))-4*r*Z*fp]
    for sig in (1,-1):
        w=p+sig*1j*q
        if abs(w)<.05:continue
        rate=sig*cross(w,dp+sig*1j*dq)/abs(w)**2
        theory=1-sig*A+sig*(2*Z*r*X*fp-(L+sig*r)*(a*h+2*Z*(f+g)))/abs(w)**2
        diff.append(rate-theory)
        if sig==1:
            diff.append(abs(w)**2/r*rate-((1+y)*D/r+(1-A*A)*s-(2*A+s)*U+X*2*Z*fp))
    return max(map(abs,diff))

for n in range(2,8):
    b=[Q(m.comb(2*i,i),4**i) for i in range(n+1)]
    assert sum(abs(2*i-n)*b[i]*b[n-i] for i in range(n+1))<=Q(3*n,4)
r=Q(21,40)
assert 2*r**3/(1-r/2)<Q(2,5)
assert r*Q(9,160)*(Q(200,97)-1/(1+r/4))<Q(1,25)
assert sum(Q(170 if i<60 else 145,6+i)/100 for i in range(5,80))>Q(349,100)
print("Binding constants, low angular modes and torque sum verified exactly.")
cnt=[0,0]
for _ in range(6500):
    r=rng.uniform(.06,1.74)
    # Deliberately include local phase points even outside the energy range.
    err=test(rng.uniform(4.01,6.2),rng.uniform(.05,.99),r,
             rng.random()*m.pi,rng.random()*m.tau)
    if err is None:continue
    assert err<1e-7, err
    cnt[int(r>=1.5)]+=1
assert min(cnt)>15
print("Unscaled Hamiltonian derivative comparisons passed in both radial ranges.")
