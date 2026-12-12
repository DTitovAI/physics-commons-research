"""Finite-mode and conditional moment controls. Standard library only."""
from fractions import Fraction as F
from math import sin,cos,exp,pi
if not __debug__:raise SystemExit('Enable assertions')
# resolvent of stationary circle Brownian motion:
# m_n(theta) solves (n - Sc^{-1}d^2)m_n=n sin(theta)m_{n-1}.
# A phase shift changes sine to cosine without changing the law.
for sc in (F(1,3),F(1),F(4)):
    x={0:F(1)}
    m=[]
    for n in range(1,7):
        x={k:F(n,2)*(x.get(k-1,0)+x.get(k+1,0))/(n+k*k/sc) for k in range(-n,n+1)}
        m.append(x[0])
    assert m[1]==sc/(2*(sc+1)) and m[0::2]==[0,0,0] and m[1]**2<m[3]<m[1]
    print('Sc',sc,'even moments',*m[1::2])
# At Sc=1, mu=1=t, second moment by Gaussian joint characteristic function
# E sin(P_r) sin(P_s)=[exp(-|r-s|)-cos(2a)exp(-|r-s|-4*(1-max(r,s)))]/2.
# The two triangle integrals must converge at the two extreme phases.
for alpha in [0.,pi/2]:
    vals=[]
    for n in [80,160,320,640]:
        v=0.
        for i in range(n):
            r=(i+.5)/n
            v+= (2*i+1)*.5*exp(-2*r)*(1-cos(2*alpha)*exp(-4*(1-r)))/n**2
        v-=exp(-2)*sin(alpha)**2
        vals.append(v)
    exact=(1-3*exp(-2))/4-cos(2*alpha)*(exp(-2)+exp(-4))/4-exp(-2)*sin(alpha)**2
    assert min(vals)>0 and abs(vals[-1]-exact)<1e-6
    print('phase %.5g variance %.9f'%(alpha,exact))
print('Checks passed. Convergence on a positive-volume set is a separate analytical assertion.')
