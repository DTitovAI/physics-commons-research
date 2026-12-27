"""Exact first variations in two coordinates and a discrete adjointness test."""
from fractions import Fraction as Q
assert __debug__
def integral(power):
    # Integral sin(u)^3 cos(u)^power on [0,pi].
    return 0 if power%2 else Q(2,power+1)-Q(2,power+3)
# At fixed anomaly, the denominator contributes 2 cos^2 u and
# the phase contributes -(2 cos^2 u-1) after sin^3 u is factored out.
amplitude=2*integral(2)
phase=integral(0)-2*integral(2)
# At fixed theta, u=theta+e sin(theta)+O(e^2). The sine squared
# contributes 2 cos theta and the radial cube contributes 3 cos theta.
fixed_time=(2+3)*integral(2)
assert amplitude+phase==fixed_time==Q(4,3)
assert amplitude-phase!=fixed_time
print('Two Kepler first variations',amplitude+phase,fixed_time,'reversed phase rejected.')
# Discretize the two moment kernels on a symmetric velocity grid.
# Constants depending only on radius are suppressed, with a common
# quadrature weight in both moments and the scalar product.
v=[(Q(i,5),Q(2+abs(i),2),Q(1,1+i*i)) for i in range(-7,8)]
x=[w/(1+w*w) for w,ep,W in v]
y=[1/(1+ep) for w,ep,W in v]
def corr(z,sign):
    j=sum(w*t for (w,ep,W),t in zip(v,z))
    p=sum(w*w*t/ep for (w,ep,W),t in zip(v,z))
    return [W*(sign*w*w*j/ep-w*p) for w,ep,W in v]
def inner(z,t):
    return sum(a*b/W for (_,_,W),a,b in zip(v,z,t))
assert inner(corr(x,1),y)>0
assert inner(corr(x,1),y)+inner(x,corr(y,1))==0
assert inner(corr(x,-1),y)+inner(x,corr(y,-1))!=0
print('Weighted skew pairing verified. Reversed current sign rejected.')
