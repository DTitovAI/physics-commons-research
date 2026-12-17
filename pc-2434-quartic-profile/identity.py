"""Two independent polynomial checks using only integer arithmetic."""
from math import comb
# Laurent polynomial dictionary for (2 cosh x) and (2 sinh x).
def coeff(m,n,k):
    # coefficient of exp(k x) in (2 cosh x)^m (2 sinh x)^n
    return sum(comb(m,i)*comb(n,j)*(-1)**j for i in range(m+1)
               for j in range(n+1) if m+n-2*(i+j)==k)
for k in range(-6,7):
    z=lambda j:coeff(6-j,j,k)
    # Compare the coefficients of 1,x,x^2 in 64 cosh^6 H.
    constant=-9*z(2)+24*z(4)-4*z(6)
    linear=6*(3*z(1)-z(3)-2*z(5))
    quadratic=-9*(z(0)+2*z(2)-3*z(4))
    assert constant=={0:212,2:-75,4:-42,6:11}.get(abs(k),0)
    assert linear=={2:48,4:120}.get(abs(k),0)*(1 if k>0 else -1)
    assert quadratic==(-144 if abs(k) in (2,4) else 0)
# Polynomial grid test of the relation to the numerator of e22
# in Hsiao & Maspero (1.6), y=tanh x, z=kappa of that paper.
# Separate degrees at most 2,4,2 in x,y,z, so this tensor grid suffices.
for x in (1,2,3):
    for y in range(5):
        for z in (0,1,2):
            f=(1+z)*y
            f1=(1+3*z)*y+(1+z)*x*(1-y*y)
            f2=6*z*y+2*(1+3*z)*x*(1-y*y)-2*(1+z)*x*x*y*(1-y*y)
            n=(-3*y**4*x*x+6*y**3*x+2*y*y*x*x-3*y*y-6*y*x+x*x)*(1+z)**2
            n+=(4*y*x-4*y**3*x)*(1+z)+4*y*y
            assert n==f1*f1-2*f*f2
print("Laurent identity and finite-depth dispersion comparison passed.")
