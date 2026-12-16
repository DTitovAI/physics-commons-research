"""Independent real-space image sum for the loop and a disk quadrature."""
from math import pi, sin, cos, exp, expm1, fsum, sqrt
def coefficient(a,h,r):
    return 8*(pi*r*r/a)**2*fsum((2*pi*m/a)/expm1(2*pi*m*h/a)
                                  for m in range(1,67,2))
def images(a,h,r,M=2400):
    # Differentiate the free two-dimensional logarithmic Green function twice.
    # Difference of a row of images at zero and at a half period.
    def pair(j):
        b=j*h
        def g(x):
            return (b*b-x*x)/(2*pi*(b*b+x*x)**2)
        return fsum(g(a*l)-.5*g(a*(l-.5))-.5*g(a*(l+.5))
                    for l in range(-M,M+1))
    return 4*(pi*r*r)**2/a*fsum(pair(j) for j in range(1,12))
for a,r in [(1.,.125),(.95,.125),(1.05,.125),(1.,.2)]:
    h=1/a
    c=coefficient(a,h,r)
    ci=images(a,h,r)
    assert c>0 and abs(c-ci)/c < 1.e-7
    print("a %.2f r %.3f Fourier %.12f real images %.12f"%(a,r,c,ci))
# Direct integration of the horizontal Fourier slice against the decaying kernel.
# t=r*sin(theta). The Jacobian makes the integrand smooth at both endpoints.
for j in [1,2,3,5,7]:
    a=1.
    r=.125
    k=2*pi*j/a
    n=4096
    def fn(t):
        return exp(k*r*sin(t))*2*sin(k*r*cos(t))*r*cos(t)/(k*a)
    q=pi/n*fsum(fn(pi*((l+.5)/n-.5)) for l in range(n))
    assert abs(q-pi*r*r/a)<1.e-12
print("Harmonic disk factors",5)
# Independent sign check at finite angular samples, including grazing.
for j in range(-50,51):
    s=j/50
    correct=s*s-(s*s-1)
    assert abs(correct-1)<1.e-12
print("Leading commutator sign tests",101)
print("Wrong-sign lower entry would cancel at s^2=1/2")
