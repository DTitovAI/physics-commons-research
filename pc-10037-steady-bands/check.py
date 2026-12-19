"""Exact checks for local singularity orders and two finite rank arguments."""
import sympy as s
r,delta=s.symbols('r delta', positive=True)
p=s.Rational(3,2)
beta=s.Rational(3,4)
assert s.Rational(1,2)+1/p>1
assert s.integrate(r**(1-p),(r,0,s.sqrt(delta)))==2*delta**s.Rational(1,4)
assert s.integrate(r*(r**(2*(beta-1)))**3,(r,0,1))==2
print("p=3/2: center residual exponent",s.Rational(1,2)+1/p,
      "and integral of r^(1-p) to sqrt(delta) =",2*delta**s.Rational(1,4))
print("beta=3/4: radial integral of the cubed singular coefficient on (0,1) = 2.")
# Concrete radial jet. The derivative of vorticity tends to zero but its
# derivative with respect to the stream value is unbounded at the center.
psi=1-r**2+s.Rational(1,10)*r**s.Rational(7,2)
omega=psi.diff(r,2)+psi.diff(r)/r
slope=omega.diff(r)/psi.diff(r)
assert s.simplify(omega+4-s.Rational(49,40)*r**s.Rational(3,2))==0
assert s.limit(omega.diff(r),r,0,dir='+')==0
assert s.limit(s.sqrt(r)*slope,r,0,dir='+')==-s.Rational(147,160)
print("Radial test: omega' tends to 0, sqrt(r)*domega/dpsi tends to -147/160.")
# Test the cutoff error on the entire interpolation annulus 3 <= d/delta <= 5.
# A polynomial C1 cutoff is enough for this order check.
t=s.symbols("t",positive=True)
q=(t-3)/2
chi=3*q**2-2*q**3
assert [chi.subs(t,3),chi.subs(t,5),chi.diff(t).subs(t,3),chi.diff(t).subs(t,5)]==[0,1,0,0]
for b in [beta,s.Rational(5,4)]:
    diff=(chi-1)*(t*delta)**b
    assert s.simplify((diff.diff(t)/delta)/delta**(b-1)-((chi-1)*t**b).diff(t))==0
    assert (b-1+s.Rational(1,2) if b==beta else b-1)>0
print("Center and regular cutoff derivative errors have positive power 1/4 after the spatial factor.")
a,c=s.symbols('a c',positive=True)
assert s.Matrix([[a,c],[a,0]]).det()==-a*c
for m in [3,4]:
    nodes=[s.Rational(k,m+1) for k in range(1,m+1)]
    exponents=range(5-m,5)
    mat=s.Matrix([[s0**j for j in exponents] for s0 in nodes])
    assert mat.det()!=0
    print("Moment/power test",m,"determinant",mat.det())
print("Resonance columns have determinant -A*C for A=int(phi^2)>0, C=int(phi)>0.")
