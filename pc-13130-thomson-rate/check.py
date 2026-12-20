"""Gaussian and finite kernel diagnostics using only the Python standard library."""
from math import pi, sqrt, exp, erfc, fsum, isclose, sin, cos, log, dist
from fractions import Fraction as Q
from random import Random

def main():
    step = sqrt(2/sqrt(3))
    lengths = [step*sqrt(i*i+i*j+j*j) for i in range(-12,13)
               for j in range(-12,13) if i or j]
    # The unit triangle and its reciprocal are isometric. Split at t=1/sqrt(pi).
    # The transforms of the short and long tails then coincide at s=1.
    z = -4+2*fsum(erfc(sqrt(pi)*r)/r for r in lengths)
    coeff = -z/(4*sqrt(pi))
    assert abs(coeff-0.5530512934)<6e-11
    print('Epstein Z(1) %.12f, unordered coefficient %.12f'%(z,coeff))
    # Independent integration of the continued Mellin integral in the t variable.
    def integrand(u):
        t = exp(u)
        if t <= 1:
            return (fsum(exp(-(r/t)**2) for r in lengths)-pi*t*t)/t
        return (pi*t*t*fsum(exp(-(pi*t*r)**2) for r in lengths)-1)/t
    h = 1/400
    num = 2/sqrt(pi)*h*fsum(integrand(j*h) for j in range(-12800,12801))
    assert abs(num-z)<5e-12
    print('Mellin quadrature %.12f, matching erfc evaluation'%num)
    # Integer-count Jensen test, and a control that incorrectly drops the mass factor.
    for a in (0.03,0.7,1,5,55):
        for n in range(1,41):
            def term(x):
                return x*exp(-a/x) if x else 0.
            assert term(n+1)+term(n-1) >= 2*term(n)-1e-13
    assert exp(-1/3)+exp(-1)<2*exp(-1/2)
    print('200 convexity tests pass, removing the count factor fails')
    # Check the area coordinate exactly to floating precision and trace cancellation.
    for u in (0.01,0.03,0.12,0.3):
        l = 1-u*u/4
        # Horizontal and vertical radial derivatives squared.
        assert isclose((sqrt(l)-u*u/(4*sqrt(l)))**2+u*u,1/l)
        mean = fsum((l*cos(j*pi/3)**2+sin(j*pi/3)**2/l)**(-0.5) for j in range(6))/6
        assert abs(mean-1)<u**4
    print('Equal area and sixfold trace cancellation: 4 radii')
    # Far signed-cell test. A centered six-point rule keeps both vanishing moments.
    def test(r,drift):
        cell=[(0.,0.,1.)]+[(0.4*cos(j*pi/3)+drift,0.4*sin(j*pi/3),-1/6) for j in range(6)]
        return fsum(m*n/dist((x,y),(r+u,v)) for x,y,m in cell for u,v,n in cell)
    r0,r1=6.,12.
    p=log(abs(test(r0,0)/test(r1,0)),2)
    p2=log(abs(test(r0,0.12)/test(r1,0.12)),2)
    assert 4.9<p<5.1 and 2.8<p2<3.2
    print('Sampled far-field powers %.3f (centered), %.3f (offset)'%(p,p2))
    # Test that the discrepancy kernel includes the diagonal 1.
    rng=Random(13130)
    for n in (4,15,100):
        L=sqrt(n/(4*pi))
        pts=[]
        for _ in range(n):
            z=2*rng.random()-1
            theta=2*pi*rng.random()
            pts.append((L*sqrt(1-z*z)*cos(theta),L*sqrt(1-z*z)*sin(theta),L*z))
        for t in (0.1,0.5,1.,3.,10.):
            j=pi*t*t*(1-exp(-4*L*L/(t*t)))
            p=fsum(exp(-(dist(x,y)/t)**2) for x in pts for y in pts if x!=y)/n
            assert 1+p-j>=-1e-11
    assert p-j<0
    assert Q(3,2)-Q(4,5)/2==Q(11,10)
    print('15 nonnegative discrepancy checks; deleting the diagonal fails')

if __name__=='__main__':
    main()
