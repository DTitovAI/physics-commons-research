"""Independent finite diagnostics, standard library only."""
import cmath
from fractions import Fraction as F
from math import pi, sin, cos, sqrt
from random import Random

if not __debug__:
    raise SystemExit("Run with assertions enabled")

def inner(p, q):
    return sum(F(2*x*y, i+j+1) for i,x in enumerate(p)
               for j,y in enumerate(q) if (i+j)%2 == 0)

def derivative(p):
    return [i*x for i,x in enumerate(p) if i]

def exact_cases():
    rng = Random(2483)
    counts = [0,0]
    for parity in (0,1):
        for _ in range(120):
            # Multiply by (1-s^2)^2. Enforce zero mean in the even subspace.
            h = [F(0)]*17
            for n in range(parity+2,13,2):
                b = rng.randint(-24,24)
                for k,w in ((0,1),(2,-2),(4,1)):
                    h[n+k] += b*w
            if not parity:
                c = inner(h,[1])/inner([1,0,-2,0,1],[1])
                for k,w in ((0,1),(2,-2),(4,1)):
                    h[k] -= c*w
            d = derivative(h)
            dd = derivative(d)
            assert inner(h,[1]) == 0 and sum(h) == sum(d) == 0
            N,P,Q = inner(h,h),inner(d,d),inner(dd,dd)
            assert N > 0 and inner(dd,h) == -P
            assert Q*N-P*P > F(22,7)**4*N*N
            counts[parity] += 1
    print("Exact clamped polynomial variance tests, even and odd:",counts)

def radial(n):
    # For radial forcing f(r)/r use the outgoing half-line Green kernel,
    # sin(k min(r,s))*exp(i k max(r,s))/k. Integrate by separate prefix sums.
    k = 1.5*pi
    m = 2*pi*pi
    grid = [(i+0.5)/n for i in range(n)]
    f = [m*sin(pi*r/2) for r in grid]
    right = sum(cmath.exp(1j*k*r)*v for r,v in zip(grid,f))
    left = 0.
    err = norm = defect = total = far = 0.
    newton = sum(f)
    inside = bounderr = 0.
    for r,v in zip(grid,f):
        a,b = sin(k*r),cmath.exp(1j*k*r)
        right -= b*v
        left += a*v
        u = -(b*left+a*right)/(n*k)
        exact = sin(pi*r/2)+sin(3*pi*r/2)
        err = max(err, abs(u-exact))
        far += a*v/n
        norm += v*v/n
        total += v*u.real/n
        if r > 0.75:
            defect += v*(u.real-v/m)/n
        newton -= v
        inside += r*v
        bounderr = max(bounderr, abs((inside+r*newton)/n-4*v/(pi*pi)))
    annulus = m*(-sin(3*pi/4)/(2*pi)+sin(3*pi/2)/(4*pi))
    assert err < 3/n**2 and bounderr < 3/n**2
    assert abs(far)<1e-11 and abs(total/norm-1/m)<1/n**2
    assert abs(defect-annulus)<30/n**2 and defect < -3
    print("N=%d  max error %.3g  far %.3g  quotient %.10f  outer signed integral %.9f"
          %(n,err,abs(far),total/norm,defect))

def slopes():
    # Search an independent grid of 12 successive Robin branches at fixed D.
    # For D<1 the first positive branch lies in (0,pi).
    def root(j,D):
        l,r=j*pi,(j+1)*pi
        for _ in range(70):
            x=(l+r)/2
            if x*cos(x)/sin(x) > D:
                l=x
            else:
                r=x
        return (l+r)/2
    best = (1e30,0,0)
    for i in range(-200,201):
        D=i/20
        j0=0 if D<1 else 1
        vals=[root(j,D) for j in range(j0,j0+12)]
        for j,(a,b) in enumerate(zip(vals,vals[1:])):
            best = min(best,((b*b-a*a)/2,D,j+j0))
    assert abs(best[0]-pi*pi)<1e-11 and best[1:]==(0,0)
    print("Robin grid minimum b=%.11f at D=%.2f, first index %d"%best)

exact_cases()
slopes()
for n in (256,1024,8192):
    radial(n)
print("Finite diagnostics only. No inference of an optimal trapping threshold.")
