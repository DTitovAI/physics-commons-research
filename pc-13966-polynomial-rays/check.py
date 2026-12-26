"""Exact finite checks. No packages required."""
from itertools import product
from fractions import Fraction as F

# Pairs of rational numbers for the explicit Gaussian family.
def gm(a,b):
    x,y = a
    u,v = b
    return (x*u-y*v,x*v+y*u)

def family(m):
    q,z = (m,m),(1-m,-m)
    x = m-2
    h = [2*x*x+6*x+5,2*x+2,1]
    rows = [(x,m),(3*x+3,m*(-2*x-1)),
            (-2*x**3-12*x*x-18*x-8,m*(2*x*x-2))]
    counts = []
    total = [F(m),F(m)]
    for L in (2,3,4):
        # Distinct counts by recurrence with a prescribed starting colour.
        same, diff = (1,0),(0,0)
        for _ in range(L):
            a,b = gm((m-2,m),diff)
            same,diff = gm((m-1,m),diff),(same[0]+a,same[1]+b)
        D = tuple((-1)**L*t for t in diff)
        assert D == rows[L-2]
        power = (1,0)
        for _ in range(L):
            power = gm(power,z)
        assert gm(q,D) == (power[0]-1,power[1])
        norm = sum(t*t for t in D)
        count = h[L-2]*norm
        assert count > 0
        counts.append(count)
        for i in range(2):
            total[i] += F(count*D[i]*(-1)**i,norm)
    assert total == [0,0]
    return counts

def graph_check():
    # Three colours on a prescribed core: 0 blocked, 1 and 2 markers.
    # Marker 1 gets a pair of blocked length-two paths.
    # Marker 2 gets one unblocked length-three path.
    for q in range(4,10):
        direct = 0
        for v,a,b,c,d in product(range(q),repeat=5):
            if v == 0 or a in (0,1,v) or b in (0,1,v):
                continue
            if c != v and c != d and d != 2:
                direct += 1
        B1 = q-3
        B2 = q*q-3*q+3
        predicted = (B1**2)*B2*(q-1+(1+F(1,B1))**2-1-F(1,B2))
        assert direct == predicted

# Exact field arithmetic for z^3-4z^2+3z-1. The polynomial has no
# rational root and two nonreal roots (discriminant -31).
def mul(a,b):
    c = [0]*5
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    for k in (4,3):
        c[k-1] += 4*c[k]
        c[k-2] -= 3*c[k]
        c[k-3] += c[k]
    return tuple(c[:3])

def det(cols):
    a,b,c = cols
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-c[(i+1)%3]*b[(i+2)%3]) for i in range(3))

def divide(p,den):
    cols = [mul(den,a) for a in [(1,0,0),(0,1,0),(0,0,1)]]
    return tuple(F(det(cols[:i]+[p]+cols[i+1:]),det(cols)) for i in range(3))

def amplifier():
    def f(x):
        return x**3-4*x*x+3*x-1
    lo,hi = F(3),F(4)
    assert f(lo)<0<f(hi)
    for _ in range(100):
        mid = (lo+hi)/2
        if f(mid)<0:
            lo = mid
        else:
            hi = mid
    # The product over the complex pair of (1-2z) is 8 f(1/2)/(1-2r)
    # where r is the real root. It is below one at m=2.
    assert 0 < 8*f(F(1,2))/(1-2*lo) < 1
    R = 9
    p = (-R,2,0)
    z = (1+R,-2,0)
    power = z
    for ell in range(1,100):
        power = mul(power,z)
        den = (power[0]-1,power[1],power[2])
        u = divide(p,den)
        assert mul(u,den) == p
        a,b,c = u
        low = a+min(b*lo,b*hi)+min(c*lo**2,c*hi**2)
        high = a+max(b*lo,b*hi)+max(c*lo**2,c*hi**2)
        trace = 3*a+4*b+10*c
        if -1 < low <= high < 0 and trace-high > 0:
            assert b or c
            return R,ell
    raise AssertionError('No amplifier found')


def patch():
    # G(m)=[m-2,1,-1]. The tail kernel loses a component at 2.
    # Force positivity at 2 with the local relation (1,3-m,1).
    def action(m,x):
        return (m-2)*x[0] + x[1] - x[2]
    for m in range(2,25):
        tail = (m-2,1,1+(m-2)**2)
        local = (1,3-m,1)
        assert action(m,tail) == action(m,local) == 0
        combined = [m*(m-2)**2*t+b for t,b in zip(tail,local)]
        assert action(m,combined) == 0 and min(combined)>0
        if m == 2:
            assert min(tail) == 0
        if m >= 4:
            assert min(local) < 0

def signed():
    # Power basis check of the signed step for formal monic polynomials.
    from math import comb
    for d in range(2,9):
        for R in (0,9):
            for m in (2,5,17):
                f = [1]+[(-1)**j*(j+1) for j in range(1,d+1)]
                c = [sum(f[j]*m**j*comb(d-j,i-j)*2**(i-j)
                         for j in range(i+1)) for i in range(d+1)]
                # target R-2-Y, expressed first in inverse powers of Y.
                inv = [0]+[-(R-2+c[1])*c[j]+(c[j+1] if j<d else 0)
                            for j in range(1,d+1)]
                bundles = [0]*(d+1)
                for j in range(d,0,-1):
                    bundles[j] = inv[j]
                    for i in range(1,j+1):
                        inv[i] -= bundles[j]*comb(j,i)
                assert not any(inv)
                for Y in range(1,d+4):
                    poly = sum(f[j]*m**j*(Y+2)**(d-j) for j in range(d+1))
                    val = sum(bundles[j]*((Y+1)**j-Y**j)*Y**(d-j)
                              for j in range(1,d+1))
                    assert val-(R-2-Y)*Y**d == (Y-(R-2+c[1]))*poly

if __name__ == '__main__':
    assert __debug__
    signed()
    patch()
    print('PASS signed polynomial lift d=2..8 and kernel patch with exceptional m=2')
    graph_check()
    print("PASS core fixed, mixed palettes and repeated paths, direct counts for q=4..9")
    assert family(2) == [20,26,80]
    for m in [*range(2,129),10**10,10**30]:
        family(m)
    print("PASS explicit ray, m=2..128, 10^10 and 10^30, counts at two:",family(2))
    R,ell = amplifier()
    print("PASS mixed cubic at m=2, blocked amplification certified by trace and rational isolation, R =",R,"ell =",ell)
