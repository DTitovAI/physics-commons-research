"""Small exact regressions for PC-626. No nonstandard libraries."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("enable assertions")

def kernel(x, n):
    return F(max(0, n-abs(x)), n)

def direct(l, n, h):
    # Independent count by incidence of each innovation in each output.
    left, right = {}, {}
    for i in range(l):
        for j in range(n):
            left[i+j] = left.get(i+j, 0)+1
            u = i+j+h*l
            right[u] = right.get(u, 0)+1
    return F(sum(v*right.get(i, 0) for i, v in left.items()), n*l*l)

def variance(l, n):
    return 1-F(l*l-1, 3*l*n)

def separations():
    tests = 0
    for l in [1, 2, 3, 4, 7, 11, 16, 31]:
        for n in (l, 6*l):
            a = direct(l, n, 0)
            assert a == variance(l, n)
            for h in (0, 1, 2, 3):
                assert direct(l, n, h) == sum(
                    kernel(h*l+i-j, n) for i in range(l) for j in range(l)
                )/(l*l)
        for d in range(1, 6):
            w = [variance(l, n)**d for n in (l, 6*l)]
            corr = [direct(l, n, 2)/variance(l, n) for n in (l, 6*l)]
            assert min(w) >= F(2, 3)**d
            assert corr[0] == 0 and corr[1] >= F(1, 2)**d
            # Extremal and intermediate possible output correlations.
            for x in (0, F(1, 8), F(1, 2), 1, corr[1]/2):
                gain_times_w = max(u*abs(y-x)/2 for u, y in zip(w, corr))
                assert gain_times_w >= F(1, 4*3**d)
                tests += 1
    return tests

def average(v, b):
    return tuple(sum(v[j:j+b], F(0))/b for j in range(0, len(v), b))

def dot(a, x):
    assert len(a) == len(x)
    return sum(i*j for i,j in zip(a,x))

def repeat(a, m):
    return tuple(F(v,m) for v in a for j in range(m))

def moment(law, a, k):
    return sum(p*dot(a,x)**k for p,x in law)

def coordinates(law, a):
    q = max(moment(law, a, 2),moment(law, tuple(abs(x) for x in a), 2))
    if not q:
        assert all(dot(a,x) == 0 for p,x in law)
        return (0,)*4
    # H(0) and the signed even derivatives with their signs removed.
    return tuple(q*moment(law,a,2*k)/q**k for k in range(4))

def compare(law):
    l = len(law[0][1])
    b = l//2
    blocks = [(p,average(x,b)) for p,x in law]
    w = moment(blocks,(1,0),2)
    assert w > 0
    cnt = 0
    for r in range(-5,6):
        for s in range(-5,6):
            if not (r or s):
                continue
            a = (F(r,abs(r)+abs(s)), F(s,abs(r)+abs(s)))
            direct_coords = tuple(z/w for z in coordinates(blocks,a))
            source = coordinates(law, repeat(a,b))
            assert direct_coords == tuple(z/w for z in source)
            cnt += 1
    return w,cnt

# Ising on a ring with weight 2 per agreeing edge. A second law has
# negative correlations and nondegenerate averages at every size.
def ring(length, aligned):
    items = [(2**sum((x[i-1] == x[i]) == aligned for i in range(length)),x)
             for x in product((-1,1),repeat=length)]
    z = sum(p for p,x in items)
    return [(F(p,z),x) for p,x in items]

def nested(law):
    # Direct block averages vs two successive stages and the scalar cocycle.
    once = [(p,average(v,2)) for p,v in law]
    twice = [(p,average(v,2)) for p,v in once]
    assert twice == [(p,average(v,4)) for p,v in law]
    first_w = moment(once,(1,0,0,0),2)
    second_w = moment(twice,(1,0),2)/first_w
    direct_w = moment(law, repeat((1,0),4),2)
    assert first_w*second_w == direct_w
    assert second_w != direct_w
    return direct_w

def main():
    print("Exact moving-average separations checked:",separations())
    count = 0
    for mode in (True,False):
        law = ring(8,mode)
        w = nested(law)
        print("Eight-spin ring, aligned =",mode,"W4 =",w)
        # Shorter ring for the full probe sweep.
        count += compare(ring(4,mode))[1]
    # Boundary test outside the forward domain, with a zero variance sum.
    v = (1,1,-1,-1)
    periodic = [(F(1,4),v[j:]+v[:j]) for j in range(4)]
    assert coordinates(periodic,(F(1,2),0,F(1,2),0)) == (0,)*4
    assert coordinates(periodic,(F(1,2),0,F(-1,2),0))[0] == 1
    print("Exact projected probe comparisons:",count)
    print("Zero-Q and signed probes: OK")

if __name__ == "__main__":
    main()
