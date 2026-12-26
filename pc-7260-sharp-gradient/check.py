"""Exact finite controls for PC-7260. Python standard library only."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random

rng = Random(7260)
n = 4


def dot(x, y):
    return sum(v*y.get(k, 0) for k,v in x.items())


def lower(state, terms):
    out = {}
    for m,v in state.items():
        for i,c in terms:
            bit = 1 << i
            if m & bit:
                sign = (-1)**bin(m & (bit-1)).count("1")
                out[m^bit] = out.get(m^bit, 0) + sign*c*v
    return out


def norm2(x):
    return dot(x,x)


def state(k):
    amps = {sum(1<<i for i in a): rng.randrange(-4,5)
            for a in combinations(range(n), k)}
    if not norm2(amps):
        amps[next(iter(amps))] = 1
    return amps


def port(state, p, q):
    # In the full product space the second term includes first-port parity.
    z = norm2(state)
    rows = [[(i,p),(n+i,q)] for i in range(n)]
    singles = [lower(state, row) for row in rows]
    g = [[F(dot(x,y),z) for y in singles] for x in singles]
    V = sum(v[i][j]*F(norm2(lower(singles[i],rows[j])),z)
            for i,j in combinations(range(n),2))
    D = sum(v[i][j]*g[i][i]*g[j][j]/2 for i,j in product(range(n),repeat=2))
    return g,V-D


# A positive definite Toeplitz kernel, including the Hartree diagonal.
v = [[F(1,2**abs(i-j)) for j in range(n)] for i in range(n)]


def test_mix():
    total = changed = 0
    worst = 0
    for k,l in product(range(n+1),repeat=2):
        a,b = state(k),state(l)
        u = {i+(j<<n): x*y for i,x in a.items() for j,y in b.items()}
        A,I = port(u,1,0)
        B,J = port(u,0,1)
        X = sum(v[i][j]*A[i][j]*B[j][i] for i,j in product(range(n),repeat=2))
        assert X >= 0
        for p,q in [(F(1),F(0)),(F(3,5),F(4,5)),(F(12,13),F(-5,13)),(F(0),F(1))]:
            assert p*p+q*q==1
            C,K = port(u,p,q)
            assert all(C[i][j]==p*p*A[i][j]+q*q*B[i][j]
                       for i,j in product(range(n),repeat=2))
            positive = p*p*q*q*X
            same = p**4*I+q**4*J
            assert K == same-positive
            changed += (K != same+positive)
            worst = max(worst,abs(K-(same+positive)))
            total += 1
    assert changed>0
    print("exact two-port identities",total,"wrong-sign failures",changed,"largest error",worst)


def test_geometry():
    # R is the distance to the third closest atom, a discrete 1-Lipschitz radius.
    # Open balls of smaller radius have mass at most two units.
    atoms = [-23,-19,-9,-6,-5,7,8,10,16,17,18,21,29]
    radius = lambda x: sorted(abs(x-y) for y in atoms)[2]
    cases = 0
    for x in range(-48,49):
        r = radius(x)
        near = []
        for y in atoms:
            s = radius(y)
            assert abs(r-s)<=abs(x-y)
            if 4*abs(x-y) <= r+s:
                assert 3*abs(x-y)<=2*r and abs(x-y)<r
                near.append(y)
            cases += 1
        assert len(near)<3
    print("support tests",cases)


def test_gradient():
    # One coordinate with signed derivatives u', v' of u=sqrt(a), v=sqrt(b).
    count = 0
    for u,v0,du,dv in product(range(4),range(4),range(-2,3),range(-2,3)):
        if not (u or v0) or (not u and du) or (not v0 and dv):
            continue
        for t,s in [(F(1,4),F(1,2)),(F(1,3),F(1)),(F(1),F(1))]:
            def g(x):
                return (v0*dv+x*u*du)**2/(v0**2+x*u*u)
            gap = g(t)+(s-t)*du**2-g(s)
            assert gap == (s-t)*(v0*v0*du-u*v0*dv)**2/((v0*v0+t*u*u)*(v0*v0+s*u*u))
            assert gap>=0
            count+=1
    print("gradient differences",count)
    for a in [F(1,9),F(1,2),F(1),F(2)]:
        b0 = 2*a/3
        for b in [F(0),b0/2,b0*F(99,100)]:
            d = (3*b/2+a)/2
            assert a-d>0 and 2*d/3-b>0
        assert 2*a/3-b0==0
    print("power obstructions and boundary cases passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    test_mix()
    test_geometry()
    test_gradient()
    print("Finite checks passed. Analytic estimates require the written argument.")
