"""Exact, finite stress tests of the two-completion argument. Python 3.9+."""
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Use normal assertions")


def tr(a):
    return [list(row) for row in zip(*a)]


def mul(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in tr(b)] for r in a]


def diag(d):
    return [[x if i == j else F(0) for j in range(len(d))]
            for i, x in enumerate(d)]


def det(a):
    if not a:
        return F(1)
    return sum((-1)**i * x * det([r[:i]+r[i+1:] for r in a[1:]])
               for i, x in enumerate(a[0]))


def congruent(a, d):
    return mul(mul(a, diag(d)), tr(a))


def restrict(a):
    return [r[1:] for r in a[1:]]


def inv2(a):
    return a[0][0]+a[1][1], det(a)


def reflector(v):
    return [[int(i == j)-F(2*x*y, sum(z*z for z in v))
             for j, y in enumerate(v)] for i, x in enumerate(v)]


def pair(c, s):
    return [[F(1), F(0), F(0)], [F(0), c, s], [F(0), s, c]]


def rotate(c, s):
    return [[F(1), F(0), F(0)], [F(0), c, s], [F(0), -s, c]]


def test(fermion):
    # First apply O to q and p. Slots (u,A,y) with auxiliary slots u,y.
    # Mix A,y by an active transformation. Hide u inside a change on u,y.
    I = diag([F(1)]*3)
    hide = reflector((2, 0, 1))
    if fermion:
        B, C = rotate(F(3, 5), F(4, 5)), rotate(F(3, 5), F(-4, 5))
        levels = (F(0), F(1, 4), F(1, 2))
    else:
        B, C = pair(F(5, 4), F(3, 4)), pair(F(5, 4), F(-3, 4))
        levels = (F(0), F(1), F(5))
    samples = equal = 0
    for O in [I, reflector((1,1,1)), reflector((1,2,3))]:
        assert mul(O, tr(O)) == I
        Q, P = mul(B, O), mul(C, O)
        if fermion:
            assert mul(Q, tr(Q)) == mul(P, tr(P)) == I
        else:
            assert mul(Q, tr(P)) == I
        X, Y = mul(hide, Q), mul(hide, P)
        assert X[1] == Q[1] and Y[1] == P[1]
        assert mul(hide, X) == Q and mul(hide, Y) == P
        # The two distinct auxiliary row planes intersect in exactly the u line.
        assert Q[0] == P[0] == O[0] and det([Q[0], Q[2], P[2]]) != 0
        for t in product(levels, repeat=3):
            K = congruent(O, t)
            K0 = restrict(K)
            trace, determinant = inv2(K0)
            poly = lambda x: x*x-trace*x+determinant
            a,b,c = sorted(t)
            assert poly(a) >= 0 and poly(b) <= 0 and poly(c) >= 0
            # Resolve multiplicities too via the characteristic polynomial.
            for z in [F(-2),F(0),F(7)]:
                assert poly(z) == sum(O[0][j]**2 * prod(z-t[i] for i in range(3)
                                      if i != j) for j in range(3))
            assert a+b+c-trace == K[0][0]
            assert (K[0][0] == 0) == (a == 0 and trace == b+c and determinant == b*c)
            if K[0][0] == 0:
                assert K[0] == [0,0,0]
                equal += 1
            D = [1+(-2 if fermion else 2)*x for x in t]
            passive = restrict(congruent(O, D))
            if fermion:
                # Gamma is block skew with upper-right block Q diag(D) P^T.
                block = restrict(mul(mul(Q, diag(D)), tr(P)))
                normal_sq = mul(block, tr(block))
            else:
                # Squared symplectic eigenvalues from the q and p blocks.
                normal_sq = mul(restrict(congruent(Q,D)), restrict(congruent(P,D)))
            assert inv2(normal_sq) == inv2(mul(passive,passive))
            samples += 1
    print("fermion" if fermion else "boson", "cases", samples, "equality", equal)


test(False)
test(True)
# A pure two-mode squeezed pair within AA'. Giving away its original
# auxiliary half creates entropy, so arbitrary mode transfer is invalid.
B,C = pair(F(5,4),F(3,4)), pair(F(5,4),F(-3,4))
Vq,Vp = mul(B,tr(B)),mul(C,tr(C))
assert mul(Vq,Vp) == diag([1,1,1]) and Vp[1][1] == Vq[1][1] == F(17,8)
print("wrong mode transfer: initial entropy 0, remaining thermal occupation", (Vp[1][1]-1)/2)
print("finite checks passed")
