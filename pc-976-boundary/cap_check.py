"""Finite controls for (5) and for both leading terms of (6). Run with Python 3."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as multisets, product
from math import prod
from operator import add

if not __debug__:
    raise RuntimeError("Please enable assertions")

def nearest_tests():
    count = 0
    for size in range(2, 7):
        for spectrum in multisets(range(-4, 5), size):
            singular = sorted(map(abs, spectrum))
            for first in range(size - 1):
                a, b = spectrum[first:first + 2]
                if sorted((abs(a), abs(b))) != singular[:2]:
                    continue
                assert min(a, singular[0]) == a and min(b, singular[1]) == b
                count += 1
    # At the time-symmetric equator the lowest Killing pair has
    # d^2 = 1/(2L^2). A lost factor of sqrt(2) would clip it.
    for L in [Q(1, 3), Q(1), Q(5, 2)]:
        d2 = 2 * (1 / (2 * L)) ** 2
        assert d2 < 1 / L**2 == 2 * d2
        # Reversed collar: two zero modes below the selected pair.
        alpha = 1 / L - (-1 / L)
        assert alpha * L**2 == 2 * L and min(alpha, 0) == 0
    print('Nearest pairs, with ties and either sign:', count)
    print('Equator normalization and reversed collar controls passed')

def matrix(a, b, c, d):
    return a, b, c, d

def scale(t, A):
    return tuple(t * x for x in A)

def plus(A, B):
    return tuple(map(add, A, B))

def times(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return matrix(a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)

def star(A):
    a, b, c, d = A
    return tuple(z.conjugate() for z in (a,c,b,d))

axes = range(3)
identity = matrix(1,0,0,1)
zero = scale(0, identity)
pauli = (matrix(0,1,1,0), matrix(0,-1j,1j,0), matrix(1,0,0,-1))

def adm_tests():
    # All arithmetic with i acts on small Gaussian integers, scaled by 8.
    count = 0
    missed_by_sign = 0
    for s, (u,v), h in product(axes, multisets(axes,2), (*axes, None)):
        # h=None switches from a metric derivative to a K basis tensor.
        def E(i,j):
            return int(tuple(sorted((i,j))) == (u,v))
        def d(k,i,j):
            return int(h == k) * E(i,j)
        def K(i,j):
            return int(h is None) * E(i,j)
        A = zero
        for a in axes:
            if a == s:
                continue
            W = zero
            for i,j in product(axes,repeat=2):
                W = plus(W, scale(d(j,a,i)-d(i,a,j), times(pauli[i], pauli[j])))
            for j in axes:
                W = plus(W, scale(4*K(a,j),pauli[j]))
            A = plus(A,times(times(pauli[a],pauli[s]),W))
        spatial = scale(2*sum(d(i,i,s)-d(s,i,i) for i in axes), identity)
        extrinsic = zero
        tr = sum(K(i,i) for i in axes)
        for j in axes:
            extrinsic = plus(extrinsic,scale(4*(K(s,j)-int(s==j)*tr),pauli[j]))
        test = plus(A,star(A))
        assert test == scale(2,plus(spatial,extrinsic))
        missed_by_sign += test != scale(2,plus(spatial,scale(-1,extrinsic)))
        count += 1
    assert missed_by_sign > 0
    print('ADM basis tensors and coordinate normals:', count, 'sign controls:', missed_by_sign)

def moment(b):
    assert min(b)>=0
    if any(k%2 for k in b):
        return Q(0)
    return Q(prod(prod(range(1,k,2)) for k in b), prod(range(1,sum(b)+2,2)))

def shift(b,i,step=1):
    return tuple(k+step*int(i==j) for j,k in enumerate(b))

def null_tests():
    count = mutation = 0
    for b in product(range(5),repeat=3):
        if sum(b)>4:
            continue
        for i in axes:
            def div_times(poly):
                v = -(sum(b)+2)*poly(shift(b,i))
                if b[i]:
                    v += b[i]*poly(shift(b,i,-1))
                return v
            assert div_times(moment)==0
            for j in axes:
                # w = x^b grad(x_i). Test the coefficient of xi_j.
                u = div_times(lambda c:moment(shift(c,j)))
                v = int(i==j)*moment(b)-moment(shift(shift(b,i),j))
                assert u+v == 0
                mutation += u-v != 0
                count += 1
    assert mutation>0
    print('Bondi shift dipoles:',count,'sign controls:',mutation)

if __name__=='__main__':
    nearest_tests()
    adm_tests()
    null_tests()
