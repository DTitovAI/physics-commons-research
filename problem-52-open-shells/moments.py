"""Exact Coulomb moments of real 1s, 2s, 2px, 2py, 2pz spin determinants.

Spatial orbitals are unnormalized, with a common factor 1/sqrt(pi).
An entry of a second moment is a rational linear combination of logarithms
of positive integers. In a log dictionary key 1 denotes the constant and
any prime key p denotes log(p).
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial, prod

cache = lru_cache(None)
ZERO_POWER = (0, 0, 0)
AXES = tuple(tuple(int(i == j) for j in range(3)) for i in range(3))
CONSTANT = ((ZERO_POWER, F(1)),)
ORBITAL_RATE = (F(1), F(1, 2), F(1, 2), F(1, 2), F(1, 2))
RADIAL = ((1,), (2, -1), (0, 1), (0, 1), (0, 1))


def add(target, source, scale=1):
    if scale:
        for key, value in source.items():
            target[key] = target.get(key, 0) + scale * value


def clean(values):
    return {key: value for key, value in values.items() if value}


def double_factorial(n):
    return prod(range(n, 0, -2))


@cache
def mean_angular(*factors):
    """Mean on the unit sphere of a product of Cartesian polynomials."""
    terms = {ZERO_POWER: F(1)}
    for factor in factors:
        new = defaultdict(F)
        for a, ca in terms.items():
            for b, cb in factor:
                new[tuple(x+y for x, y in zip(a, b))] += ca*cb
        terms = new
    return sum((c*F(prod(double_factorial(x-1) for x in power),
                    double_factorial(sum(power)+1))
                for power, c in terms.items() if all(x % 2 == 0 for x in power)), F(0))


@cache
def density(pair):
    """Return exponent, radial polynomial and irreducible angular pieces."""
    a, b = pair
    radial = defaultdict(F)
    for j, cj in enumerate(RADIAL[a]):
        for k, ck in enumerate(RADIAL[b]):
            radial[j+k] += F(cj*ck)
    axes = [i-2 for i in (a, b) if i >= 2]
    if not axes:
        harmonic = ((0, CONSTANT),)
    elif len(axes) == 1:
        harmonic = ((1, ((AXES[axes[0]], F(1)),)),)
    else:
        powers = tuple(axes.count(i) for i in range(3))
        if axes[0] == axes[1]:
            harmonic = ((0, ((ZERO_POWER, F(1, 3)),)),
                        (2, ((powers, F(1)), (ZERO_POWER, -F(1, 3)))))
        else:
            harmonic = ((2, ((powers, F(1)),)),)
    return ORBITAL_RATE[a]+ORBITAL_RATE[b], clean(radial), harmonic


@cache
def log_value(x):
    """Rational x>0 -> prime factorization of its logarithm."""
    x = F(x)
    assert x > 0
    answer = defaultdict(int)
    for number, sign in ((x.numerator, 1), (x.denominator, -1)):
        p = 2
        while p*p <= number:
            while number % p == 0:
                answer[p] += sign
                number //= p
            p += 1
        if number > 1:
            answer[number] += sign
    return clean(answer)


def upper_tail(degree, rate):
    return {j: F(factorial(degree), factorial(j))/rate**(degree+1-j)
            for j in range(degree+1)}


@cache
def potential(pair):
    rate, radial, harmonics = density(pair)
    result = []
    for ell, harmonic in harmonics:
        terms = defaultdict(F)
        for m, coefficient in radial.items():
            scale = F(4, 2*ell+1)*coefficient
            inner = upper_tail(m+2+ell, rate)
            terms[0, -ell-1] += scale*inner[0]
            for j, c in inner.items():
                terms[rate, j-ell-1] -= scale*c
            for j, c in upper_tail(m+1-ell, rate).items():
                terms[rate, j+ell] += scale*c
        result.append((harmonic, clean(terms)))
    return result


def radial_integral(terms):
    answer = defaultdict(F)
    pole = F(0)
    for (rate, power), c in clean(terms).items():
        assert rate > 0
        if power >= 0:
            answer[1] += c*factorial(power)/rate**(power+1)
        else:
            k = -power-1
            residue = c * (-rate)**k / factorial(k)
            pole += residue
            answer[1] += residue*sum((F(1, j) for j in range(1, k+1)), F(0))
            add(answer, log_value(rate), -residue)
    assert pole == 0, "The regularized radial integral has an uncancelled pole"
    return clean(answer)


@cache
def single_coulomb(p, q):
    if p > q:
        return single_coulomb(q, p)
    rate, radial, harmonics = density(p)
    terms = defaultdict(F)
    for _, h in harmonics:
        for hq, uq in potential(q):
            a = 4*mean_angular(h, hq)
            if not a:
                continue
            for m, c in radial.items():
                for (b, k), v in uq.items():
                    terms[rate+b, 2+m+k] += a*c*v
    value = radial_integral(terms)
    assert value.keys() <= {1}
    return value.get(1, F(0))


@cache
def shared_pair(p, q, s):
    """Integral of rho_p U_q U_s, with the shared electron at p."""
    if q > s:
        return shared_pair(p, s, q)
    rate, radial, harmonics = density(p)
    terms = defaultdict(F)
    for _, h in harmonics:
        for hq, uq in potential(q):
            for hs, us in potential(s):
                a = 4*mean_angular(h, hq, hs)
                if not a:
                    continue
                for m, c in radial.items():
                    for (b, k), v in uq.items():
                        for (d, j), w in us.items():
                            terms[rate+b+d, 2+m+k+j] += a*c*v*w
    return radial_integral(terms)


@cache
def fourier_coefficients(pair, ell):
    """Transform divided by (-i)^ell |k|^ell H_ell, powers of (u+rate^2)^-1."""
    rate, radial, _ = density(pair)
    result = defaultdict(F)
    for m, c in radial.items():
        terms = {(1, ell+2): F(8*2**ell*factorial(ell+1))}
        assert m >= ell
        for _ in range(m-ell):
            new = defaultdict(F)
            for (v, j), a in terms.items():
                if v:
                    new[v-1, j] -= v*a
                new[v+1, j+1] += 2*j*a
            terms = new
        for (v, j), a in terms.items():
            result[j] += c*a*rate**v
    return clean(result)


@cache
def rational_integral(ell, a, p, b, q):
    """Integral of u^ell / ((u+a)^p (u+b)^q), u from 0 to infinity."""
    fractions = defaultdict(F)
    if a == b:
        for i in range(ell+1):
            fractions[a, p+q-i] = comb(ell, i)*(-a)**(ell-i)
    else:
        for x, n, y, m in ((a, p, b, q), (b, q, a, p)):
            for s in range(n):
                for i in range(min(ell, s)+1):
                    j = s-i
                    fractions[x, n-s] += (comb(ell, i)*(-x)**(ell-i)
                                          *(-1)**j*comb(m+j-1, j)/(y-x)**(m+j))
    assert sum(c for (_, j), c in fractions.items() if j == 1) == 0
    result = defaultdict(F)
    for (x, j), c in fractions.items():
        if j == 1:
            add(result, log_value(x), -c)
        else:
            result[1] += c/((j-1)*x**(j-1))
    return clean(result)


@cache
def same_pair(p, q):
    """Integral of rho_p(x) rho_q(y) / |x-y|^2 in Fourier space."""
    if p > q:
        return same_pair(q, p)
    a, _, hp = density(p)
    b, _, hq = density(q)
    result = defaultdict(F)
    for ell, h in hp:
        for deg, h2 in hq:
            if ell != deg:
                continue
            angular = mean_angular(h, h2)/2
            if not angular:
                continue
            for j, c in fourier_coefficients(p, ell).items():
                for k, v in fourier_coefficients(q, ell).items():
                    add(result, rational_integral(ell, a*a, j, b*b, k), angular*c*v)
    return clean(result)


def overlap(pair):
    a, b = pair
    if a != b:
        return 0
    return 1 if a == 0 else 32


@cache
def graph_moments(rhos):
    """Expectation of W and W^2 against a product of transition densities."""
    n = len(rhos)
    if any(sum(p.count(axis) for p in rhos) % 2 for axis in (2, 3, 4)):
        return F(0), {}
    pairs = list(combinations(range(n), 2))
    remaining = lambda used: prod(overlap(rhos[i]) for i in range(n) if i not in used)
    first, second = F(0), defaultdict(F)
    for i, j in pairs:
        weight = remaining((i, j))
        if weight:
            first += weight*single_coulomb(rhos[i], rhos[j])
            add(second, same_pair(rhos[i], rhos[j]), weight)
    for pair1, pair2 in combinations(pairs, 2):
        used = set(pair1) | set(pair2)
        weight = 2*remaining(used)
        if not weight:
            continue
        shared = set(pair1) & set(pair2)
        if shared:
            i, = shared
            j, k = sorted(used-shared)
            add(second, shared_pair(rhos[i], rhos[j], rhos[k]), weight)
        else:
            second[1] += weight*single_coulomb(*(rhos[i] for i in pair1))*single_coulomb(
                *(rhos[i] for i in pair2))
    return first, clean(second)


@cache
def signed_permutations(n):
    return [(p, (-1)**sum(p[i] > p[j] for i, j in combinations(range(n), 2)))
            for p in permutations(range(n))]


def determinant_entry(bra, ket):
    """The same closed 1s core is present in the two normalized determinants."""
    assert len(bra) == len(ket) and bra[:2] == ket[:2] == (0, 1)
    n = len(bra)
    first, second = F(0), defaultdict(F)
    for perm, sign in signed_permutations(n):
        if any((a-ket[j]) % 2 for a, j in zip(bra, perm)):
            continue
        rhos = tuple(sorted(tuple(sorted((a//2, ket[j]//2))) for a, j in zip(bra, perm)))
        m, v = graph_moments(rhos)
        first += sign*m
        add(second, v, sign)
    norm = 32**(n-2)
    return first/norm, clean({k: c/norm for k, c in second.items()})


def basis(n):
    return [(0, 1)+v for v in combinations(range(2, 10), n-2)]


def signature(det):
    return (sum(i % 2 for i in det),) + tuple(sum(i//2 == axis for i in det) % 2
                                                for axis in (2, 3, 4))


@cache
def connected_moments(rhos):
    """Terms in W and W^2 that involve every supplied electron."""
    n = len(rhos)
    if n == 2:
        return single_coulomb(*rhos), same_pair(*rhos)
    second = defaultdict(F)
    if n == 3:
        for i in range(3):
            add(second, shared_pair(rhos[i], rhos[(i+1) % 3], rhos[(i+2) % 3]), 2)
    elif n == 4:
        for i in (1, 2, 3):
            others = [rhos[j] for j in (1, 2, 3) if j != i]
            second[1] += 2*single_coulomb(rhos[0], rhos[i])*single_coulomb(*others)
    else:
        raise ValueError("Only two-, three- and four-body terms occur")
    return F(0), clean(second)


@cache
def active_entry(bra, ket):
    if bra > ket:
        return active_entry(ket, bra)
    if signature(bra) != signature(ket):
        return F(0), {}
    first, second = F(0), defaultdict(F)
    for perm, sign in signed_permutations(len(bra)):
        if any((a-ket[j]) % 2 for a, j in zip(bra, perm)):
            continue
        rhos = tuple(sorted(tuple(sorted((a//2, ket[j]//2))) for a, j in zip(bra, perm)))
        w, square = connected_moments(rhos)
        first += sign*w
        add(second, square, sign)
    valence = sum(i >= 2 for i in bra)
    assert valence == sum(i >= 2 for i in ket)
    norm = 32**valence
    return first/norm, {k: c/norm for k, c in clean(second).items()}


def embedded_entry(bra, ket):
    """Slater determinant rule, with identical unacted-on spin orbitals."""
    if signature(bra) != signature(ket):
        return F(0), {}
    n = len(bra)
    shared = tuple(sorted(set(bra) & set(ket)))
    first, second = F(0), defaultdict(F)
    for k in range(2, min(n, 4)+1):
        for spectator in combinations(shared, n-k):
            a = tuple(i for i in bra if i not in spectator)
            b = tuple(i for i in ket if i not in spectator)
            sign = (-1)**sum(bra.index(i)+ket.index(i) for i in spectator)
            w, square = active_entry(a, b)
            first += sign*w
            add(second, square, sign)
    return first, clean(second)
