"""Resolve ||Q W psi||^2 by free-shell occupations.

Spin-orbitals 0,1 are the 1s core. Indices 2 through 9 span the 2s/2p shell.
The one-electron complement consists of n>=3 bound shells and continuum.
All contracted expressions are exact rationals times at most one logarithm.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations

from moments import (add, clean, signature, single_coulomb, same_pair,
                     shared_pair)

cache = lru_cache(None)
INTERNAL = tuple(range(10))


def pair(a, b):
    return tuple(sorted((a//2,b//2)))


def count_outer(det):
    return sum(i >= 2 for i in det)


def norm_factor(k):
    return F(32)**k


def shuffle(det, spectator):
    # Move spectator to the front, preserving the relative order in each group.
    k = len(spectator)
    return (-1)**(sum(det.index(i) for i in spectator)-k*(k-1)//2)


@cache
def raw_w(a, b, i, j):
    v = F(0)
    if (a-i)%2 == 0 and (b-j)%2 == 0:
        v += single_coulomb(pair(a,i), pair(b,j))
    if (a-j)%2 == 0 and (b-i)%2 == 0:
        v -= single_coulomb(pair(a,j), pair(b,i))
    return v


@cache
def raw_square(a, b, i, j):
    v = {}
    if (a-i)%2 == 0 and (b-j)%2 == 0:
        add(v, same_pair(pair(a,i), pair(b,j)))
    if (a-j)%2 == 0 and (b-i)%2 == 0:
        add(v, same_pair(pair(a,j), pair(b,i)), -1)
    return clean(v)


@cache
def raw_contraction(a, i, j):
    # Contract internal spin-orbital a against w acting on determinant i,j.
    # Each key is (remaining spin-orbital, transition density for its potential).
    v = defaultdict(F)
    if (a-i)%2 == 0:
        v[j,pair(a,i)] += 1
    if (a-j)%2 == 0:
        v[i,pair(a,j)] -= 1
    return clean(v)


@cache
def inner_key(key1, key2):
    i,r1 = key1
    j,r2 = key2
    if (i-j)%2:
        return {}
    return shared_pair(pair(i,j), r1, r2)


def dot(v,w):
    result = {}
    for k,c in v.items():
        for l,t in w.items():
            add(result, inner_key(k,l), c*t)
    return clean(result)


@cache
def project_key(a, key):
    i,rho = key
    if (a-i)%2:
        return F(0)
    return single_coulomb(pair(a,i),rho)


def projection(v,a):
    return sum((c*project_key(a,k) for k,c in v.items()),F(0))


@cache
def both_external(ij, kl):
    """w projected to both external orbitals, for two active electrons."""
    if ij > kl:
        return both_external(kl,ij)
    if signature(ij) != signature(kl):
        return {}
    i,j = ij
    k,l = kl
    assert count_outer(ij) == count_outer(kl)
    norm = norm_factor(count_outer(ij))
    result = dict(raw_square(i,j,k,l))
    # (1-P_L) tensor (1-P_L) on the antisymmetric two-electron space.
    for a in INTERNAL:
        add(result, dot(raw_contraction(a,i,j),raw_contraction(a,k,l)),
            -1/norm_factor(count_outer((a,))))
    inside = F(0)
    for a,b in combinations(INTERNAL,2):
        inside += raw_w(a,b,i,j)*raw_w(a,b,k,l)/norm_factor(count_outer((a,b)))
    add(result,{1:inside})
    return clean({h:c/norm for h,c in result.items()})


@cache
def one_external_vector(jset, det):
    """The internal part is jset, and the exceptional orbital is placed last."""
    raw = {}
    for a in jset:
        spec = tuple(i for i in jset if i != a)
        if not set(spec) <= set(det):
            continue
        i,j = tuple(k for k in det if k not in spec)
        coeff = shuffle(jset,spec)*shuffle(det,spec)/norm_factor(count_outer((a,)))
        add(raw, raw_contraction(a,i,j), coeff)
    return clean(raw)


@cache
def one_external_projection(jset, det):
    v = one_external_vector(jset,det)
    return tuple(projection(v,i) for i in INTERNAL)


@cache
def internal_entry(out, det):
    """Normalized W_{out, det} times sqrt(32)^(outer(out)-outer(det))."""
    if signature(out) != signature(det):
        return F(0)
    n = len(det)
    value = F(0)
    for spec in combinations(sorted(set(det)&set(out)), n-2):
        a,b = (x for x in out if x not in spec)
        i,j = (x for x in det if x not in spec)
        value += (shuffle(out,spec)*shuffle(det,spec)*raw_w(a,b,i,j)
                  /norm_factor(count_outer((i,j))))
    return value


@cache
def candidates(det):
    n = len(det)
    inside = []
    single = []
    for jset in combinations(INTERNAL, n):
        if (0 in jset and 1 in jset) or len(set(jset)-set(det)) > 2:
            continue
        if internal_entry(jset,det):
            inside.append(jset)
    for jset in combinations(INTERNAL, n-1):
        if len(set(jset)-set(det)) <= 1 and one_external_vector(jset,det):
            single.append(jset)
    return frozenset(inside), frozenset(single)


def partition(bra,ket):
    """Matrices R[h,x] with h core holes, x orbitals outside the first ten."""
    assert count_outer(bra) == count_outer(ket)
    inside1,single1 = candidates(bra)
    inside2,single2 = candidates(ket)
    result = defaultdict(dict)
    for jset in inside1 & inside2:
        h = 2-sum(i < 2 for i in jset)
        product = internal_entry(jset,bra)*internal_entry(jset,ket)
        add(result[h,0], {1:product*norm_factor(count_outer(bra)-count_outer(jset))})
    for jset in single1 & single2:
        h = 2-sum(i < 2 for i in jset)
        v = one_external_vector(jset,bra)
        w = one_external_vector(jset,ket)
        full = dot(v,w)
        vproj = one_external_projection(jset,bra)
        wproj = one_external_projection(jset,ket)
        remove = sum(a*b/norm_factor(count_outer((i,))) for i,(a,b) in
                     enumerate(zip(vproj,wproj)))
        add(full,{1:-remove})
        add(result[h,1], full, 1/norm_factor(count_outer(bra)-count_outer(jset)))
    shared = sorted(set(bra)&set(ket))
    for jset in combinations(shared, len(bra)-2):
        h = 2-sum(i < 2 for i in jset)
        pair1 = tuple(i for i in bra if i not in jset)
        pair2 = tuple(i for i in ket if i not in jset)
        add(result[h,2], both_external(pair1,pair2), shuffle(bra,jset)*shuffle(ket,jset))
    return {key:clean(mat) for key,mat in result.items() if clean(mat)}
