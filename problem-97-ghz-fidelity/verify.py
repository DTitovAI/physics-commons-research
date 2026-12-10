"""Exact tagged Fock expansion and independent permanent checks. Python standard library."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import factorial, prod
from random import Random
import json

from optics import columns


def add_photon(state, mode, n):
    if mode >= 2*n:
        first = 2*n + 2*((mode-2*n)//2)
        if ((state >> (4*first)) & 255) != 0:
            return None
    return state + (1 << (4*mode))


def expand(inputs, n):
    polynomial = {0: 1}
    for column in inputs:
        following = defaultdict(int)
        for state, weight in polynomial.items():
            for mode, amplitude in column.items():
                out = add_photon(state, mode, n)
                if out is not None:
                    following[out] += weight*amplitude
        polynomial = {state: weight for state, weight in following.items() if weight}
    return polynomial


def fock(n, tagged):
    inputs = columns(n)
    polynomial = expand(inputs[1:] if tagged else inputs, n)
    options = inputs[0].items() if tagged else [(None, 1)]
    prob = 0
    coherent = defaultdict(int)
    for state, amplitude in polynomial.items():
        occupation = [(state >> (4*i)) & 15 for i in range(4*n)]
        normalization = prod(factorial(k) for k in occupation)
        for tag, factor in options:
            if tag is not None and add_photon(state, tag, n) is None:
                continue
            occ = occupation.copy()
            if tag is not None:
                occ[tag] += 1
            if sum(occ[2*n:]) != n:
                continue
            coeff = amplitude*factor
            prob += normalization*coeff**2
            for branch in (0, 1):
                if not all(occ[2*j + branch] == 1 for j in range(n)):
                    continue
                clicks = tuple(occ[2*n+2*j+1] for j in range(n))
                hidden = None if tag is None else (("Q", tag//2) if tag < 2*n else ("D", tag))
                sign = (-1)**((sum(clicks)+n)*branch)
                coherent[clicks, hidden] += sign*coeff
    denominator = 2**(5*n)
    return Q(prob, denominator), Q(sum(v*v for v in coherent.values()), 2*denominator)


def branch_vacuum(weights):
    coeff = [Q(1)]
    for w in weights:
        coeff = [a+b*w for a,b in zip(coeff+[0], [0]+coeff)]
    return sum((-1)**k*factorial(k)*u for k,u in enumerate(coeff))


def permanent_check(n, z):
    norm = sum(v*v for v in z)
    def entry(i,j):
        return int(i==j)-Q(z[i]*z[j],norm)
    def per(rows, cols):
        return sum(prod(entry(i,j) for i,j in zip(rows,perm)) for perm in permutations(cols))
    left, right = list(range(n)), list(range(n,2*n))
    x = [Q(i*i,norm) for i in z[:n]]
    y = [Q(i*i,norm) for i in z[n:]]
    px,py = branch_vacuum(x),branch_vacuum(y)
    assert px == per(left,left) and py == per(right,right)
    assert (1+sum(x))*px <= 1 and (1+sum(y))*py <= 1
    cross = per(left,right)
    assert cross == (-1)**n*Q(factorial(n)*prod(z),norm**n)
    vacuum = (px+py)/2 + cross
    assert vacuum <= Q(3,4)
    return vacuum


def main():
    evidence = {}
    for n in (2,3,4):
        matched, tagged = fock(n, False), fock(n, True)
        ideal = Q(2,4**n)
        assert matched == (ideal,ideal)
        assert tagged == (ideal*(n+3)/4, ideal*3/8)
        evidence[n] = {"matched_probability":str(matched[0]), "tagged_probability":str(tagged[0]),
                       "tagged_GHZ_weight":str(tagged[1]), "tagged_fidelity":str(tagged[1]/tagged[0])}
    rng = Random(975307)
    permanent_cases = 0
    for n,count in ((2,120),(3,100),(4,70),(5,20),(6,4)):
        sat = [1,1] + [0]*(2*n-2)
        assert permanent_check(n,sat)==Q(3,4)
        permanent_cases += 1
        for _ in range(count):
            z = [rng.randrange(-5,6) for _ in range(2*n)]
            if not any(z):
                z[0]=1
            permanent_check(n,z)
            permanent_cases += 1
    uniform_cases = 0
    for n in range(1,73):
        for a in map(lambda i:Q(i,16),range(17)):
            term = Q(1)
            total = term
            for j in range(1,n+1):
                term *= -a*Q(n-j+1,n)
                total += term
            assert total*(1+a)<=1
            uniform_cases += 1
    return {"exact_optical_controls":evidence, "direct_permanent_cases":permanent_cases,
            "equal_support_branch_cases":uniform_cases,
            "overlap_required_for_90_percent_at_n100":str(1-Q(4,9*100+16))}


if __name__ == "__main__":
    print(json.dumps(main(),indent=2))
