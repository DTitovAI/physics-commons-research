"""Exact arithmetic audit at roots of unity, including composite-length degeneracies."""
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import factorial
import json


def trimmed(a):
    while a and not a[-1]:
        a.pop()
    return a


def divide(a, b):
    a = trimmed(list(a))
    assert b[-1] == 1
    q = [0] * max(0, len(a)-len(b)+1)
    while len(a)>=len(b):
        shift = len(a)-len(b)
        value = q[shift] = a[-1]
        for i, v in enumerate(b):
            a[i+shift] -= value*v
        trimmed(a)
    return q, a


@cache
def cyclotomic(length):
    poly = [-1]+[0]*(length-1)+[1]
    for d in range(1,length):
        if length%d == 0:
            poly, rem = divide(poly,cyclotomic(d))
            assert not rem
    return poly


def square_cyclic(p):
    n = len(p)
    return [sum(x*p[(k-j)%n] for j,x in enumerate(p)) for k in range(n)]


def add(target, term):
    for i,x in enumerate(term):
        target[i] += x


def test(length):
    phi = cyclotomic(length)
    m = length//2
    classes = {}
    probability = [0]*length
    occupation_collision = [0]*length
    for occ in combinations(range(length),m):
        indicator = [int(i in occ) for i in range(length)]
        _, exponents = divide(indicator,phi)
        p = [1]+[0]*(length-1)
        for x,y in combinations(occ,2):
            delta = x-y
            p = [2*p[k]-p[(k-delta)%length]-p[(k+delta)%length] for k in range(length)]
        add(probability,p)
        add(occupation_collision,square_cyclic(p))
        key = tuple(exponents)
        if key not in classes:
            classes[key] = ([], [0]*length)
        states, group_poly = classes[key]
        states.append(occ)
        add(group_poly,p)
    assert divide(probability,phi)[1] == [length**m]
    collision = [0]*length
    for states, p in classes.values():
        add(collision,square_cyclic(p))
    grouped = divide(collision,phi)[1]
    ungrouped = divide(occupation_collision,phi)[1]
    assert len(grouped)==len(ungrouped)==1
    scale = length**(2*m)
    exact = Fraction(ungrouped[0],scale)
    assert exact == Fraction(factorial(2*m),factorial(m)*2**m*length**m)
    largest = max(len(states) for states,_ in classes.values())
    assert largest <= 2**(length+1-len(phi))
    assert exact <= Fraction(grouped[0],scale) <= largest*exact
    return dict(length=length, number_of_energies=len(classes), largest_degeneracy=largest,
                ipr_momentum_subsets=str(exact), ipr_distinct_energies=str(Fraction(grouped[0],scale)))


if __name__ == "__main__":
    print(json.dumps({"exact_root_of_unity_checks":[test(k) for k in (5,7,8,9,10,11,12,13)]},indent=2))
