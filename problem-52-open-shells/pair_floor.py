"""A positive pairwise lower comparison that persists in dissociation channels."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial

from channels import INTERNAL, count_outer, norm_factor, pair
from moments import density, mean_angular, signature, upper_tail

cache = lru_cache(None)


@cache
def triangle_integral(a, m, b, n):
    """Integral for 0<s<r of r^m s^n exp(-a r-b s)."""
    assert min(m,n) >= 0
    tail = upper_tail(n,b)
    result = tail[0]*factorial(m)/a**(m+1)
    return result-sum(c*factorial(m+j)/(a+b)**(m+j+1) for j,c in tail.items())


@cache
def distance(p,q):
    if p > q:
        return distance(q,p)
    a,ra,ha = density(p)
    b,rb,hb = density(q)
    result = F(0)
    for ell,h in ha:
        for deg,k in hb:
            if ell != deg:
                continue
            angular = F(16,2*ell+1)*mean_angular(h,k)
            if not angular:
                continue
            for u,v in ra.items():
                for w,y in rb.items():
                    for power,coef in ((ell,F(-1,2*ell-1)), (ell+2,F(1,2*ell+3))):
                        result += angular*v*y*coef*(triangle_integral(a,3+u-power,b,2+w+power)
                                                   +triangle_integral(b,3+w-power,a,2+u+power))
    return result


def raw_distance(bra,ket):
    a,b = bra
    i,j = ket
    val = F(0)
    if (a-i)%2 == 0 and (b-j)%2 == 0:
        val += distance(pair(a,i),pair(b,j))
    if (a-j)%2 == 0 and (b-i)%2 == 0:
        val -= distance(pair(a,j),pair(b,i))
    return val


def pair_tests(weights):
    """Exact matrix whose positivity certifies w >= the three chosen projectors."""
    groups = {}
    for ij in combinations(INTERNAL,2):
        groups.setdefault(signature(ij),[]).append(ij)
    for group in groups.values():
        group = [ij for ij in group if weights[count_outer(ij)]]
        if group:
            yield [[(norm_factor(count_outer(ij))/weights[count_outer(ij)] if ij==kl else 0)
                    -raw_distance(ij,kl) for kl in group] for ij in group]


def floor(n,h,x,weights):
    core = 2-h
    val = n-core-x
    return core*(core-1)//2*weights[0]+core*val*weights[1]+val*(val-1)//2*weights[2]


def sectors(n):
    for h in range(3):
        for x in range(n+1):
            val = n-(2-h)-x
            if 0 <= val <= 8 and (h or x):
                yield h,x


def excitation(h,x):
    return F(27*h+5*x,72)
