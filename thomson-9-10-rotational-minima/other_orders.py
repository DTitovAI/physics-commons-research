"""Exclude every competing rotational order >= 3 by outward integer intervals."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import isqrt

from three_rings import I, S, ceiling, energy_lower, num, radii, split, sqrt, square


@lru_cache(maxsize=None)
def within(m):
    if m == 3:
        return sqrt(3)
    if m == 4:
        return 1+2*sqrt(2)
    q = sqrt(5)
    return 5*(1/sqrt(2-2*((q-1)/4))+1/sqrt(2+2*((q+1)/4)))


@lru_cache(maxsize=None)
def cosines(m, staggered):
    if m == 3:
        return ((num(1)/2,2),(num(-1),1)) if staggered else ((num(1),1),(-num(1)/2,2))
    assert staggered
    if m == 4:
        return ((sqrt(2)/2,2),(-sqrt(2)/2,2))
    assert m==5
    return (((1+sqrt(5))/4,2),((1-sqrt(5))/4,2),(num(-1),1))


class WideInterval(Exception):
    """The present box touches an apparent singularity; subdivide."""


def locked(box, m, poles, derivatives):
    z = [I(lo,hi) for lo,hi in box]
    r = [sqrt(1-square(a)) for a in z]
    if min(a.l for a in r)<=0:
        raise WideInterval()
    k = within(m)
    E = num(0)
    gradient = [num(0) for _ in z]
    slopes = []
    for i in range(len(z)):
        E += k/r[i]
        if derivatives:
            gradient[i] += k*z[i]/(square(r[i])*r[i])
        if poles:
            d2 = 2-2*z[i]
            if d2.l<=0: raise WideInterval()
            E += m/sqrt(d2)
            if derivatives: gradient[i] += m/(d2*sqrt(d2))
    for i,j in combinations(range(len(z)),2):
        staggered = j-i==1
        rr = r[i]*r[j]
        slope = num(0)
        for c,multiplicity in cosines(m,staggered):
            d2 = 2-2*(z[i]*z[j]+c*rr)
            if d2.l<=0: raise WideInterval()
            inv = 1/sqrt(d2)
            E += m*multiplicity*inv
            if derivatives:
                fp = inv/d2
                gradient[i] += m*multiplicity*fp*(z[j]-c*z[i]*r[j]/r[i])
                gradient[j] += m*multiplicity*fp*(z[i]-c*z[j]*r[i]/r[j])
                if len(z)==3:
                    slope += multiplicity*(3*fp/d2*square(rr)*(1-square(c))-fp*rr*c)/3
        if derivatives and len(z)==3:
            slopes.append(slope if staggered else -slope)
    return E,gradient,slopes


def simple_lower(box,m,poles):
    result = 0
    for lo,_ in box:
        if poles:
            if lo==S: return 100*S
            result += m*isqrt(S**3//(2*(S-lo)))
    if m==3:
        return energy_lower(box)+result
    result += sum(within(m).l*S//radii(pair)[1] for pair in box)
    for a,b in combinations(box,2):
        dot_low = min(x*y for x in a for y in b)
        first,second = radii(a),radii(b)
        rr = I(first[0],first[1])*I(second[0],second[1])
        for c,mult in cosines(m,True):
            d2upper = 2*S*S-2*dot_low-2*S*(c*rr).l
            if d2upper<=0: return 100*S
            result += m*mult*isqrt(S**4//d2upper)
    return result


def lower(box,m,poles):
    E,grad,slopes = locked(box,m,poles,True)
    mid = [(a+b)//2 for a,b in box]
    E0,_,_ = locked(tuple((x,x) for x in mid),m,poles,False)
    correction = sum(max(abs(g.l),abs(g.h))*max(x-a,b-x)
                     for (a,b),x,g in zip(box,mid,grad))
    bound = max(E.l,E0.l-ceiling(correction,S))
    if slopes:
        a = max(0,slopes[0].l)
        b = max(0,slopes[2].l)
        c = max(0,slopes[1].h)
        harmonic = a*b//(a+b) if a+b else 0
        bound -= 2*max(0,c-harmonic)
    return bound


def exclude(n,m,threshold):
    rings,poles = divmod(n,m)
    assert poles in (0,1) and rings in (2,3)
    todo = [((-S,S),)*rings]
    order=coarse=fine=0
    while todo:
        box=todo.pop()
        if any(box[i][0]>box[j][1] for i,j in combinations(range(rings),2)):
            order+=1
            continue
        if simple_lower(box,m,poles)*10**6>threshold*S:
            coarse+=1
            continue
        try:
            if lower(box,m,poles)*10**6>threshold*S:
                fine+=1
                continue
        except WideInterval:
            pass
        todo.extend(split(box))
    print(f'N={n}, order {m}, E > {threshold}/1000000. '
          f'{order} ordering, {coarse} coarse-energy, {fine} refined-energy leaves.',flush=True)


def single_ring(n,m,threshold):
    # Alternating Taylor bounds for sin(x) on [0,pi/2], with 3.14 < pi < 22/7.
    weights=[]
    for k in range(1,m):
        t=Fraction(min(k,m-k),m)
        low,high=Fraction(314,100)*t,Fraction(22,7)*t
        sin_upper=high-low**3/6+high**5/120
        weights.append(1/(2*sin_upper))
    bound=Fraction(m,2)*sum(weights)
    poles=n-m
    if poles==1: bound+=Fraction(m,2)
    if poles==2: bound+=Fraction(1,2)+m*Fraction(1414213,1000000)
    assert poles in (0,1,2) and bound>Fraction(threshold,10**6)
    print(f'N={n}, order {m}, single-ring analytic lower bound > {int(1000*bound)}/1000.')


if __name__=='__main__':
    for n,orders,threshold in [(9,[4,7,8,9],25761599),(10,[3,5,8,9,10],32721370)]:
        for m in orders:
            if n//m==1:
                single_ring(n,m,threshold)
            else:
                exclude(n,m,threshold)
