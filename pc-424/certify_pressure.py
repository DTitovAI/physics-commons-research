"""Rigorous crossover pressure by an exact angular integral and certified Gauss panels.

Dependencies: python-flint 0.9.0. The program uses positive real ball arithmetic
for the quadrature, derivative-free complex-disc bounds for its error, and an
analytic tail bound. All panel endpoints are exact dyadic numbers.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path

from flint import arb, ctx

ctx.prec = 180
ONE = arb(1)


def A(q):
    return arb(q.numerator) / q.denominator


def g(r):
    return ONE if r == 0 else -(-r).expm1()/r


def reduced_factor(r, t, gr):
    m = (1-t*t)/4
    h = r*m
    p = ((gr+h)**2+t*t).sqrt()
    s = (2*gr**2 + 2*gr*h + t*t + 2*gr*p).sqrt()
    return m*(s+gr)/(p*s*(p+s+gr))


def radial_bound(lo, hi):
    """Majorize |integrand| on the complex disc of radius twice the half-width."""
    mid = (A(lo)+A(hi))/2
    delta = A(hi-lo)
    gm = g(mid)
    # |g(z)-g(mid)| <= delta*integral_0^1 v exp(-(mid-delta)*v) dv.
    dg = delta*(delta-mid).max(0).exp()/2
    if mid > delta:
        dg = dg.min(delta/(mid-delta)**2)
    # The second term in the linear factor changes by at most delta*c^2*m.
    loss = dg/gm + (delta/mid).min(delta/(4*gm))
    if not loss < arb(3)/4:
        return None
    return (mid+delta)**3 * (delta-mid).exp()/(4*((1-loss)*gm)**2)


def fraction_bound(rlo, rhi, lo, hi):
    """Complex t-disc bound with r real anywhere in its radial panel."""
    tau = (A(lo)+A(hi))/2
    delta = A(hi-lo)
    gmin = g(A(rhi))
    m = (1-tau*tau)/4
    dm = delta*(2*tau+delta)/4
    # Reference factor g+r*c^2*m +/- i*c*tau has magnitude at least
    # g, r*c^2*m and c*tau. Apply each available bound separately.
    first = (A(rhi)*dm/gmin).min(dm/m).min(A(rhi)*dm/tau)
    second = (delta/gmin).min(delta/tau)
    if rlo > 0:
        second = second.min(delta/(2*(gmin*A(rlo)*m).sqrt()))
    loss = first+second
    if not loss < arb(3)/4:
        return None
    max_m = (1+(tau+delta)**2)/4
    return A(rhi)**3 * (-A(rlo)).exp() * max_m/((1-loss)*gmin)**2


def panels(lo, hi, bound):
    height = bound(lo,hi)
    if height is not None:
        yield lo,hi,height
        return
    mid = (hi+lo)/2
    yield from panels(lo,mid,bound)
    yield from panels(mid,hi,bound)


def enclose(order, cutoff):
    roots = [arb.legendre_p_root(order,i,weight=True) for i in range(order)]
    @lru_cache(maxsize=None)
    def nodes(lo,hi):
        center=(A(lo)+A(hi))/2
        half=A(hi-lo)/2
        return [(center+half*x,half*w) for x,w in roots]

    quad, truncation = arb(0),arb(0)
    rectangles = 0
    panel_counts = Counter()
    for rl,rh,mr in panels(Fraction(0),Fraction(cutoff),radial_bound):
        rnodes = [(r, w*r**3*(-r).exp(), g(r)) for r,w in nodes(rl,rh)]
        for tl,th,mt in panels(Fraction(0),Fraction(1),
                               lambda l,h: fraction_bound(rl,rh,l,h)):
            for t,wt in nodes(tl,th):
                quad += wt*sum(wr*reduced_factor(r,t,gr) for r,wr,gr in rnodes)
            area=A((rh-rl)*(th-tl))
            truncation += 4*area*(mr+mt)/4**order
            rectangles += 1
            panel_counts[(rl,rh)] += 1
    normalization=arb(15)*arb(5).zeta()/2
    normalized=quad/normalization
    error=truncation/normalization
    r=arb(cutoff)
    gamma=((-r).exp()*(r**5+5*r**4+20*r**3+60*r**2+120*r+120))
    tail=gamma/(120*arb(5).zeta()*(1-(-r).exp())**2)
    j=normalized + arb(0,error.upper()) + arb(0).union(tail)
    # h is exact in SI, and d=10^-7 m, v=1 m/s here.
    hbar=arb('6.62607015e-34')/(2*arb.pi())
    pressure=j*15*arb(5).zeta()*hbar/(64*arb.pi()**2*arb('1e-7')**4)
    return dict(order=order,radial_cutoff=cutoff,radial_panels=len(panel_counts),
                rectangles=rectangles,evaluations=rectangles*order**2,
                normalized_gauss_error_upper=str(error.upper()),
                normalized_tail_upper=str(tail.upper()),
                J=decimal_enclosure(j,21),pressure_Pa=decimal_enclosure(pressure,29))


def decimal_enclosure(x, digits):
    scale=10**digits
    low=int((x.lower()*scale).floor().unique_fmpz())
    high=int((x.upper()*scale).ceil().unique_fmpz())
    def decimal(v):
        integer, frac=divmod(v,scale)
        return f'{integer}.{frac:0{digits}d}'
    return [decimal(low),decimal(high)]


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--order',type=int,default=46)
    parser.add_argument('--cutoff',type=int,default=80)
    parser.add_argument('--save',type=Path)
    args=parser.parse_args()
    result=enclose(args.order,args.cutoff)
    output=json.dumps(result,indent=2)
    if args.save:
        args.save.write_text(output+'\n')
    print(output)
