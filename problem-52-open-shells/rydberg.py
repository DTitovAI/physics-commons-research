"""Resolve the single external electron into additional exact hydrogenic shells."""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from math import factorial

from channels import candidates, one_external_vector, count_outer, norm_factor
from moments import (RADIAL, ORBITAL_RATE, CONSTANT, AXES, mean_angular, potential,
                     radial_integral)
from hydrogen_shell import radial, multiply

cache=lru_cache(None)


def harmonic(*terms):
    return tuple((powers,F(c)) for powers,c in terms)


HARMONICS=(
    (CONSTANT,),
    tuple(((v,F(1)),) for v in AXES),
    (harmonic(((1,1,0),1)),harmonic(((1,0,1),1)),harmonic(((0,1,1),1)),
     harmonic(((2,0,0),1),((0,2,0),-1)),harmonic(((0,0,2),3),((0,0,0),-1))),
    (harmonic(((1,1,1),1)),harmonic(((2,0,1),1),((0,2,1),-1)),
     harmonic(((3,0,0),1),((1,2,0),-3)),harmonic(((2,1,0),3),((0,3,0),-1)),
     harmonic(((1,0,2),5),((1,0,0),-1)),harmonic(((0,1,2),5),((0,1,0),-1)),
     harmonic(((0,0,3),5),((0,0,1),-3)))
)


@cache
def external_norm(n,ell,h):
    rad=radial(n,ell)
    rate=F(2,n)
    return 4*mean_angular(h,h)*sum(c*factorial(2+k)/rate**(3+k)
                                  for k,c in multiply(rad,rad).items())


@cache
def one_key(n,ell,h,spin,key):
    particle,rho=key
    if particle%2 != spin:
        return F(0)
    i=particle//2
    oi=CONSTANT if i<2 else ((AXES[i-2],F(1)),)
    rate=ORBITAL_RATE[i]+F(1,n)
    rad=multiply(radial(n,ell),{j:F(c) for j,c in enumerate(RADIAL[i]) if c})
    terms=defaultdict(F)
    for hp,U in potential(rho):
        mult=4*mean_angular(h,oi,hp)
        if not mult:
            continue
        for j,c in rad.items():
            for (a,k),v in U.items():
                terms[rate+a,2+j+k] += mult*c*v
    ans=radial_integral(terms)
    assert ans.keys()<={1}
    return ans.get(1,F(0))


@cache
def projected(n,jset,det):
    v=one_external_vector(jset,det)
    result={}
    for ell in range(min(n,4)):
        for h in HARMONICS[ell]:
            for spin in (0,1):
                val=sum((c*one_key(n,ell,h,spin,k) for k,c in v.items()),F(0))
                if val:
                    result[ell,h,spin] = val
    return result


def one_shell(n,bra,ket):
    assert n>=3 and count_outer(bra)==count_outer(ket)
    total=defaultdict(F)
    for jset in candidates(bra)[1] & candidates(ket)[1]:
        a,b=projected(n,jset,bra),projected(n,jset,ket)
        g=norm_factor(count_outer(bra)-count_outer(jset))
        for key in a.keys() & b.keys():
            ell,h,_=key
            holes=2-sum(i<2 for i in jset)
            total[holes] += a[key]*b[key]/(g*external_norm(n,ell,h))
    return total


def single_gap(n,h):
    return F(3*h,8)+F(1,8)-F(1,2*n*n)
