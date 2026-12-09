"""Uniform leakage bounds from Pauli occupation and particle-hole duality."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import factorial,isqrt

from hydrogen_shell import Shell,orbitals,raw_pair,norm,radial,multiply
from moments import upper_tail,radial_integral,rational_integral,add,clean
from verify import rounded,SCALE


def full_density(indices):
    # Factor 1/pi is kept outside all the following radial polynomials.
    rho=defaultdict(F)
    for n in indices:
        for l in range(n):
            rs=multiply(radial(n,l),radial(n,l))
            alpha=F(2,n)
            rnorm=sum(c*factorial(m+2)/alpha**(m+3) for m,c in rs.items())
            for m,c in rs.items():
                rho[alpha,m]+=F(2*l+1,2)*c/rnorm
    return clean(rho)


def radial_product(left,right):
    result=defaultdict(F)
    for (a,k),c in left.items():
        for (b,h),v in right.items():
            result[a+b,k+h]+=c*v
    return clean(result)


def gravity(rho):
    u=defaultdict(F)
    for (a,k),c in rho.items():
        inner=upper_tail(k+2,a)
        u[0,-1]+=4*c*inner[0]
        for j,v in inner.items():
            u[a,j-1]-=4*c*v
        for j,v in upper_tail(k+1,a).items():
            u[a,j]+=4*c*v
    return clean(u)


def radial_mean(f):
    v=radial_integral({(a,k+2):4*c for (a,k),c in f.items()})
    assert v.keys()<={1}
    return v[1]


def hartree_constants(ns):
    rho=full_density(ns)
    potential=gravity(rho)
    first=radial_mean(radial_product(rho,potential))
    second=radial_mean(radial_product(radial_product(rho,potential),potential))
    hats=defaultdict(F)
    for (a,k),c in rho.items():
        terms={(1,2):F(8)}
        for _ in range(k):
            new=defaultdict(F)
            for (p,d),v in terms.items():
                if p:
                    new[p-1,d]-=p*v
                new[p+1,d+1]+=2*d*v
            terms=new
        for (p,d),v in terms.items():
            hats[a,d]+=c*v*a**p
    v2={}
    for (a,p),c in hats.items():
        for (b,q),d in hats.items():
            add(v2,rational_integral(0,a*a,p,b*b,q),c*d/4)
    # The extra 1/2 accounts for unordered pairs.
    return radial_mean(rho),first,second,rounded(v2)+F(1,SCALE)


def fock_cross():
    core=orbitals(1)+orbitals(2)
    val=orbitals(3)
    all_orbs=core+val
    result=F(0)
    for a,i in product(core,val):
        if a[1:]!=i[1:]:
            continue
        t=sum(raw_pair(a,j,i,j)/norm(j) for j in all_orbs)
        result+=t*t/(norm(a)*norm(i))
    return result


def sqrt_above(x):
    den=10**6
    y=x*den**2
    return F(1+isqrt(y.numerator//y.denominator),den) if x else F(0)


def uniform_threshold(gaps):
    all_data=hartree_constants((1,2,3))
    hole_data=hartree_constants((3,))
    fc=fock_cross()
    assert all_data[0]==28 and hole_data[0]==18
    print("Full-space double-excitation norm squared <=",float(all_data[3]))
    print("Valence-hole double-excitation norm squared <=",float(hole_data[3]))
    print("Core-to-valence Fock Hilbert-Schmidt norm squared =",float(fc))

    def single(n,data,cap):
        dim,first,second,_=data
        return min(n*cap**2,second-first*first/(dim+n))

    def errors(j,z):
        holes=28-j
        s1=single(j,all_data,3)
        h1=(sqrt_above(single(holes,hole_data,1))+sqrt_above(fc))**2 if holes else 0
        ge,gh=F(7,288),F(5,72)
        cap=F(38,z)
        assert cap<ge
        return (s1/(ge-cap)+all_data[3]/(2*ge-cap)+h1/(gh-cap)
                +(hole_data[3]/(2*gh-cap) if holes>=2 else 0))

    # p_j <= p_full <38 by the pointwise bound for the pair density.
    # The entries below are per-sector sufficient thresholds, rounded upwards.
    targets=[]
    for n,c in zip(range(11,28),gaps):
        lo,hi=2000,10**7
        while hi-lo>1:
            z=(lo+hi)//2
            if c*z>errors(n-1,z)+errors(n+1,z):
                hi=z
            else:
                lo=z
        assert c*hi>errors(n-1,hi)+errors(n+1,hi)
        targets.append(hi)
    print("Guaranteed third-shell charges for N=11,...,27:",targets)
    return max(targets)
