"""Cross-check all four-electron 1s^2 (shell 2)^2 W and W^2 matrix elements."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import prod
from coulomb import det_moments, norm
from hydrogen_shell import orbitals
from moments import embedded_entry, clean

def real_orbitals(o):
    n, ell, m, spin = o
    spin_index = int(spin == -1)
    if n == 1:
        return ((spin_index,0),)
    if ell == 0:
        return ((2+spin_index,0),)
    if m == 0:
        return ((8+spin_index,0),)
    return ((4+spin_index,2),(6+spin_index,3 if m==1 else 1))

@lru_cache(None)
def expand(d):
    out=defaultdict(lambda:[0,0])
    units=((1,0),(0,1),(-1,0),(0,-1))
    for specs in product(*(real_orbitals(o) for o in d)):
        cols,weights=zip(*specs)
        if len(set(cols)) != 4:
            continue
        inversions=sum(i>j for i,j in combinations(cols,2))
        re,im=units[(sum(weights)+2*inversions)%4]
        slot=out[tuple(sorted(cols))]
        slot[0]+=re
        slot[1]+=im
    return {k:tuple(c) for k,c in out.items() if any(c)}

def main():
    core=orbitals(1)
    dets=[core+pair for pair in combinations(orbitals(2),2)]
    count=0
    for bra,ket in combinations_with_replacement(dets,2):
        first=[F(0),F(0)]
        second=[defaultdict(F),defaultdict(F)]
        for u,(a,b) in expand(bra).items():
            for v,(c,d) in expand(ket).items():
                w,sq=embedded_entry(u,v)
                for i,component in enumerate((a*c+b*d,a*d-b*c)):
                    # Four factors of 1/2 per determinant and two valence norms sqrt(32).
                    weight=4*component
                    first[i]+=weight*w
                    for k,f in sq.items():
                        second[i][k]+=weight*f
        w,ww,_,v,_=det_moments(bra,ket)
        assert (w,ww)==(first[0],clean(second[0])) and not first[1] and not clean(second[1])
        assert v==(F(5,2)*prod(norm(s) for s in bra) if bra==ket else 0)
        count+=1
    print(f"Exact change-of-basis cross-checks for W and W^2 on {count} matrix entries.")
if __name__=="__main__":
    main()
