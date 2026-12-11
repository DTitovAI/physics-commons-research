"""Exact computational-basis tests of the trial state and the antiferromagnetic upper bound."""

from fractions import Fraction as F
from math import comb
import json


def weight(x):
    return bin(x).count('1')


def trial_vectors(n):
    """Integer amplitudes. A one bit denotes spin down."""
    vectors=[]
    for pairs in range(n//2+1):
        rest=n-2*pairs
        for down in range(rest+1):
            v={x:1 for x in range(1<<rest) if weight(x)==down}
            for _ in range(pairs):
                v={(x<<2)|bits:sign*a for x,a in v.items() for bits,sign in [(1,1),(2,-1)]}
            norm2=(1<<pairs)*comb(rest,down)
            assert sum(a*a for a in v.values())==norm2
            vectors.append((rest,rest-2*down,v,norm2))
    return vectors


def casimir_block(n,w):
    words=[x for x in range(1<<n) if weight(x)==w]
    magnetic=n-2*w
    q=[[4*w+magnetic*(magnetic+2) if x==y else 4 if weight(x^y)==2 else 0
        for y in words] for x in words]
    return words,q


def entry_rotation(x,y,n,u,v,den):
    # Matrix element of [[u,-v],[v,u]]^tensor(n) / den^n.
    flip=weight(x^y)
    return F((-1)**weight(y & ~x)*u**(n-flip)*v**flip,den**n)


def mv(mat,v):
    return [sum(a*b for a,b in zip(row,v)) for row in mat]


def project_min_spin(vec,casimir,n,two_s):
    # On magnetization m=s, this isolates total spin s exactly.
    eigen=two_s*(two_s+2)
    out=list(vec)
    for larger in range(two_s+2,n+1,2):
        other=larger*(larger+2)
        product=mv(casimir,out)
        out=[F(a-other*b,eigen-other) for a,b in zip(product,out)]
    return out


def check():
    fields=[(1,0,1),(3,4,5),(5,12,13)]
    counts={'sector_vectors':0,'field_projector_tests':0,'exchange_eigenvectors':0}
    for n in range(1,7):
        vecs=trial_vectors(n)
        D=((n+2)**2)//4
        assert len(vecs)==D
        for j,m,z,_ in vecs:
            words,casimir=casimir_block(n,(n-m)//2)
            v=[z.get(x,0) for x in words]
            assert mv(casimir,v)==[j*(j+2)*a for a in v]
            counts['sector_vectors']+=1
        for a,(_,_,v,_) in enumerate(vecs):
            for _,_,w,_ in vecs[:a]:
                assert sum(x*w.get(y,0) for y,x in v.items())==0
        for s in range(n%2,n+1,2):
            # Spectrum of 4 H_s for the isotropic exchange magnet in the z field.
            for j in range(n%2,n+1,2):
                for m in range(-j,j+1,2):
                    energy=j*(j+2)-2*(s+1)*m+s*s
                    assert energy>=0 and (energy==0)==(j==m==s)
                    counts['exchange_eigenvectors']+=1
            words,q=casimir_block(n,(n-s)//2)
            for u,v,d in fields:
                assert u*u+v*v==d*d
                total=F(0)
                for _,_,amps,norm in vecs:
                    z=[sum(a*entry_rotation(x,y,n,u,v,d) for y,a in amps.items()) for x in words]
                    p=project_min_spin(z,q,n,s)
                    total+=sum(a*b for a,b in zip(z,p))/norm
                assert total/D==F(1,D)
                counts['field_projector_tests']+=1
    n=100
    sectors=n//2+1
    optimal=sum(two_s+1 for two_s in range(n%2,n+1,2))
    equal_sectors=sectors*(n+1)
    assert (optimal,equal_sectors,comb(n+3,3))==(2601,5151,176851)
    assert F(equal_sectors,optimal)==F(101,51)
    return dict(max_spins=6,**counts,hundred_spin_denominator=optimal,
                hundred_spin_equal_sector_denominator=equal_sectors,
                increase_over_equal_sectors="101/51",generic_domination_denominator=comb(n+3,3))


if __name__=='__main__':
    print(json.dumps(check(),indent=2))
