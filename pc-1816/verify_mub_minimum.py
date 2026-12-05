"""Check an unrestricted-POVM lower bound using only integers and rational arithmetic."""
from collections import Counter
from fractions import Fraction
from itertools import combinations,product
from pathlib import Path
import json
from hesse import alice,lines,points,incidence,inner

words=list(product(range(3),repeat=4))
all_words=(1<<len(words))-1
outside=all_words^sum(1<<words.index(t) for t in incidence)
coordinate=tuple(sum(1<<j for j,w in enumerate(words) if w[i//3]==i%3) for i in range(12))
hit=tuple(sum(1<<j for j,w in enumerate(words) if any(a==b for a,b in zip(w,t))) for t in incidence)
line_points=tuple(frozenset(j for j,t in enumerate(incidence) if t[k//3]==k%3) for k in range(12))


def all_cones():
    """F is a set of planes, S of SIC rays and Q of MUB rays."""
    # A rank-one outcome can exclude no word, a fixed label, the complement
    # of a fixed label, or one of the incidence tests for a SIC point.
    patterns={all_words,0}
    for mask in coordinate+hit+tuple(all_words^m for m in coordinate):
        patterns.update([t&mask for t in patterns])
    eligible={}
    for t in patterns:
        if (outside&t).bit_count()<7:
            continue
        f=frozenset(i for i,m in enumerate(coordinate) if (m&t)==t)
        s=frozenset(i for i,m in enumerate(hit) if (m&t)==t)
        q=frozenset(i for i,m in enumerate(coordinate) if not (m&t))
        eligible[f,s,q]=t
    return eligible


def affine_permutations():
    grid=[t[:2] for t in incidence]
    assert len(set(grid))==9
    for a,b,c,d in product(range(3),repeat=4):
        if (a*d-b*c)%3==0:
            continue
        for e,f in product(range(3),repeat=2):
            pp=tuple(grid.index(((a*x+b*y+e)%3,(c*x+d*y+f)%3)) for x,y in grid)
            ll=tuple(line_points.index(frozenset(pp[i] for i in s)) for s in line_points)
            yield pp,ll


def mul(x,y):
    a,b=x;c,d=y
    return a*c-3*b*d,a*d+b*c


def verify_separator(weights,f,s,q):
    total=sum(weights)
    assert total<0
    assert all(total+3*weights[i]>=0 for i in s)
    expected_twice=[sum(v for i,v in enumerate(weights) if i not in p) for p in line_points]
    assert all(expected_twice[k]>=0 for k in q)
    trace_square=Fraction(total**2+3*sum(v*v for v in weights),4)
    for k in f:
        v=lines[k]
        # Raw SIC rays have squared norm eight. Form 8 H v exactly.
        terms=[(h,p,inner(p,v)) for h,p in zip(weights,points)]
        Hv8=[]
        for j in range(3):
            a=b=0
            for h,p,z in terms:
                c,d=mul(p[j],z);a+=h*c;b+=h*d
            Hv8.append((a,b))
        mean=Fraction(expected_twice[k],2)
        mean_square=Fraction(inner(Hv8,Hv8)[0],64*inner(v,v)[0])
        tr=total-mean
        tr2=trace_square-2*mean_square+mean**2
        # For a Hermitian 2-by-2 compression, trace >= 0 and
        # determinant = ((trace)^2-trace(square))/2 >= 0 are equivalent to PSD.
        assert tr>=0 and tr**2>=tr2


def verify():
    for p,q in combinations(points,2):
        a,b=inner(p,q)
        assert 4*(a*a+3*b*b)==inner(p,p)[0]*inner(q,q)[0]
    for x,y in combinations(range(4),2):
        assert len({(w[x],w[y]) for w in incidence})==9
    assert all(sum(inner(p,l)==(0,0) for l in basis)==1 for p in points for basis in alice)
    for k,l in enumerate(lines):
        for p,j in zip(points,incidence):
            a,b=inner(p,l)
            assert 2*(a*a+3*b*b)==(0 if j[k//3]==k%3 else inner(p,p)[0]*inner(l,l)[0])
    seeds=json.loads(Path(__file__).with_name('dual-certificates.json').read_text())
    known={}
    group=list(affine_permutations())
    for seed in seeds:
        orbit=set()
        for pp,ll in group:
            f=frozenset(ll[i] for i in seed['F'])
            s=frozenset(pp[i] for i in seed['S'])
            q=frozenset(ll[i] for i in seed['Q'])
            key=(f,s,q)
            if key in orbit:
                continue
            assert key not in known
            h=[0]*9
            for i,j in enumerate(pp):
                h[j]=seed['h'][i]
            verify_separator(h,f,s,q)
            orbit.add(key)
            known[key]=True
        assert len(orbit)==seed['orbit']
    eligible=all_cones()
    # Only supersets of the planes could dominate a target cone. Bucket the
    # certified cones by their subsets of planes for a short coverage test.
    pool={}
    for f,s,q in known:
        for n in range(len(f)+1):
            for subset in combinations(f,n):
                pool.setdefault(frozenset(subset),[]).append((s,q))
    for (f,s,q) in eligible:
        assert any(s<=ss and q<=qq for ss,qq in pool[f])
    return {'alice_word_count':len(words),'nonconcurrent_word_count':outside.bit_count(),
            'patterns_with_at_least_seven_nonconcurrent_words':len(eligible),
            'dual_seeds':len(seeds),'distinct_verified_separators_by_cone':len(known),
            'maximum_nonconcurrent_words_one_arbitrary_Bob_POVM_excludes':6,
            'minimum_Bob_settings_for_these_Alice_bases_and_maximally_entangled_pair':12}


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
