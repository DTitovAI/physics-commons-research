"""Exact checks for the complete-plane refinement, Python >=3.10, standard library."""
from collections import Counter, defaultdict
from itertools import combinations
import json
from verify_bound import (Grid, add_to_basis, contains, direct_terms, form, gauges,
                          geometric_spaces, mask_cost, paired_codes, restricted_rank)

def bits(x):
    while x:
        a = x & -x
        yield a.bit_length()-1
        x ^= a

def run(L):
    g = Grid(L)
    N = g.size
    n = 2*N
    K = gauges(g)
    b, bp = 4*L-4, 8*L-16
    corners = sum(1<<j for j in (0,L-1,N-L,N-1))
    V = corners | g.neighbors(corners)
    F = sum(1<<i for i in range(N) if min(*divmod(i,L),L-1-i//L,L-1-i%L)==0)
    regular = F ^ V
    assert V.bit_count()==12 and (F&V)==V and F.bit_count()==b
    spaces = geometric_spaces(g)
    U = {t:spaces[next(i for i in spaces if i>=t)] for t in range(10)}
    W8 = dict(spaces[7])
    for j in range(N):
        a,c,d,e = [1<<(j+N*i) for i in range(4)]
        add_to_basis(W8,a|c)
        add_to_basis(W8,d|e)
        if regular & (1<<j):
            add_to_basis(W8,a|d)
    W = {8:W8,9:U[8]}
    assert all(contains(W[t],k) for k in K for t in W)
    assert all(contains(U[t],v) for t in W for v in W[t].values())
    ranks = {t:restricted_rank(W[t]) for t in W}
    assert ranks == {8:2*b+24,9:4*b}
    def defects(a,t):
        x,y,z,r = [(a>>(N*i)) & g.full for i in range(4)]
        if t==8:
            return (x^y^z^r)&regular
        return ((x^y)&(g.full^F)) | (((z^r)&(g.full^F))<<N)
    def exceptional(t,j):
        if t<=7:
            return not contains(U[t],1<<j)
        return not ((V if t==8 else F) & (1<<(j%N)))
    fees=Counter()
    for j in range(4*N):
        count=sum(bool(exceptional(t,j)) for t in range(mask_cost(g,1<<j),10))
        fees[count]+=1
    assert max(fees)<=4
    terms = direct_terms(g)
    assert len(terms)==11*N-8*L
    def direct(a):
        return sum((a&t).bit_count()&1 for t in terms)
    classes = dict()
    groups = {t:defaultdict(list) for t in W}
    for cost,raw in paired_codes(g,9):
        a = min((raw^k for k in K),key=lambda x:(x.bit_count(),x))
        assert a not in classes and mask_cost(g,a)==cost
        classes[a]=cost
        one=a.bit_count()==1
        for t in range(cost,10):
            if t<=3:
                assert a==0
                continue
            if one and exceptional(t,a.bit_length()-1):
                continue
            assert contains(U[t],a)
            if t not in W:
                continue
            defect=defects(a,t)
            assert (not defect)==contains(W[t],a)
            if not defect:
                continue
            assert not one and cost==t and direct(a)==cost
            i,j=bits(a)
            assert i//N==j//N and g.neighbors(1<<(i%N)) & (1<<(j%N))
            assert all(form(a,k)==0 for k in K)
            if t==9:
                assert defect.bit_count()==1
            for index in bits(defect):
                groups[t][index].append(a)
    result={}
    for t in (8,9):
        # Any plane leaving W has exactly two axes with a fixed defect bit.
        # Check every pair and every full-spin lift, allowing equal cosets.
        pairs=noncommuting=lifts=0
        for group in groups[t].values():
            assert len(group)==(8 if t==8 else 2) or (t==9 and len(group)==4)
            for a in group:
                assert all(not form(a^k,a^h) for k in K for h in K)
            for a,c in combinations(group,2):
                pairs+=1
                for k in K:
                    for h in K:
                        lifts+=1
                        assert form(a^k,c^h)==form(a,c)
                        if form(a,c):
                            assert mask_cost(g,a^k^c^h)==10>t
                if form(a,c):
                    noncommuting+=1
                    assert direct(a^c)==10
        assert len(groups[t]) == (b-12 if t==8 else 2*(bp-b))
        assert noncommuting>0
        result[t]=dict(dim_U=len(U[t]),rank_U=restricted_rank(U[t]),
                       rank_W=ranks[t],defect_groups=len(groups[t]),pair_tests=pairs,
                       lift_tests=lifts,anticommuting_pairs=noncommuting,
                       third_axis_cost=10,forbidden_complete_planes=0)
    # Dropping singleton exclusions fails. Raising either cutoff to 10 also fails.
    controls={}
    for t,j,p,q in [(8,2,1,3),(9,L+1,1,L)]:
        a=(1<<j)|(1<<p)
        c=(1<<j)|(1<<q)
        assert form(a,c) and defects(a,t)&defects(c,t)
        assert [direct(v) for v in (a,c,a^c)]==[t,t,10]
        assert form(1<<j,1<<p) and all(direct(v)<=t for v in (1<<j,1<<p,a))
        controls[t]=dict(raised_cap=[t,t,10],no_exclusions=[direct(1<<j),direct(1<<p),t])
    caps=[len(U[t])+restricted_rank(W.get(t,U[t]))//2 for t in range(4,10)]
    assert caps==[10,10,2*b+10,2*b+50,n+3*b+12,n+2*bp+2*b]
    truncated=10*3*n-sum(caps)-32
    excess=4*(N-4*L-2)
    lower=(truncated+excess)//2
    prior=30*N-40*L-12
    assert truncated+excess==2*(30*N-34*L-32)
    assert lower-prior==6*L-20
    return dict(L=L,mask_classes=len(classes),singleton_fees=dict(sorted(fees.items())),
                thresholds=result,negative_controls=controls,core_caps=caps,
                truncated=truncated,excess=excess,prior=prior,new=lower)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Checks require Python without -O')
    print(json.dumps([run(L) for L in (6,7,8,9,16)],indent=2))
