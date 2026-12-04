"""Check the seven-point geometry and a shelling of its normalized real order complex."""
import argparse,json,random
from fractions import Fraction
from itertools import combinations,permutations
from math import prod
from pathlib import Path
from collections import Counter,defaultdict
from functools import lru_cache


def cyclic(t):return zip(t,t[1:]+t[:1])


def pt(t,u,p):
    return pow(prod((u[j]-u[i])%p for i,j in cyclic(t))%p,-1,p)


def independence(orders):
    p=1000003
    assert all(p%i for i in range(2,1001))
    rng=random.Random(14705)
    rows=[]
    for _ in orders:
        t=rng.sample(range(1,p),7);u=dict(enumerate(t,1))
        rows.append([pt(w,u,p) for w in orders])
    det=1
    for i in range(len(rows)):
        pivot=next(j for j in range(i,len(rows)) if rows[j][i]%p)
        if pivot!=i:det=-det
        rows[i],rows[pivot]=rows[pivot],rows[i]
        v=rows[i][i];det=det*v%p
        for j in range(i+1,len(rows)):
            mult=rows[j][i]*pow(v,-1,p)%p
            if mult:rows[j]=[(x-mult*y)%p for x,y in zip(rows[j],rows[i])]
    assert det%p
    return dict(prime=p,determinant=det%p)


def shuffles(a,b):
    if not a or not b:
        yield a+b
    else:
        for w in shuffles(a[1:],b):yield a[:1]+w
        for w in shuffles(a,b[1:]):yield b[:1]+w


def kk(t):
    split=t.index(7);L,R=t[1:split],t[split+1:][::-1]
    return {k:(-1)**len(R) for k in shuffles(L,R)}


def shelling(facets):
    n=len(facets)
    @lru_cache(maxsize=300000)
    def search(subset):
        if subset.bit_count()==1:return [subset.bit_length()-1]
        for j in range(n):
            if not(subset>>j&1):continue
            others=subset^(1<<j)
            overlaps=[facets[j]&facets[k] for k in range(n) if others>>k&1]
            cover=[q for q in overlaps if len(q)==4]
            if not 1<=len(set(cover))<=4:continue
            if any(q and not any(q<=z for z in cover) for q in overlaps):continue
            prior=search(others)
            if prior is not None:return prior+[j]
        return None
    return search((1<<n)-1)


def main(src,discover=False):
    orders=[tuple(x) for x in json.loads(src.read_text())['chambers']]
    # All representatives used here have one coherent linear order and common sign.
    choices=[o[0]==1 for o in orders]
    assert all(choices) or not any(choices)
    pos=[o if o[0]==1 else o[::-1] for o in orders]
    for t in pos:assert t[0]==1 and set(t)==set(range(1,8))
    sign=1 if all(choices) else -1
    triplets=((1,2,3),(1,4,5),(1,6,7),(2,4,6),(3,5,7))
    good={e for t in triplets for e in combinations(t,2)}
    reference=Counter()
    for v in permutations(range(2,8)):
        t=(1,)+v;w={k:i for i,k in enumerate(t)}
        if all(not ((w[i]>w[j])^(w[i]>w[k])^(w[j]>w[k])) for i,j,k in triplets):
            reference.update(kk(t))
    candidate=Counter()
    for t in pos:candidate.update({k:sign*v for k,v in kk(t).items()})
    assert all(candidate[w]==-reference[w] for w in candidate.keys()|reference.keys())
    selected=set(pos);neighbors={t:set() for t in pos};boundary=Counter()
    for t in pos:
        for j,(u,v) in enumerate(cyclic(t)):
            p=tuple(sorted((u,v)))
            if j==0 or j==6:
                boundary[p]+=1;continue
            nxt=list(t);nxt[j],nxt[j+1]=nxt[j+1],nxt[j];nxt=tuple(nxt)
            if nxt in selected:neighbors[t].add(nxt)
            else:boundary[p]+=1
    assert set(boundary)==good
    reached={pos[0]};visited=list(reached)
    while visited:
        for n in neighbors[visited.pop()]-reached:
            reached.add(n);visited.append(n)
    assert len(reached)==len(pos)
    fac=[frozenset(frozenset(t[1:k+1]) for k in range(1,6)) for t in pos]
    seq=shelling(fac) if discover else [x-1 for x in json.loads(Path(__file__).with_name('shelling.json').read_text())]
    assert seq is not None and sorted(seq)==list(range(len(fac)))
    for k,i in enumerate(seq[1:],1):
        overlaps=[fac[i]&fac[j] for j in seq[:k]]
        cover={v for v in overlaps if len(v)==4}
        assert 1<=len(cover)<=4 and all(not v or any(v<=w for w in cover) for v in overlaps)
    counts=[len(set(q for f in fac for q in combinations(sorted(f,key=len),i))) for i in range(1,6)]
    print(json.dumps(dict(chambers=len(orders),internal_facets=sum(map(len,neighbors.values()))//2,
                         exposed_facets=sum(boundary.values()),pole_loci=len(boundary),
                         independence=independence(orders),simplicial_f_vector=counts,
                         shelling_1_based=None if seq is None else [i+1 for i in seq])))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('submission',type=Path,nargs='?',default=Path('submission/chambers.json'))
    ap.add_argument('--discover',action='store_true')
    args=ap.parse_args()
    main(args.submission,args.discover)
