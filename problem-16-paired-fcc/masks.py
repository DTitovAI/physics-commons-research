"""Local lemmas for the density bound. Python 3, integer arithmetic only."""
from itertools import product, combinations
from collections import Counter
O=(0,0,0)
D=frozenset(d for d in product(range(-1,2),repeat=3) if d.count(0)==1)
A=frozenset(a for a in product(range(-1,2),repeat=3) if a.count(0)==2)
assert len(D)==12 and len(A)==6
def neg(d):return tuple(-a for a in d)
def add(d,e):return tuple(a+b for a,b in zip(d,e))
def dot(d,e):return sum(a*b for a,b in zip(d,e))
def det(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
def spans(S):
    return any(det(*t) for t in combinations([d for d in S if d>O and neg(d) in S],3))
def possible(S,extra=frozenset()):
    holes=(D-S)|{O}|extra
    return not (S & extra) and all(spans({e for e in D if add(d,e) not in holes}) for d in S)
def cap(a):return {d for d in D if dot(a,d)==1}
def belt(a):return {d for d in D if dot(a,d)==0}
def cross(a):return {add(add(a,a),u) for u in belt(a)}
def forced(S):
    # Necessary neighbors at each d in S, common to all independent triples.
    result=set()
    for d in S:
        choices=[e for e in D if e>O and all(add(d,u) not in (D-S)|{O} for u in (e,neg(e)))]
        options=[{add(d,u) for e in t for u in (e,neg(e))} for t in combinations(choices,3) if det(*t)]
        result.update(set.intersection(*options))
    return result
def check():
    holes=Counter()
    occupied=Counter()
    for k in range(13):
        for seq in combinations(sorted(D),k):
            S=set(seq)
            caps=[a for a in A if cap(a)<=S]
            if spans(S):
                occupied[k]+=1
                assert k>=6 and len(caps)<=k-6
                if caps and len(caps)==k-6:
                    assert k in (7,8,12)
                    for a in caps:
                        if k in (7,8):
                            assert not (belt(a)&S)
                            assert len(cap(neg(a))&S)>=3
            if k==0 or not possible(S):continue
            holes[k]+=1
            for v in D-S:
                assert not possible(S,{v}|{add(v,d) for d in D})
            if k==4:
                assert len(caps)==1
                a=caps[0]
                z=add(a,a)
                F=forced(S)|S
                assert z in F
                for u in belt(a):
                    assert {add(u,d) for d in belt(a)} & F
                    assert {add(add(z,u),d) for d in cap(neg(a))}<=F
                continue
            assert k>=6
            load=sum(len(belt(a)&S) for a in caps)
            assert load<=4*(k-6)
            if caps and load==4*(k-6):
                assert k in (7,12)
                if k==7:
                    for a in caps: assert len(cap(neg(a))&S)==1
    print('masks 4096, occupied',dict(sorted(occupied.items())))
    print('nonempty necessary hole masks',dict(sorted(holes.items())))
    print('propagation, forced caps, capacities and equality cases passed')
if __name__=='__main__':check()
