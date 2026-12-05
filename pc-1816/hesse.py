"""Construct the four-by-twelve qutrit game in exact quadratic arithmetic."""
from itertools import combinations,product
from pathlib import Path
import json
from cabello import inner,conjugate,zero

# r+i*s*sqrt(3), representing twice each sixth root of unity.
phase=[(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)]
axes=[tuple(phase[0] if i==j else zero for i in range(3)) for j in range(3)]
alice=[axes]+[[(phase[0],phase[u],phase[(b-u)%6]) for u in (0,2,4)] for b in (0,2,4)]
lines=[v for basis in alice for v in basis]
points=[]
for j,k in combinations(range(3),2):
    for p in (1,3,5):
        v=[zero]*3
        v[j],v[k]=phase[0],phase[p]
        points.append(tuple(v))
incidence=[tuple(next(j for j,l in enumerate(base) if inner(p,l)==zero) for base in alice) for p in points]
assert len(set(incidence))==9
bob=[[l]+[p for p in points if inner(l,p)==zero] for l in lines]


def encode(v,weight):
    vec=[a if b==0 else [[a,0],[0,b]] for a,b in v]
    return {'weight':weight,'vector':vec}


def construct():
    return {'number_system':{'polynomial':[-3,0,1],'bracket':[[1,1],[2,1]]},
            'state':[[int(i==j) for j in range(3)] for i in range(3)],
            'alice':[[encode(conjugate(v),[1,inner(v,v)[0]]) for v in basis] for basis in alice],
            'bob':[[encode(basis[0],[1,inner(basis[0],basis[0])[0]])]+
                   [encode(p,[1,12]) for p in basis[1:]] for basis in bob]}


def statistics():
    assert all(len(b)==4 for b in bob)
    words=list(product(range(3),repeat=4))
    missed=[0]*12
    concurrent_counts=[]
    other_counts=[]
    worst=48
    for word in words:
        chosen=[basis[u] for u,basis in zip(word,alice)]
        losses=[min(sum(inner(v,y)==zero for v in chosen) for y in base) for base in bob]
        eliminated=[j for j,v in enumerate(losses) if v>0]
        assert eliminated
        if word in incidence:
            concurrent_counts.append(len(eliminated))
        else:
            other_counts.append(len(eliminated))
            for j in eliminated:missed[j]+=1
        worst=min(worst,sum(losses))
    return {'question_pairs':48,'classical_uniform_wins':48-worst,
            'concurrent_words':len(concurrent_counts),'other_words':len(other_counts),
            'settings_excluding_each_concurrent_word':sorted(set(concurrent_counts)),
            'settings_excluding_each_other_word':sorted(set(other_counts)),
            'other_words_excluded_per_setting':missed}


if __name__=='__main__':
    report=statistics()
    assert report['classical_uniform_wins']==47
    out=Path(__file__).parent/'submission'/'game.json'
    out.write_text(json.dumps(construct(),indent=1)+'\n')
    print(json.dumps(report,indent=2))
