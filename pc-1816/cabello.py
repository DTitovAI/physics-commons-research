"""Generate Cabello's 5-by-9 measurement control from the published phase symmetries."""
from itertools import product
import json
from pathlib import Path

# Each component is 2 times a unit Eisenstein phase, represented by r+i*s*sqrt(3).
zero=(0,0)
one=(2,0)
w=(-1,1)
w2=(-1,-1)


def sign(ray, signs):
    return tuple((a*s,b*s) for (a,b),s in zip(ray,signs))


def conjugate(ray):
    return tuple((a,-b) for a,b in ray)


def inner(u,v):
    return (sum(a*c+3*b*d for (a,b),(c,d) in zip(u,v)),
            sum(a*d-b*c for (a,b),(c,d) in zip(u,v)))


def bases():
    axes=[tuple(one if i==j else zero for i in range(3)) for j in range(3)]
    fourier=[(one,w,w2),(one,one,one),(w2,w,one)]
    alice=[axes]+[[sign(v,s) for v in fourier]
                  for s in [(1,1,1),(1,1,-1),(1,-1,1),(-1,1,1)]]
    bob=[]
    for p,q in [(0,1),(0,2),(1,2)]:
        other=3-p-q
        for c in [one,w,w2]:
            v=[zero]*3
            v[p],v[q]=one,c
            signs=[1,1,1]
            signs[q]=-1
            bob.append([axes[other],tuple(v),sign(v,signs)])
    return alice,bob


def encode(base,conj=False):
    out=[]
    for row,v in enumerate(base):
        assert all(inner(v,u)==zero for j,u in enumerate(base) if j!=row)
        if conj:
            v=conjugate(v)
        vec=[a if b==0 else [[a,0],[0,b]] for a,b in v]
        norm=inner(v,v)[0]
        out.append({'weight':[1,norm],'vector':vec})
    return out


def best_classical(alice,bob):
    largest=0
    # Uniform questions. For each fixed Alice assignment, Bob's most successful
    # output can be chosen independently at each input.
    for chosen in product(*alice):
        wins=sum(max(sum(inner(v,z)!=zero for v in chosen) for z in setting) for setting in bob)
        largest=max(largest,wins)
    return largest


def game(alice,bob):
    return {'number_system':{'polynomial':[-3,0,1],'bracket':[[1,1],[2,1]]},
            'state':[[int(i==j) for j in range(3)] for i in range(3)],
            'alice':[encode(x,True) for x in alice], 'bob':[encode(y) for y in bob]}


if __name__=='__main__':
    alice,bob=bases()
    wins=best_classical(alice,bob)
    assert wins==44
    out=Path(__file__).parent/'control'/'game.json'
    out.write_text(json.dumps(game(alice,bob),indent=1)+'\n')
    print(json.dumps({'classical_wins':wins,'question_pairs':len(alice)*len(bob)}))
