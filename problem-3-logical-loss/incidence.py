"""A separate audit of a supplied shell using ordered half incidences.
No layer enumeration or C++ tie-count code is used. Python 3.10+.
"""
from collections import Counter,defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
if not __debug__:
    raise RuntimeError('Enable assertions')
base=Path(__file__).resolve().parent
def word(a):
    v=0
    for i in a:
        assert 0<=i<360 and not (v>>i)&1
        v|=1<<i
    return v
def shift(c,a,b):
    t,h=divmod(c,180)
    r,j=divmod(h,6)
    return t*180+(r+a)%30*6+(j+b)%6
def orbit(row):
    return {word(shift(i,a,b) for i in row) for a in range(30) for b in range(6)}
def basis(vs):
    p={}
    for v in sorted(vs):
        while v:
            i=v&-v
            if i not in p:
                p[i]=v
                break
            v^=p[i]
    return dict(sorted(p.items()))
def label(v):
    for k,u in checks.items():
        if k&v:v^=u
    return v
def indices(m):
    while m:
        x=m&-m
        yield x.bit_length()-1
        m-=x
checks=basis(orbit((1,2,54,183,330,336)))
zcheck=orbit((3,24,30,306,184,185))
assert len(checks)==174 and len(basis(zcheck))==174
assert all((x&z).bit_count()%2==0 for x in checks.values() for z in zcheck)
reps={}
shell={}
for line in (base/'orbits.txt').read_text().splitlines():
    row=tuple(map(int,line.split()))
    assert len(row)==24
    orb=orbit(row)
    assert set(orb).isdisjoint(shell)
    x=word(row)
    assert all((z&x).bit_count()%2==0 for z in zcheck)
    assert len(basis(x&u for u in checks.values()))==24
    reps[x]=len(orb)
    for y in orb:shell[y]=label(y)
assert 0 not in shell.values() and len(shell)==28590 and len(set(shell.values()))==399
counts=Counter()
peak=0
for x,w in reps.items():
    ids=[y for y in shell if (y&x).bit_count()>=12]
    incidence=[word(j for j,y in enumerate(ids) if y>>i&1) for i in indices(x)]
    allset=(1<<len(ids))-1
    same=word(j for j,y in enumerate(ids) if shell[y]==shell[x])
    states={(0,allset,same):1}
    for pos,contains in enumerate(sorted(incidence,key=int.bit_count)):
        new=defaultdict(int)
        for (size,left,right),num in states.items():
            if size<12:new[size+1,left&contains,right]+=num
            if pos-size<12:new[size,left,right&contains]+=num
        states=new
        peak=max(peak,len(states))
    assert sum(states.values())==comb(24,12)
    for (size,left,right),n in states.items():
        assert size==12 and left and right
        byclass=Counter(shell[ids[k]] for k in indices(left))
        g=tuple(sorted([right.bit_count(),*byclass.values()]))
        counts[g]+=n*w
hist={}
for sizes,n in counts.items():
    sy,residue=divmod(n,2*sum(i*j for i,j in combinations(sizes,2)))
    assert not residue
    hist[sizes]=sy
assert sum(counts.values())==len(shell)*comb(24,12)
reference={}
for line in (base/'syndromes.txt').read_text().splitlines():
    k,j=line.split(':')
    reference[tuple(map(int,k.split()))]=int(j)
assert hist==reference
ml=sum(n*(sum(t)-t[-1]) for t,n in hist.items())
random=sum(n*(sum(t)-Fraction(sum(i*i for i in t),sum(t))) for t,n in hist.items())
print('Checked shell',len(shell),'peak DP states',peak,'types',len(hist))
print('Ambiguous syndromes',sum(hist.values()),'ML',ml,'random minimum',random)
print('Reduction in leading coefficient (percent)',float(100*(1-ml/random)))
