"""Finite stress tests. Integer-coordinate dual vertices, primal sites at cell centers."""
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from math import comb
q=F(1,10**6)
p=1-q
r=F(85,100)
assert 14**200*(14*q)**49 < (p*r)**100
assert 400*14**4*q**2*r*(1+r)/(1-r)**3 < F(1,100)
# First enclosing-circuit majorant at l=4. Subsequent ratios are <=12q.
assert 8*5*27*(2*q)**4/(1-12*q)<F(1,2)
assert 1600*q*q+F(1,100)<1
for m in range(1,101):
    assert comb(3*m+1,m)<=2*F(27,4)**m
print('range and count constants OK')

def edges(w,h):
    return ([(i,j,0) for i in range(w) for j in range(h+1)]+
            [(i,j,1) for i in range(w+1) for j in range(h)])

def verts(e):
    i,j,v=e
    return ((i,j),(i+1-v,j+v))

def animal(A):
    V=set()
    for e in A:V.update(verts(e))
    seen={next(iter(V))}
    while True:
        n=len(seen)
        for e in A:
            a,b=verts(e)
            if a in seen or b in seen:seen.update((a,b))
        if len(seen)==n:return seen==V

def boundary(A):
    V=set()
    for e in A:V.update(verts(e))
    return len({t for i,j in V for t in [(i,j,0),(i,j,1),(i-1,j,0),(i,j-1,1)]}-set(A))

def cluster(A,w,h,x):
    ans={(x,0)}
    todo=list(ans)
    for i,j in todo:
        for a,b,e in [(i+1,j,(i+1,j,1)),(i-1,j,(i,j,1)),(i,j+1,(i,j+1,0)),(i,j-1,(i,j,0))]:
            if e in A or (a,b) in ans:continue
            if not (0<=a<w and 0<=b<h):return None
            ans.add((a,b))
            todo.append((a,b))
    return ans

def pivot(A,e,w,h,x):
    return cluster(A,w,h,x) is not None and cluster(A-{e},w,h,x) is None

def cut(A,i):
    return sum(a==i and not v for a,b,v in A)==sum(a==i+1 and not v for a,b,v in A)==2 and not any(a==i+1 and v for a,b,v in A)
def shrink(e,i):
    a,b,v=e
    return a-(a>i),b,v

def project(A,i):
    B={}
    for e,t in A.items():
        z=shrink(e,i)
        B[z]=t&B.get(z,3)
    assert all(B.values()) and len(B)==len(A)-2 and animal(B)
    diff=boundary(A)-boundary(B)
    assert diff>=0
    if cut(B,i):assert diff<=4
    if diff>4:stats['boundary drop above four']+=1
    return B

def subsets(E):
    for k in range(1,len(E)+1):yield from combinations(E,k)

stats=Counter()
for w,h in ((3,2),(4,1)):
    for A in subsets(edges(w,h)):
        if len(A)<2*w+2:continue
        A=set(A)
        if (w-1,0) not in (cluster(A,w,h,0) or ()) or not animal(A):continue
        stats['one']+=1
        good=[i for i in range(w-1) if cut(A,i)]
        assert len(good)>=w-1-2*(len(A)-2*w-2)
        for i in good:
            B=project(dict.fromkeys(A,1),i)
            assert (w-2,0) in cluster(B,w-1,h,0)
            stats['one contractions']+=1

# Test two-color pairs using exact individual pivotal tests, without a drawn contour.
w,h=3,1
E=edges(w,h)
for e in E:
    bins=[[],[]]
    for t in subsets(E):
        if e not in t:continue
        A=set(t)
        for j,x in enumerate((0,w-1)):
            if pivot(A,e,w,h,x):bins[j].append(A)
    for X,Y in product(*bins):
        A={z:int(z in X)+2*int(z in Y) for z in X|Y}
        if not animal(A):continue
        stats['two']+=1
        good=[i for i in range(w-1) if cut(A,i)]
        assert len(good)>=w-1-2*(len(A)-2*w-2)
        for i in good:
            B=project(A,i)
            f=shrink(e,i)
            assert B[f]==3
            assert pivot({z for z,l in B.items() if l&1},f,w-1,h,0)
            assert pivot({z for z,l in B.items() if l&2},f,w-1,h,w-2)
            stats['two contractions']+=1
            if e[2]==0 and e[0] in (i,i+1):stats['mark on run']+=1

assert all(stats[k]>0 for k in ['one contractions','two contractions','mark on run'])
print(sorted(stats.items()))
# Check exact track grouping for both singleton choices and the double color.
for t in (F(0),F(2,7),F(1)):
    q=F(1,9)
    u=q+(1-q)*t
    a={1:q*(1-u),2:q*(1-u),3:q*u}
    for l in range(1,8):
        grouped=Counter()
        for track in product(a,repeat=l):
            common=3
            weight=1
            for z in track:
                weight*=a[z]
                common&=z
            grouped[common]+=weight
        assert grouped[1]==grouped[2]==q**l*(1-u**l) and grouped[3]==(q*u)**l
print('track weights OK')
