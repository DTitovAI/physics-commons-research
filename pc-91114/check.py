"""Exact arithmetic for the model list and constants. No simulation proves degree."""
from fractions import Fraction as Q
from itertools import product

def profile(heights):
    runs = [abs(y - x) for x, y in zip(heights, heights[1:])]
    assert min(runs) > 0 and heights[0] == heights[-1] == min(heights) == 0
    assert heights[1] == max(heights)
    assert all((y-x)*(-1)**i>0 for i,(x,y) in enumerate(zip(heights,heights[1:])))
    scale = sum(runs)
    offsets = [Q(sum(runs[:j])-x,scale) for j,x in enumerate(heights[:-1]) if j%2 == 0]
    assert len(offsets)==len(set(offsets))
    return runs, offsets

def distance(a,b):
    return min(abs(a-b),1-abs(a-b))

def separation(U,V):
    return min(distance(x,y) for x,y in product(U,V) if x or y)

def test(heights):
    runs,S = profile(heights)
    assert all(runs[i:]+runs[:i] != runs[::-1] for i in range(len(runs)))
    H=heights[1]
    assert heights[:-1].count(H)>1 and heights[:-1].count(0)>1
    L=sum(runs)
    # Inspect every integer level and every open unit interval at its midpoint.
    # For an endpoint v with level t in [0,H], the other start is t.
    # At any rising endpoint or turn the shift must be a listed offset.
    total=0
    for i in range(2*L):
        v=Q(i,2)
        j=0
        while v>sum(runs[:j+1]):
            j+=1
        t=heights[j]+(-1)**j*(v-sum(runs[:j]))
        h=((v-t)/L)%1
        if j%2==0 or v==sum(runs[:j+1]) or not v:
            assert h in S
        if h not in S:
            assert 0<t<H and j%2==1
        total+=1
    print('Runs',runs,'offsets',list(map(str,S)),'model endpoint checks',total)
    return S

U=test([0,5,0,4,2,5,0])
V=test([0,9,0,8,3,6,2,9,0])
assert separation(U,V)==Q(7,108)
assert separation(U,U)==0
print('Cross separation',separation(U,V),'coincident-list control',separation(U,U))
for k in range(1,44,2):
    h=[0,100,0]+[50,49]*k+[100,0]
    _,offsets=profile(h)
    assert offsets==[0]+[Q(100+j,200+k) for j in range(k+1)]
    assert all(2*j!=k for j in range(k+1))
print('Odd interior descent counts 1 through 43 verified')
m=Q(1,10000)
km2=Q(1,10**7)
assert Q(30,240)<=Q(1,8) and 160<240
assert Q(1,8)>80*480*km2
assert Q(1,4)>80*m
assert Q(1,8)>80*(Q(1,5000)+240*km2)
# Affine inequalities in B for all B>=1, by coefficient comparisons.
assert 3+4<200 and 30+60<200
assert 4+10<600 and 30+60<600
print('Long, short, boundary window and offset inequalities verified')
