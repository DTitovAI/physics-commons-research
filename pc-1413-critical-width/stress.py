"""Small-graph controls for width, thinning and shell geometry."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product

vertices = range(9)
edges = tuple((i,j) for i,j in combinations(vertices,2)
              if j-i==3 or (j-i==1 and i//3==j//3))
left, right = (0,3,6), (2,5,8)
cuts = []
for middle in product((0,1),repeat=3):
    side = set(left) | {1+3*i for i,a in enumerate(middle) if a}
    cuts.append(sum(1<<k for k,(x,y) in enumerate(edges)
                    if (x in side) != (y in side)))
def pc(n):
    return bin(n).count("1")

def treewidth(mask):
    # Subset DP. Eliminating a set adds all paths through that set.
    adj = [0]*9
    for k,(x,y) in enumerate(edges):
        if mask & (1<<k):
            adj[x] |= 1<<y
            adj[y] |= 1<<x
    @lru_cache(None)
    def best(done):
        if done==511:
            return 0
        ans=9
        for x in vertices:
            if done>>x & 1:
                continue
            touched=adj[x]
            seen=0
            while touched & done & ~seen:
                b=touched & done & ~seen
                k=(b & -b).bit_length()-1
                touched |= adj[k]
                seen |= 1<<k
            degree=pc(touched & ~(done | (1<<x)))
            if degree<ans:
                ans=min(ans,max(degree,best(done | (1<<x))))
        return ans
    return best(0)

def test():
    count=Counter()
    # Exact conditional no-crossing probability under independent 1/2 deletion.
    failed=[]
    for mask in range(4096):
        cut=min(pc(mask & c) for c in cuts)
        failed.append(int(cut==0))
        count[treewidth(mask)] += 1
    # Zeta transform sums all submasks.
    for e in range(12):
        for mask in range(4096):
            if mask>>e & 1:
                failed[mask]+=failed[mask ^ (1<<e)]
    for mask,v in enumerate(failed):
        cut=min(pc(mask & c) for c in cuts)
        assert F(v,1<<pc(mask)) >= F(1,1<<cut)
    assert sum(count.values())==4096 and min(count)==0 and max(count)==3
    print("3x3 exact treewidth histogram:",sorted(count.items()))
    print("thinning lower bound for all 4096 masks: OK")
    n=0
    for R in range(4,2049):
        # Upper slack for a nonintegral minimum diameter < 8R+8.
        assert (2*(9*R+9)//R+1)**2<=625
        for s in {1,2,3,R//160,R//301}:
            if not s or R<160*s:
                continue
            h=R//(5*s)
            assert h>=32 and 10*s*h>=R and 5*h>2*(h+1)
            for i in range(s):
                u=R+5*i*h+h
                segments=(10*u+h-1)//h
                d=F(2*u,segments)
                assert F(h,10)<=d<=F(h,5)
                assert u+h<2*R and d/2+2<h/2
                assert 4*segments<=804*s
                n+=1
    print("integer shell checks:",n)

if __name__=="__main__":
    test()
