"""Rational checks of the continuous two-coordinate cuts for small polygons.
Extrema of an affine function on ordered endpoints can be taken at knots.
No assertion on an arbitrary entropy solution is tested here.
"""
from fractions import Fraction as Q
from itertools import product
from bisect import bisect_right
if not __debug__: raise SystemExit("assertions required")
def sub(x,y):return (x[0]-y[0],x[1]-y[1])
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,a):return (x[0]*a,x[1]*a)
def norm(x):return max(abs(x[0]),abs(x[1]))
zero=(Q(0),Q(0))
def p2(vals):
    # Each binary mask represents the union of selected elementary segments.
    ans=0
    for m in product((0,1),repeat=len(vals)-1):
        n=sum(i and (j==0 or not m[j-1]) for j,i in enumerate(m))
        if n==0:continue
        v=zero
        for j,i in enumerate(m):
            if i:v=add(v,sub(vals[j+1],vals[j]))
        ans=max(ans,Q(norm(v)**2,n))
    return ans
def cut(v,level):
    # Construct newly completed cells using the actual first hits on each leg.
    nodes=[Q(0)]
    seen=[zero]
    base=[zero]
    ties=0
    for i,d in enumerate(v):
        x=Q(i)
        while x<i+1:
            r=sub(add(base[-1],mul(d,x-i)),seen[-1])
            cand=[(level*(1 if d[k]>0 else -1)-r[k])/d[k]
                  for k in (0,1) if d[k]]
            if not cand or x+min(cand)>i+1:break
            assert min(cand)>0
            x+=min(cand)
            p=add(base[-1],mul(d,x-i))
            delta=sub(p,seen[-1])
            assert norm(delta)==level
            ties+=int(abs(delta[0])==abs(delta[1]))
            nodes.append(x)
            seen.append(p)
        base.append(add(base[-1],d))
    n=len(nodes)-1
    if nodes[-1]<len(v):
        nodes.append(Q(len(v)))
        seen.append(seen[-1])
    knots=sorted(set(nodes)|set(map(Q,range(len(v)+1))))
    # On intervals between knots both paths are affine and slopes are constant.
    means=[mul(sub(b,a),Q(1)/(t-s)) for a,b,s,t in
           zip(seen,seen[1:],nodes,nodes[1:])]
    bound=max(map(norm,v))
    assert max(map(norm,means))<=bound
    vv=[]
    ww=[]
    for t in knots[:-1]:
        j=bisect_right(nodes,t)-1
        i=int(t)
        assert norm(sub(add(base[i],mul(v[i],t-i)),
                        add(seen[j],mul(means[j],t-nodes[j]))))<=2*level
        vv.append(v[i])
        ww.append(means[j])
    # An open interval with endpoints away from jumps selects a consecutive run.
    # The maximum surplus on any such run is the maximum consecutive sum
    # of the signed excesses in the variation of the two slopes.
    run=0
    for k in range(1,len(vv)):
        run=max(Q(0),run+norm(sub(ww[k],ww[k-1]))-norm(sub(vv[k],vv[k-1])))
        assert run<=6*bound
    assert n*level**2<=16*p2(base)
    assert sum(norm(sub(w,z)) for w,z in zip(seen,seen[1:]))==n*level
    return n,ties
def main():
    count=hits=ties=0
    for v in product(list(product((Q(-1),Q(0),Q(1)),repeat=2)),repeat=3):
        for level in (Q(1,2),Q(2,3),Q(1),Q(5,4),Q(3)):
            n,k=cut(v,level)
            count+=1
            hits+=n
            ties+=k
    for k in (10,100,500):
        r=Q(1,2**k)
        v=[(1-r,r),(1-r,1-r),(-r,1-2*r)]
        for level in (Q(1),1-r,1-2*r,1+r):
            n,t=cut(v,level)
            count+=1
            hits+=n
            ties+=t
    print("Rational vector partitions",count,"completed cells",hits,"simultaneous active thresholds",ties)
    print("Both cut levels can use these bounds independently of the cell count.")
    print("Near-coincident rational hits resolved down to a perturbation of 2^-500.")
if __name__=='__main__':main()
