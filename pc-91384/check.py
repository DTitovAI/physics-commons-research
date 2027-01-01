"""Exact checks of the three-stage schedule in Sec. 5, standard library."""
from itertools import product
from fractions import Fraction as Q
from math import prod
triples=[(1,0,0),(2,2,1),(0,2,2),(2,0,2),(1,1,1),(0,0,1),(2,1,0)]
w=[2,1,3,1,2,1,2]
M=[[int(t[j]==i) for t in triples] for j in range(3) for i in range(3)]
def totals(counts):
    return [sum(a*b for a,b in zip(row,counts)) for row in M]
assert totals(w)==[4]*9
assert len(set(triples))==7
def rank(A):
    a=[list(map(Q,row)) for row in A]
    p=0
    for j in range(len(a[0])):
        i=next((i for i in range(p,len(a)) if a[i][j]),None)
        if i is None:continue
        a[p],a[i]=a[i],a[p]
        for i in range(p+1,len(a)):
            r=a[i][j]/a[p][j]
            a[i]=[x-r*y for x,y in zip(a[i],a[p])]
        p+=1
    return p
assert rank(M)==7
counts=[list(2*q for q in w) for i in range(3)]
counts[-1][0]-=1
for c in counts:
    assert min(c)>=2 and max(totals(c))==8
N=sum(map(sum,counts))
m=(N+7)//8
assert (N,m)==(71,9)
print("rank",rank(M),"N",N,"k",8,"ceiling",m)
for r in (1,2,3):
    best=max(sum(a) for a in product(range(r+1),repeat=7) if max(totals(a))<=r)
    print("r",r,"one-copy relaxed maximum",best,
          "total upper bound",3*best,"needed",8*r+1)
    assert 3*best<8*r+1
for j in (0,1):
    pairs=set((t[j],t[j+1]) for t in triples)
    assert len(pairs)>5
    print("adjacent layers",j+1,j+2,"vertices",6,"edges",len(pairs))
# An independent exact test of the rounding step with repeated groups and
# a common whole-group event, using rational capacities on a small graph.
edges=[(0,0),(0,1),(1,1),(1,0),(2,1)]
p=[Q(2,10),Q(5,10),Q(1,10)]
q=[Q(7,10),Q(6,10)]
h=Q(3,10)
assert all(p[a]+q[b]+h>=1 for a,b in edges)
def event(t):
    flag=[t<h]+[h<=t<h+x for x in p]+[t>=1-y and t>=h for y in q]
    assert all(flag[0] or flag[1+a] or flag[4+b] for a,b in edges)
    return flag
rows=[event(Q(2*i+1,20)) for i in range(10)]
marginals=[Q(sum(col),10) for col in zip(*rows)]
assert all(x<=y for x,y in zip(marginals,[h]+p+q))
for j,z in enumerate(marginals):
    none=sum(not a[j] and not b[j] for a in rows for b in rows)
    assert Q(100-none,100)==1-(1-z)**2
print("local cover, marginals and two independent draws verified")
