"""Small combinatorial checks for the four-dimensional construction."""
from itertools import product
import json
def mesh(n,s):
    counts={l:[0]*(n+1) for l in [1,2,4,8,16] if l<=s}
    for shift in range(s):
        prev=set(range(n+1))
        for l, hits in counts.items():
            cuts=[0]+[i for i in range(l,n-l+1) if (i-shift)%l==0]+[n]
            assert set(cuts)<=prev
            assert all(l<=b-a<=2*l for a,b in zip(cuts,cuts[1:]))
            for i in cuts:
                hits[i]+=1
            prev=set(cuts)
    for l,hits in counts.items():
        assert hits[0]==hits[-1]==s
        assert max(hits[1:-1])*l<=s

def add(x,j,d=1):
    return tuple(t+(d if i==j else 0) for i,t in enumerate(x))
def forest(n):
    V=list(product(*(range(a+1) for a in n)))
    def rim(x,j):
        return any(x[i] in (0,n[i]) for i in range(4) if i!=j)
    free={(x,j) for x in V for j in range(4) if x[j]<n[j] and not rim(x,j)}
    fixed={(x,j) for x,j in free if j==3 and x[3]<n[3]-1}
    assert len(fixed)==sum(all(0<a<b for a,b in zip(x,n)) for x in V)
    rest=free-fixed
    triangles=[]
    for x,j in sorted(rest,key=lambda edge:(edge[1]==3,edge[0][3],edge[0][0],edge)):
        if j==3:
            y=add(x,0,-1)
            u,v=0,3
        else:
            y=add(x,3,-1)
            u,v=j,3
        links={(y,u),(y,v),(add(y,u),v),(add(y,v),u)}
        assert rest.intersection(links)=={(x,j)}
        rest.remove((x,j))
        triangles.append((y,u,v))
    assert not rest and len(set(triangles))==len(free-fixed)
    return len(triangles)

def ridge(r):
    ns=range(r,3*r//2+1)
    a,b=r,r
    joint=sum(i==a and j==b for i,j in product(ns,repeat=2))
    locked=sum(i==a and i==b for i in ns)
    assert joint==locked==1
    return [len(ns)**2,len(ns)]

for n in range(64,100):
    for s in (1,2,4,8,16):
        if n>=32*s:
            mesh(n,s)
for s in (4,8,16):
    for n in range(32*s,32*s+2*s):
        mesh(n,s)
cases=[(2,2,2,2),(3,4,5,6),(6,7,6,8),(8,8,9,10)]
print(json.dumps(dict(strip_counts=[forest(n) for n in cases],
    dyadic_max=16,independent_vs_locked_ridge_denominators=ridge(64))))
