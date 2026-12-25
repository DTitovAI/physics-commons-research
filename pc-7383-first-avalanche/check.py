"""Exact small-volume tests of pinning. Vertex 0 is the pin."""
from fractions import Fraction as F
from itertools import product
assert __debug__

def neighbors(n,i):
    return ((i-1)%n,(i+1)%n)

def probabilities(starts,killed,limit,goal):
    # Each active site has sleep probability 1/2, each direction 1/4.
    # Solve for the joint event of retaining >=goal with <=limit departures from 0.
    n=len(starts[0])
    def classify(z,r):
        if r<0:return 0
        if max(z)<=0:return int(sum(map(abs,z))>=goal)
        return z,r
    todo=[(s,limit) for s in starts]
    transitions={}
    while todo:
        z,r=todo.pop()
        if (z,r) in transitions:continue
        i=next(i for i,q in enumerate(z) if q>0)
        h=list(z)
        if h[i]==1:h[i]=-1
        dest=[classify(tuple(h),r)]*2
        for j in neighbors(n,i):
            h=list(z)
            h[i]-=1
            if not killed or j!=0:h[j]=abs(h[j])+1
            dest.append(classify(tuple(h),r-int(i==0)))
        transitions[z,r]=dest
        todo.extend(e for e in dest if isinstance(e,tuple))
    idx={s:i for i,s in enumerate(transitions)}
    m=len(idx)
    a=[[F(0)]*(m+1) for _ in range(m)]
    for s,dest in transitions.items():
        row=a[idx[s]]
        row[idx[s]]=F(4)
        for y in dest:
            if isinstance(y,tuple):row[idx[y]]-=1
            else:row[-1]+=y
    for i in range(m):
        f=a[i][i]
        assert f>0
        for k in range(i+1,m):
            if not a[k][i]:continue
            q=a[k][i]/f
            for j in range(i,m+1):
                a[k][j]-=q*a[i][j]
    v=[F(0)]*m
    for i in reversed(range(m)):
        v[i]=(a[i][-1]-sum(a[i][k]*v[k] for k in range(i+1,m)))/a[i][i]
    assert all(0<=x<=1 for x in v)
    return {s:v[idx[s,limit]] for s in starts}

cases=nontrivial=0
for n in [3,4]:
    for m in range(2,n+1):
        starts=[s for s in product(range(m+1),repeat=n) if sum(s)==m]
        b=(0,)+(1,)*(n-1)
        tail=probabilities([b],True,0,m-1)[b]
        for J in [0,1]:
            torus=probabilities(starts,False,J,0)
            for s,p in torus.items():
                assert p<=(J+1)*tail
                cases+=1
                nontrivial+=int((J+1)*tail<1)
        print('side',n,'mass',m,'punctured tail',tail)
print('Exact pin comparisons:',cases,'bounds below one:',nontrivial)
