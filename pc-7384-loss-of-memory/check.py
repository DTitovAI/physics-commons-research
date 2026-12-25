"""Exact stabilization laws and one-mark comparisons. Sleep rate one."""
from itertools import product,combinations
from fractions import Fraction as F
assert __debug__
def plus(s,k,sleep=False):
    x=list(s)
    if sleep:assert x[k]==0
    x[k]=-1 if sleep else abs(x[k])+1
    return tuple(x)
def solve(initial,m):
    n=len(initial[0])
    ids={}
    stable={c:k for k,c in enumerate(combinations(range(n),m))}
    todo=list(initial)
    trans={}
    while todo:
        s=todo.pop()
        if s in ids or max(s)<=0:continue
        ids[s]=len(ids)
        i=next(j for j,z in enumerate(s) if z>0)
        a=list(s)
        if s[i]==1:a[i]=-1
        b=list(s)
        b[i]-=1
        outcomes=[tuple(a)]*2+[plus(b,(i+j)%n) for j in [-1,1]]
        trans[s]=outcomes
        todo+=outcomes
    l=len(ids)
    a=[[F(0)]*(l+len(stable)) for _ in ids]
    for s,i in ids.items():
        row=a[i]
        row[i]=F(4)
        for t in trans[s]:
            if t in ids:row[ids[t]]-=1
            else:row[l+stable[tuple(j for j,z in enumerate(t) if z==-1)]]+=1
    for i in range(l):
        assert a[i][i]>0
        a[i]=[q/a[i][i] for q in a[i]]
        for j in range(l):
            if j!=i and a[j][i]:
                a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    laws={s:a[i][l:] for s,i in ids.items()}
    assert all(min(v)>=0 and sum(v)==1 for v in laws.values())
    return laws
def dist(a,b):
    return sum(abs(i-j) for i,j in zip(a,b))/2
def average(u,v):
    return [(i+j)/2 for i,j in zip(u,v)]
def batches(m,n):
    return [s for s in product(range(m+1),repeat=n) if sum(s)==m]
count=piles=0
for n in [3,4]:
    for m in range(2,n+1):
        starts=batches(m,n)
        bg=batches(m-1,n)
        extra=[plus(s,i,True) for s in bg for i in range(n) if s[i]==0]
        law=solve(starts+extra,m)
        diam=max(dist(law[x],law[y]) for x in starts for y in starts)
        worst=F(0)
        for s in bg:
            h=[law[plus(s,i)] for i in range(n)]
            defect=F(0)
            for i in range(n):
                step=average(h[i-1],h[(i+1)%n])
                if s[i]:assert h[i]==step
                else:assert h[i]==average(step,law[plus(s,i,True)])
                defect=max(defect,dist(h[i],step))
                count+=1
                piles+=int(max(s)>1)
            for i in range(n):
                for j in range(n):
                    r=(i-j)%n
                    assert dist(h[i],h[j])<=r*(n-r)*defect
            worst=max(worst,defect)
        assert diam<=m*((n*n)//4)*worst
        print('cycle',n,'particles',m,'diameter',diam)
print('Marked-location identities:',count,'with repeated background sites:',piles)
