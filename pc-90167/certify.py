"""Standalone rational certificate for all positions AND masses in the boxes.
Run under Python 3 with assertions enabled, in this directory. No LP solver.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import lcm
import json

def ceildiv(a,b):return -(-a//b)
def down(x,d=12):
    u=x*10**d
    return "%d.%0*d"%(x//1,d,int(u%(10**d)))

def verify(n,a,b,target,path):
    data=json.loads(Path(path+"submission/stack.json").read_text())
    assert data['schema']==1 and data['n']==n==len(data['blocks'])
    half=Q(1,2)
    x,h=zip(*[(Q(left)+half,H) for left,H in data['blocks']])
    assert all(type(z) is int and z>=0 for z in h)
    order=sorted(range(n),key=lambda i:(h[i],x[i]))
    gaps=[x[j]-x[i]-1-2*a for i,j in zip(order,order[1:]) if h[i]==h[j]]
    assert min(gaps)>0
    A=a+min(gaps)/2
    K=Q(82,100) if n==100 else Q(365,1000)
    assert a<A<2*a
    S=sum(abs(t+a) for t in x)
    assert K*(S-n*a)>=n*(1+b)
    assert max(x)+half-A>target
    assert sum(x)+n*A<0
    out=[[] for _ in x]
    D=[Q(0)]*n
    incoming=[[] for _ in x]
    seen=set()
    for i,j,L,R in data['forces']:
        assert type(i) is int and 0<=i<n and (i,j) not in seen
        seen.add((i,j))
        if j=='table':
            assert h[i]==0 and x[i]+A<half
            lo,hi=x[i]-half,min(Q(0),x[i]+half)
        else:
            assert type(j) is int and 0<=j<n and h[i]==h[j]+1
            lo,hi=max(x[i],x[j])-half,min(x[i],x[j])+half
        L,R=Q(L),Q(R)
        assert lo<hi and min(L,R)>0
        f=L+R
        m=lo*L+hi*R
        D[i]+=f
        out[i].append((j,f,m))
        if j!='table': incoming[j].append((i,f,m))
    assert sum(H==0 for H in h)==1
    scale=lcm(2,a.denominator,*(t.denominator for t in x))
    X=[int(t*scale) for t in x]
    U=int(2*A*scale)
    assert U==2*A*scale
    unit=10**18
    bound=[{} for _ in x]
    safety=Q(1)
    count=0
    for i in reversed(order):
        assert D[i]==1+sum(f for k,f,m in incoming[i])
        assert sum(m for j,f,m in out[i])==x[i]+sum(m for k,f,m in incoming[i])
        # bound[i][s]/unit >= p_is. Positive recurrence with upward rounding.
        B=bound[i]
        B[i]=ceildiv(unit*D[i].denominator,D[i].numerator)
        for k,f,m in incoming[i]:
            r=f/D[i]
            for s,c in bound[k].items():
                B[s]=B.get(s,0)+ceildiv(c*r.numerator,r.denominator)
        assert unit<=sum(B.values())<=unit+10**7
        for j,f,m in out[i]:
            for r in ((i,) if j=='table' else (i,j)):
                for sign in [-1,1]:
                    g=max(sum(c*abs(sign*(X[s]-X[r])-scale//2+(delta if s!=r else 0))
                                for s,c in B.items()) for delta in (0,U))
                    G=Q(g,scale*unit)
                    for radius,cap in ((0,b+K*a),(a,b),(A,b)):
                        side=sign*(m/f-x[r])-half+2*radius*(1-(1/D[i] if i==r else 0))
                        upper=side+cap*G
                        assert upper<0,(i,j,r,sign,float(upper))
                        safety=min(safety,-upper)
                    count+=1
            if j=='table': assert f==n and m==sum(x)
    Bcrit=-sum(t+a for t in x)/sum(abs(t+a) for t in x)
    assert 0<b==Bcrit<1
    print("blocks",n,"edges",len(seen),"side inequalities",count)
    print("radius",a,"sharp weight radius",b,"table margin 0")
    print("guaranteed reach",max(x)+half-a,">=",down(max(x)+half-a),"target",target)
    print("max placement radius",A,"reach there >=",down(max(x)+half-A))
    print("zero-shift weight radius",-sum(x)/sum(map(abs,x)),">=",down(-sum(x)/sum(map(abs,x))))
    print("side reserve >=",down(safety),"row reserve >=",down(min(gaps)))
    print("nominal reach",down(max(x)+half))
if __name__=='__main__':
    verify(100,Q(42,10000),Q(1,2200),Q(10450364339557,2500000000000),"")
    verify(1000,Q(86,10000),Q(1,2200),Q(48,5),"n1000/")
