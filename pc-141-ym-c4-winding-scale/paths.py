"""Enumerate edge sets at both ends of fans, including a circular seam."""
from collections import Counter
from fractions import Fraction
import json

def edges(m,r,d,D,reverse=False):
    y,t=(m if reverse else 0),0
    v=-1 if reverse else 1
    j=abs(d)
    sign=1 if d>=0 else -1
    out=[]
    k=1
    while k<r:
        assert (y,t)==((m-k+1 if reverse else k-1),sign*(j%k))
        for u in range(k):
            if j&k and u==j%k:
                h=min(y,m-y)
                assert h==k-1+(j%k) and h<m
                for z in range(k):
                    tn=t+sign
                    out.append((('t',y,min(t,tn)%D),k))
                    t=tn
            yn=y+v
            out.append((('y',min(y,yn),t%D),k))
            y=yn
        k*=2
    assert t==d and min(y,m-y)==r-1
    return out

n=labels=0
largest=Fraction(0)
for r in [1,2,4,8,16,32,64,128]:
    for m in (8*r,8*r+1):
        D=(m+1)//2
        cache={}
        for d in range(1-r,r):
            e=edges(m,r,d,D)+edges(m,r,d,D,True)
            e += [(('y',y,d%D),0) for y in range(r-1,m-r+1)]
            assert len(e)==len(set(x for x,k in e))==m+2*abs(d)
            cache[d]=e
        for a in range(r):
            counts=Counter()
            stage={}
            for d in range(-a,r-a):
                for x,k in cache[d]:
                    assert stage.setdefault(x,k)==k
                    counts[x]+=1
                labels+=1
            assert all((v==1 if stage[x]==0 else v*stage[x]<=2*r)
                       for x,v in counts.items())
            energy=Fraction(sum(v*v for v in counts.values()),r*r)
            assert energy<=8*(r.bit_length()-1)+Fraction(m,r)
            largest=max(largest,energy)
            n+=1
print(json.dumps(dict(anchors=n,paths=labels,max_r=r,largest_energy=str(largest)),sort_keys=True))
