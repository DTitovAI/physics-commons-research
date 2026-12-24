"""Check the indexing and accumulation bounds. No Wilson data are fitted."""
import json
from math import log, sqrt
count=stages=0
for J in [8,13,32,128,1024]:
    for n in sorted(set(range(4,258))|{2**k+i for k in range(9,61) for i in (-1,0,1)}):
        for m in (n,n+1,n*10000):
            # Smallest eligible periods, including odd cases.
            dx=max(3,(m+1)//2,n+1)
            dt=max(3,(m+1)//2)
            h=n//2
            assert 2*n<=10*(h-1)
            costs=[]
            while h>=J:
                assert h+1<dx
                r=1<<((h//J).bit_length()-1)
                assert r+1<dt and r*J<=h<2*r*J
                costs.append((sqrt(r*log(2*r)), h*(m/r+log(2*r))))
                dx,dt=dt,dx
                h=r
            terminal=J*m
            y=sqrt(terminal)
            for e,v in reversed(costs):
                y=e+sqrt(y*y+v)
            es=sum(e for e,v in costs)
            vs=sum(v for e,v in costs)
            assert y<=(es+sqrt(terminal+vs))*(1+1e-12)
            assert es<=3*sqrt(m*log(2+n)/J)
            assert vs<=6*J*m*log(2+n)
            count+=1
            stages+=len(costs)
# At full winding the two half arcs must each be shorter than one period.
arcs=0
for s in range(3,501):
    L=2*s
    for d in (1,s-1,s,s+1,L):
        assert min(L,s)*2>=d and s<L
        assert max(d,s)*log(2+min(d,s))<=L*log(2+L)
        arcs+=2
print(json.dumps(dict(length_cases=count,stages=stages,half_arcs=arcs),sort_keys=True))
