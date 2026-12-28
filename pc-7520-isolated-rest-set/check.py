"""Finite diagnostics only. No part of the geometric argument is proved by sampling."""
from itertools import product
from collections import defaultdict

def clip(x,n):
    return min(n,max(-n,x))

def check():
    tested = 0
    # On a common periodic limiting orbit, endpoints of different colors
    # have disjoint phases. Enumerate all start and end encounters.
    for period in range(4,22):
        for red,blue in product(range(1,4*period,3),range(1,4*period,4)):
            for phase in range(1,period):
                if {0,red%period}&{phase,(phase+blue)%period}:
                    continue
                ins = [(0,j) for j in range(1,blue) if (phase+j)%period==0]
                ins += [(i,0) for i in range(1,red) if (i-phase)%period==0]
                outs = [(red,j) for j in range(1,blue) if (phase+j-red)%period==0]
                outs += [(i,blue) for i in range(1,red) if (i-phase-blue)%period==0]
                got=defaultdict(int)
                for i,j in ins:
                    d=min(red-i,blue-j)
                    u,v=i+d,j+d
                    assert d>0 and min(u,v)==d
                    got[u,v]+=1
                assert got=={t:1 for t in outs}
                tested+=1
    print("Disjoint-color periodic rectangles including repeated passages:",tested)
    samples=[-(10**65),-107,-2,0,1,121,10**65]
    total=0
    for a,b,c,s,t,n in product(samples,samples,samples,range(-2,3),range(-2,3),(0,1,17,10**73)):
        raw=a-b+c+s-a+t
        truncated=clip(a,n)-clip(b,n)+clip(c+s,n)-clip(a-t,n)
        assert abs(truncated)<=abs(raw)+2*(abs(s)+abs(t))
        total+=1
    print("Two long flights with seam offsets and symmetric clipping:",total)
    # Independent clipping has no bound in terms of a raw unpaired sum.
    for n in (10,1000,10**30):
        assert sum((n,n,-2*n))==0
        assert sum(clip(x,n) for x in (n,n,-2*n))==n
    print("Unmatched three-term countercheck passed")
if __name__=="__main__":
    check()
