"""Exact controls for the geometric cancellation and endpoint sign tests.
No external data. The infinite estimates remain in the proofs."""
from fractions import Fraction as F
from collections import defaultdict
from math import isqrt

def norm(i,j):return i*i+i*j+j*j

# Barycentric lattice axes (1,0),(1/2,sqrt(3)/2).
# Integrate occupancy in the up-pointing triangle over a whole segment.
def up(i,j):
    cuts={F(0),F(1)}
    for m in (i,j,i+j):
        cuts.update(F(k,abs(m)) for k in range(1,abs(m)))
    total=0
    for a,b in zip(sorted(cuts),sorted(cuts)[1:]):
        t=(a+b)/2
        x=t*i%1
        y=t*j%1
        if x==0 or y==0 or x+y==1:
            weight=F(1,2)
        else:
            weight=int(x+y<1)
        total+=weight*(b-a)
    return total

def check():
    shells=defaultdict(list)
    for i in range(-28,29):
        for j in range(-28,29):
            n=norm(i,j)
            if 0<n<=400:
                shells[n].append((i,j))
    assert isqrt(400*4//3)<28
    total=0
    for n,v in shells.items():
        xx=xy=yy=F(0)
        for i,j in v:
            c=up(i,j)
            assert c+up(-i,-j)==1
            xx+=c*(2*i+j)**2/4
            xy+=c*(2*i+j)*j/4
            yy+=c*3*j*j/4
            total+=1
        assert xy==0 and xx==yy==F(n*len(v),4)
    assert up(1,0)==up(0,-1)==up(7,-7)==F(1,2)
    print('Exact segment weights and second moments:',total,'vectors,',len(shells),'shells')
    # Take derivatives at distances 1 and 2 as 2 and -1.
    # The pressure vanishes. Omitting the second shell breaks cancellation.
    assert 2*len(shells[1])-2*len(shells[4])==0 and len(shells[1])>0
    print('Two-radius pressure cancellation and single-radius negative control passed')
    for d in (2,3):
        # c=(-1,-1,c3), rates=(1,2,4), an ordered example
        m=4**d+2**d
        for shift in (-1,0,1):
            c=(-1,-1,m+shift)
            rates=(1,2,4)
            assert sum(c)>0 and sum(x*y for x,y in zip(c,rates))>0
            assert sum(F(x,y**d) for x,y in zip(c,rates))==F(shift,4**d)
        # For Morse use exp(alpha)=2**(d+1) and factor out alpha^(-d).
        k=2**(d+1)
        assert F(k*k,2**d)-2*k==0
        print('dimension',d,'ordered sum at and across threshold, Morse exp(alpha) =',k)
if __name__=='__main__':
    if not __debug__:raise RuntimeError("assertions required")
    check()
