"""Exact controls for the scope and the use of the half extraction."""
from fractions import Fraction as F
from itertools import combinations
from math import prod
if not __debug__:raise RuntimeError('Run without -O')

def check():
    H=((45,11,10),(45,44,34),(45,44,37))
    p=sum(H,())
    a,b,c,d,e,f,g,h,i=sorted(p,reverse=True)
    for u,v in [(g,f),(f,g)]:
        X,Y,Z=2*i,2*u,2*d
        A,B,C=h-a,v-b,e-c
        lead=(X,X*Y-A*A,X*Y*Z+2*A*B*C-X*C*C-Y*B*B-Z*A*A)
        assert min(lead)>0
        print('APPT leading minors',lead)
    levels=[F(sum(t),3) for t in H]
    assert levels==[22,41,42] and max(levels)*5>min(levels)*6
    assert sum(x-t[2] for x,t in zip(levels,H))==24
    assert 8*sum(x*x for x in p)>sum(p)**2
    edges=[]
    for t,mean in zip(H,levels):
        ev=[v-mean for v in t]
        det=prod(ev)
        s=sum(x*x for x in ev)/2
        squares=(s/3-1,s/3,s/3+1)
        assert 0<det**2<4*prod(squares) and min(squares)>0
        assert all(x**3-s*x-det==0 for x in ev)
        edges.append(squares)
        print('Squared magnitudes times 3 and centered determinant',
              [int(3*z) for z in squares],int(det))
    assert len(set(sum(edges,())))==9
    assert min(edges[0])*4>levels[0]**2
    residual=[t-6 for t in levels]
    assert residual==[16,35,36]
    for r,z in enumerate(edges):
        assert max(z)*(1 if not r else 4)<min(residual[r]**2,residual[r-1]*residual[r-2])
    print('Flat and original pairs fail. Half followed by equal row shares succeeds.')
    # In the bias rule each row has normalized cost at most one.
    # At the cap, the raised cross consumes exactly the permitted extra.
    gamma=F(7,6);eta=F(1,2);cap=F(7,8)
    assert eta+(1-eta)*cap/gamma==cap
    assert eta+(1-eta)/gamma<1  # wrong if the cap is removed
    # Same rank-eight spectrum. Traces over the second system for
    # the complements of the maximally entangled and product vectors.
    for v,expected in [((1,1,1),[F(8,3)]*3),((1,0,0),[2,3,3])]:
        norm=sum(x*x for x in v)
        marginal=[3-F(x*x,norm) for x in v]
        assert marginal==expected and sum(marginal)==8
    print('The reduced eigenvalues distinguish the two rank-eight orientations.')
if __name__=='__main__':check()
