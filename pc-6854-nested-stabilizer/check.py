"""Finite consistency checks for PC-6854, standard library only."""
from itertools import product
from math import comb
from fractions import Fraction as F

def count_bounds():
    assert 67**8<2*64**8
    for n in range(256,513):
        m=n+1
        vol=sum(comb(m,w)*3**w for w in range(m//16+1))
        assert vol*vol < (1<<m)
        assert (16*(100*m*m+1)*vol)**2 < 1<<(2*n-2)
        assert (16*(100*m*m+1))**2 * (1<<m) < 1<<(2*n-2)
        assert (m+1)**4 < 2*m**4
        assert 16 * (m//16 + 1)>m
        assert 2*(m//32) < (m//16 + 1)
    print('Volume, stage, ratio and distance checks: 257 stages')

# Phase-free Pauli strings as binary (X,Z) masks.
def sym(a,b):
    x,z=a
    t,w=b
    return bin((x&w)^(z&t)).count('1')%2

def tiny():
    # The uniform [[2,1]] code has one nonzero unsigned check.
    # For every two-wire normalizer candidate the favourable count
    # must be 6 of 15. Append a |0> and test fixed prefixes on 3 wires.
    stabs=list(product(range(4),repeat=2))[1:]
    assert all(sum(sym(a,g)==0 and a!=g for g in stabs)==6 for a in stabs)
    def h(a):
        x,z=a
        return (x^((x^z)&1),z^((x^z)&1))
    def s(a):
        x,z=a
        return (x,z^(x&2))
    def cx(a):
        x,z=a
        return (x^((x&1)<<2),z^((z&4)>>2))
    def cy(a):
        x,z=a
        return (x^((x&4)>>1),z^((z&2)<<1))
    P=list(product(range(8),repeat=2))[1:]
    inv=[]
    tests=0
    for step in [None,cx,s,h,cy,cx]:
        if step: inv.insert(0,step)
        for a in P:
            b=a
            for g in inv:
                b=g(b)
            x,z=b
            r=(x&3,z&3)
            count=sum(not (x&4) and r!=(0,0) and r!=q and not sym(q,r) for q in stabs)
            actual=0
            for q in stabs:
                v,w=q,(0,4)
                for f in reversed(inv):
                    v,w=f(v),f(w)
                if sym(a,v)==sym(a,w)==0 and a not in (v,w,(v[0]^w[0],v[1]^w[1])):
                    actual+=1
            assert count==actual and F(actual,len(stabs))<=F(1,2)
            tests+=1
    print('Small prefix pullbacks against all one-generator codes:',tests)

def tiling():
    # Angles in units of pi/2. The list records the corner after each edge.
    corners=[1]*5
    for _ in range(8):
        old=len(corners)
        layer=[]
        for angle in corners:
            layer.append(2)
            if angle==1: layer.append(3)
        assert sum(layer)==2*old+3*corners.count(1)
        assert sum(layer)+2*len(layer)+old==5*len(layer)
        corners=[a for outward in layer for a in ([1]*(outward-1)+[2])]
    print('Outer edges after eight coronae:',len(corners))
    paths=0
    for cells in range(3,15):
        for a,b in product(range(cells),repeat=2):
            if a==b: continue
            length=(b-a)%cells
            for c,t in product(range(2),repeat=2):
                # Amplitude counts from contracted copy, identity and XOR.
                amp={0:1-c,1:c}
                for _ in range(length-1):
                    amp={j:sum(amp[i]*(i==j) for i in (0,1)) for j in (0,1)}
                out=[sum(amp[i]*((t^i)==j) for i in (0,1)) for j in (0,1)]
                assert out==[int((t^c)==j) for j in (0,1)]
                paths+=1
    print('Cycle routing truth-table entries:',paths)

if __name__=='__main__':
    count_bounds()
    tiny()
    tiling()
