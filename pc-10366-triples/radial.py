"""Exact scalar minorants in units of 10^-6. See proof.md, Sections 1-2."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, lcm
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'pc-10366'))
from certificate import NODES, add, at, columns, diff, integ, interval_test, mul, scale
from bounds import pi_check

PI0=F("3.14159265358")
PI1=F("3.14159265360")
ROWS=columns(NODES,0)
D0,R0,S0=ROWS[0]
P=scale(add(R0,[0]+S0),1/D0)

def on(f,l,u):
    # Shift and use the earlier rational half-line sign test.
    g=integ(f)
    return interval_test([sum(g[i]*comb(i,j)*l**(i-j) for i in range(j,len(g)))
                          for j in range(len(g))],u-l)

def tangent_checks():
    pi_check()
    n=on(diff(P),F(2),F(18))
    assert at(P,2)>0
    for lo,hi,k in [(2, 3,F('.68')),(3,F('3.14'),F('.81')),(F('3.14'),6,F('.83')),(6,18,F('.81'))]:
        for side in [1,2]:
            prev=[0]
            v=(1-k)*(2 if side==1 else 1)
            const=scale(R0 if side==1 else [0]+S0,1/D0)
            for i in range(len(ROWS)+1):
                d,g,h=ROWS[i] if i<len(ROWS) else (0,[0],[0])
                if side==1:
                    den=[ROWS[i-1][0] if i else 0,d]
                    num=[0]+g
                else:
                    den=[d]
                    num=[0]+h
                f=add(num,add(scale(mul(const,den),-1),scale(mul(P,prev),v)))
                n+=on(f,F(lo),F(hi))
                prev=den
            # One further coefficient is v P times the last denominator coefficient.
            assert all(c>=0 for c in prev)
    print('tangent and monotonicity tests, leaves',n,flush=True)

@lru_cache(None)
def exp_min(x):
    # Floor after each squaring. (1-x/2^32)^(2^32) <= exp(-x).
    b=10**32
    q=int(b*(1-x/2**32))
    assert q>0
    for j in range(32):
        q=q*q//b
    return F(q,b)

pd=lcm(*(v.denominator for v in P))
pc=[int(v*pd) for v in P]
def lower_poly(x):
    a,b=x.numerator,x.denominator
    t=pc[-1]
    m=1
    for v in pc[-2::-1]:
        m*=b
        t=a*t+m*v
    return F(t,pd*m)

def small_h(l,u):
    assert 2<=l<=u<=18
    k=F('.68') if l<3 else (F('.83') if l>=F('3.14') and u<=6 else F('.81'))
    w=F(1)
    for z in NODES:
        w*=max(F(0),l-z,z-u)**2
    return 10**6*k*exp_min(u)*w*lower_poly(l)/u

def deletion():
    # Equation (4) of the two-point proof and its gamma average up to x=2.
    assert F(68000,61)*(NODES[0]-2)**2>2700
    pts=[2+F(i,1000) for i in range(1141)]+[PI1]
    h=min(small_h(l,u) for l,u in zip(pts,pts[1:]))
    assert h>2700,int(h)
    print('loss for distance below 1 exceeds 2700')

if __name__=='__main__':
    assert __debug__
    tangent_checks()
    deletion()
