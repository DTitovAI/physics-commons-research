"""Second arithmetic check of F3-F7. Exact fractions and alternate mesh, gains and tails."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Use Python without -O")
scale=10**19

def upper(x):
    return F(-((-x.numerator*scale)//x.denominator),scale)

def rad(x):
    assert x>=0
    s=F(1+isqrt(int(x*scale*scale)),scale)
    assert s*s>x
    return s

@lru_cache(None)
def tail(t,r):
    assert 0<t<r
    # inverse of the series through degree 70
    s=F(1)
    for i in range(70,0,-1):
        s=1+s*F(t,2*i)
    # evaluate geometric remainders via Horner, moments by expanding (s-2)^2
    def moment(i):
        return F(factorial(i+3)-4*factorial(i+2)+4*factorial(i+1),2)
    def cost(k):
        value=moment(k+1)/(r-t)
        for i in range(k,-1,-1):
            value=(moment(i)+value)/r
        return value
    return upper(1/s),upper(min(map(cost,range(17))))

def charges(triplet,vv,perp,saving):
    h,t,r=triplet
    u=F(h,100)
    assert u>0
    middle=vv/(8*u)-u
    ell=upper(middle+rad(middle**2+3*perp/4))
    assert ell>0 and ell**2>=2*middle*ell+3*perp/4
    tail_bound,series=tail(t,r)
    constant=(vv/2+perp+8*u*u-saving/4)*series/ell
    assert constant>=0
    return u,r*ell,upper(ell*tail_bound),upper(constant)

def check(block,p,noise,a,gain,target):
    steps=2048
    H=(p+noise)**2+(p+noise)/3
    y=g=score=F(0)
    pointer=0
    for i in range(steps):
        while i>=4*block[pointer][0]:
            pointer+=1
        _,mass,kin,rx=block[pointer]
        left,right=F(i,steps)**2,F(i+1,steps)**2
        lo,hi=p+noise*left,p+noise*right
        q=1/(1-2*a*right/3)
        bottom=lo/q
        delta=F(0) if a else (p/hi)**3
        factor=2*hi**2*(right-left)
        w=charges(mass,F(1),F(0),4*delta/3)
        k=charges(kin,q/5,q*F(4,45),8*delta/315)
        x=charges(rx,p/bottom,noise*right/bottom,4*delta/3)
        top=y
        cap=g
        for trial in range(40):
            Y=top/bottom
            S=2*(q-1)*(q+1)+cap/bottom**2+4*Y+8*a*right*H/lo
            excess=rad(6*S+24*rad(2*Y))
            def charge(b):
                return factor*(b[0]*S+b[1]*Y+b[2]*excess+b[3])
            yend=upper(y+charge(w))
            gend=upper(g+2*charge(k))
            if yend<top and gend<cap:
                score=upper(score+charge(x))
                y,g=yend,gend
                break
            top=max(top,yend+F(1,10**15))
            cap=max(cap,gend+F(1,10**15))
        else:
            raise AssertionError(i)
    j=score+noise
    # apply the gain by direct quadratic expansion
    d=p*(1-gain)**2+gain*score+2*noise*gain**2
    d+=2*a*(1-gain)*max(F(0),gain*H-p*F(97,300))
    loss=2*a/3
    assert 0<=loss<1
    # exponential upper bound with a geometric remainder from degree four
    density=sum(loss**k/factorial(k) for k in range(4))+loss**4/(24*(1-loss/5))
    assert d>0 and 0<gain<1
    assert (p/(density*upper(d)))**100>2**target
    print('slabs',steps,'gain',gain,'j <=',j,'distortion <=',upper(d),'verified',target,'/100')

if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('witness.json').read_text())
    for grid,parameters in zip(data,[('0.064','.001','0','.964',458),
                                ('0.036','.0001','0','.993',697),
                                ('0.050','.001','.05','.952',409),
                                ('0.025','.0001','.05','.990',633)]):
        check(grid,*map(F,parameters[:-1]),parameters[-1])
    assert len(data)==4
