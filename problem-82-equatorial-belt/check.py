"""Uniform interval proof with integer-directed bounds and rational arithmetic. Python >=3.9."""
from math import isqrt
from fractions import Fraction as F

def need(q,why):
    if not q: raise ArithmeticError(why)
S=10**12
def up(q):return F(-((-q.numerator*S)//q.denominator),S)
def lowerroot(q):
    return F(isqrt((q.numerator*S*S)//q.denominator),S)
def upperroot(q):return lowerroot(q)+F(1,S)
# For x≥0, atan(x)=pi/2-atan(1/x) above 1. Below 1 use the
# half-angle identity to keep the argument below 0.415.
def alt(x,k):
    need(0<=x<F(1,2),'atan range')
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(k))
pi2=up(8*alt(F(1,5),13)-2*alt(F(1,239),4))
def atan_hi(x):
    if x>1:
        v=1/x
        y=v/(1+upperroot(1+v*v))
        return up(pi2-2*alt(y,10))
    y=up(x/(1+lowerroot(1+x*x)))
    return up(2*alt(y,11))
def series(x,k):
    # atanh(x)/x incl. x=0, positive tail
    y=x*x
    r=F(1,2*k+1)/(1-y)
    for i in range(k-1,-1,-1):r=up(F(1,2*i+1)+up(y*r))
    return r
def full(c):
    # D(c)=1-sum_{k>=1} 2c^(2k)/((2k-1)(2k+1)).
    y=c*c
    z=F(1);res=F(1)
    for j in range(1,27):
        z=F(int(S*z*y),S)
        res-=F(2,(2*j-1)*(2*j+1))*z
    return up(res)
def belt(l,r,v):
    # on [l,r] bound (max(c,v)-1)+s*w*angle+(1-c^2)atanh(cv)/c
    need(l<=r and 0<=l and r<=F(7,8),'interval')
    sh=upperroot(1-l*l);wh=upperroot(1-v*v)
    hi=F(0)
    if l<=v:hi=atan_hi(wh/(v*lowerroot(1-min(v,r)**2)))
    if r>=v:hi=max(hi,atan_hi(sh/(max(v,l)*lowerroot(1-v*v))))
    return up(max(r,v)-1+sh*wh*hi+(1-l*l)*v*series(r*v,6))
def verify(v,eta,factor,goal):
    # surplus demand eta/(1-eta). All values handled as rationals.
    demand=eta/(1-eta)
    def test(l,r,depth):
        nonlocal leaves,low
        da=belt(l,r,v);db=factor*full(l)
        need(da>0 and db>0,'invalid denominator')
        q=(1-r)/da+(1-r*v)/db
        if q>=goal:
            leaves+=1;low=min(low,q)
        else:
            need(depth<18,'unproved interval '+str((l,r,q)))
            t=(l+r)/2
            test(l,t,depth+1);test(t,r,depth+1)
    leaves=0;low=F(10)
    test(F(0),F(7,8),0)
    for l,r in [(F(7,8),F(9,10)),(F(9,10),F(1))]:
        low=min(low,(2-r*(1+v))/full(l))
    need(low>=goal>demand,'coverage')
    print('belt',v,'efficiency',eta,'factor',factor,'intervals',leaves+2,'certified lower bound',goal,'>',demand)
def small():
    h=F(1,8); b=F(1,36)
    i=h-3*h**2/2+h**3/2
    j=h**2/2-h**3+3*h**4/8
    beta=2*j/i
    need(beta==F(13,112) and 0<beta<h,'quadrature')
    gap=(1-b)*(h/2*(1+2*b/3)-4*b*b*(2*h-beta)**2)
    delta=(1-b)*(1+b/3+b*b/(5*(1-b)))-2*gap
    need(delta==F(4979921,5806080) and delta<F(34,33)*F(5,6),'small bias')
    print('small bias',delta,'<',F(34,33)*F(5,6))
if __name__=='__main__':
    small()
    verify(F(1,5),F(2,3),1,F(2001,1000))
    verify(F(1,3),F(33,50),F(7,8),F(39,20))
