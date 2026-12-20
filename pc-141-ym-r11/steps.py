"""Upper bounds by rational, directed rounding only. No estimates of the actual Yang-Mills Z."""
from fractions import Fraction as F
from math import isqrt
from decimal import Decimal,localcontext
ONE=F(1)
S=1<<100
def up(x):
    return F(-(-x*S//1),S)
def hi_root(x):
    # least grid point with its eighth power >= x
    a,b=0,S
    while b-a>1:
        t=(a+b)//2
        if t**8*x.denominator>=S**8*x.numerator:b=t
        else:a=t
    assert F(b,S)**8>=x
    return F(b,S)
def one_cube(A,diagnostics=False,levels=8):
    h=F(0)
    maxr=F(0)
    assert levels in (1,2,4,8)
    for k in range(2*levels,4*levels):
        t=F(k,levels);w=t+F(1,levels)
        for i in range(4):
            v=w**i*t**(3-i)
            d=v*(A+h)/16
            assert 0<d<F(1,7)
            # increasing inverse of r-r^2
            u=1-4*d
            r=F(S-isqrt((S*S*u.numerator)//u.denominator),2*S)
            assert r-r*r>=d and 0<r<F(1,5)
            maxr=max(maxr,r)
            s=hi_root(r)
            assert s**8<F(1,5)
            h=up(h+F(16,v)*(s**int(8*t)/t-s**int(8*w)/w))
    if diagnostics:print('max R bound',float(maxr))
    return 16*h
if __name__=='__main__':
    # -log(.97) <= .03 + (.03)^2/(2*(1-.03))
    q=F(97,100); A=F(61,2000)
    assert 1-q+(1-q)**2/(2*q)<A
    print('A_0 cap',float(A))
    for j in range(1,25):
        old=A
        A=one_cube(A,j==1)
        print('scale',j,'A <=',float(A),'exact numerator on 2^-100 grid',int(A*S))
        assert A<old
        if A<=F(1,2048):break
    assert A<=F(1,2048)
    assert j==8 and A<=F(1,200000)
    # Bound the tail starting at term 21 by a geometric progression of ratio 5/22.
    from math import factorial
    def Sx(x,n):
        return sum(F(x**i,factorial(i)) for i in range(n+1))
    e5upper=Sx(5,20)+F(5**21,factorial(21))/(1-F(5,22))
    assert 960*A*e5upper<1
    assert F(61,2000)**2*e5upper<1
    y=F(1,600); example=(1+y**16)/(1+y)**16
    assert F(97,100)<example<F(67,68)
    print('two-level example',float(example))
    def rho(n):
        return F(40**(n+1),factorial(n+1))*F(n+2,n+2-40)/Sx(40,n)
    for N in [8,16,32,64,128,256,512,1024,4096]:
        n=40
        while 96*N**4*rho(n)>F(1,10000):n+=1
        print('N',N,'degree',n,'budget <=',float(96*N**4*rho(n)))
