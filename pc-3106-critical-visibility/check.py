"""Independent-of-libraries interval certificate. Run with python3 -I -B check.py."""
from math import comb
from functools import lru_cache
from fractions import Fraction as F
from itertools import product

assert __debug__
BITS=240
Q=1<<BITS
D=44
class I:
    """Outward-rounded numbers in units of 1/Q."""
    __slots__=('l','h')
    def __init__(self,l,h):
        assert l<=h
        self.l,self.h=l,h
    def __add__(x,y):
        y=iv(y)
        return I(x.l+y.l,x.h+y.h)
    __radd__=__add__
    def __neg__(x):return I(-x.h,-x.l)
    def __sub__(x,y):return x+-iv(y)
    def __rsub__(x,y):return -x+iv(y)
    def __mul__(x,y):
        if type(y) is int:
            return I(x.l*y,x.h*y) if y>=0 else I(x.h*y,x.l*y)
        y=iv(y)
        z=x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h
        return I(min(z)//Q,-((-max(z))//Q))
    __rmul__=__mul__
    def __truediv__(x,y):
        if type(y) is int and y>0:return I(x.l//y,-((-x.h)//y))
        y=iv(y)
        assert y.l>0
        return x*I(Q*Q//y.h,-((-Q*Q)//y.l))
    def __rtruediv__(x,y):return iv(y)/x
    def __pow__(x,n):
        assert type(n) is int and n>=0
        a=iv(1)
        while n:
            if n&1:a=a*x
            x=x*x
            n//=2
        return a
    def __lt__(x,y):return x.h<iv(y).l
    def __gt__(x,y):return x.l>iv(y).h
    def __str__(x):
        # Exact decimal endpoints, rounded outward for display.
        def dec(n):
            a,b=divmod(abs(n),10**21)
            return ('-' if n<0 else '')+str(a)+'.'+str(b).zfill(21)
        return '['+dec(x.l*10**21//Q)+', '+dec(-((-x.h*10**21)//Q))+']' 
def iv(x):
    if isinstance(x,I):return x
    if type(x) is int:return I(Q*x,Q*x)
    y=F(x)*Q
    return I(y.numerator//y.denominator,-((-y.numerator)//y.denominator))
def sym(y):
    a=iv(y).h
    return I(-a,a)
def series(z):
    # z in [0,1/3] before rounding, the first omitted power is 129.
    s=iv(0)
    zz=z*z
    for i in range(64):
        s+=z/(2*i+1)
        z=z*zz
    return 2*s+I(0,iv(F(3,3**129)).h)
LN2=series(iv(1)/3)
@lru_cache(None)
def ilog(n):
    assert n>0
    h=n.bit_length()-1
    return (h-BITS)*LN2+series(iv(n-(1<<h))/(n+(1<<h)))
def log(x):
    return I(ilog(x.l).l,ilog(x.h).h)
def g(x):
    return x*log(x)+(1-x)*log(1-x)
def info(c,t):
    return (g(c)+g(c+2*t)-2*g(c+t))/(2*LN2)
def pq(k):
    p=iv(1)/(1<<k)
    return p,1-p
def certify_base(k,n):
    p,q=pq(k)
    x=q**n
    t=p/17
    ans=k*((1-x)/17+t*t*(1-x*x)/(1-q*q)/(2*LN2))
    return ans+I(0,(2*k*t**3/(1-q**3)).h)
@lru_cache(None)
def moments(k,length):
    # Sums of (q^j - m)^r for j=0,...,length-1.
    p,q=pq(k)
    a=q**(length-1)
    m=(1+a)/2
    powers=[(-m)**r for r in range(D+1)]
    geo=[iv(length)]+[(1-q**(r*length))/(1-q**r) for r in range(1,D+1)]
    M=[sum(comb(r,i)*powers[r-i]*geo[i] for i in range(r+1)) for r in range(D+1)]
    return a,m,M
def block(u,v,k,length):
    # Sum (u+v q^j) log(u+v q^j).
    a,m,M=moments(k,length)
    z=u+v*m
    w=v/z
    assert z>0 and z<2 and max(abs(w.l),abs(w.h))*(Q-a.l)*2<Q*Q
    lp=log(z)
    ans=length*lp+(lp+1)*w*M[1]
    power=w
    for r in range(2,D+1):
        power=power*(-w)
        ans-=power*M[r]/(r*(r-1))
    return z*(ans+sym(iv(2*length)/4**(D+1)))
def summed(k,n,c,bias,a):
    p,q=pq(k)
    h=1<<(k-1)
    z=iv(1)
    step=q**h
    S=n*g(c)
    for lo in range(0,n,h):
        size=min(h,n-lo)
        for l,coef in [(2,1),(1,-2)]:
            u=c+l*bias
            v=l*a*p*z
            S+=coef*(block(u,v,k,size)+block(1-u,-v,k,size))
        z*=step
    return k*S/(2*LN2)
def infinite(k,c,a):
    p,q=pq(k)
    n=30*(1<<k)
    S=summed(k,n,c,iv(0),a)
    tail=2*k*(a*p)**2*q**(2*n)/(c*(1-q*q))
    return S+I(0,tail.h)
def pars(eta):
    eta=iv(eta)
    return (1-eta)/17,eta/4
def bounds(k,lo,hi,eta,upper):
    # Uniform for all lo <= N <= hi. None stands for no upper endpoint.
    a,b=pars(eta)
    p,q=pq(k)
    j=lo if upper else hi
    x=q**(j-1) if j else iv(0)
    c=b*(1-x)
    n=hi if upper else lo
    if not n:return infinite(k,c,a)+2*k*b
    return summed(k,n,c,b*p*x,a)
def test(k,lo,hi,eta,upper):
    f=bounds(k,lo,hi,eta,upper)
    print(k,lo,hi,eta,'upper' if upper else 'lower',f-1,flush=True)
    assert (f<1 if upper else f>1)
def data():
    # Direct enumeration checks the channel conditional half-difference.
    for n,k in [(1,1),(2,3),(3,2),(4,2)]:
        p=F(1,2**k)
        q=1-p
        a,b=F(3,68),F(1,16)
        for i in range(n):
            num=[0,0]
            for bits in product((0,1),repeat=n*k):
                first=next((j for j in range(n) if all(bits[j*k:(j+1)*k])),None)
                num[bits[i*k]]+=b*(first!=None)+a*(first==i)
            m=b*(1-q**n)+a*p*q**i
            h=b*p*q**(n-1)+a*p*q**i
            assert num==[(m-h)*2**(n*k-1),(m+h)*2**(n*k-1)]
def crossing():
    p,q=pq(18)
    assert q**1649999<iv('.00186')
    assert (1-iv('4.21e-9'))*p*q**(2*(1<<18))/17>iv('30e-9')
    assert p*iv('.00186')*(iv(1)/17+iv('1.06e-9'))<iv('.421e-9')
    assert 18*info(iv('.79e-9'),iv('.421e-9'))<iv('2e-9')
    p,q=pq(19)
    assert q**1649999<iv('.0431') and q**1800000>iv('.0322')
    assert (1-iv('4.21e-9'))*p*iv('.0322')/17>iv('3.60e-9')
    assert p*(iv(1)/17+iv('1.06e-9'))<iv('113e-9')
    assert 19*info(iv('1.06e-9'),iv('3.60e-9'))>iv('43e-9')
    def L(c,t):
        return (log(1+t*t/(c*(c+2*t)))-log(1+t*t/((1-c)*(1-c-2*t))))/(2*LN2)
    assert L(iv('1.06e-9'),iv('30e-9'))>iv('1.8')
    assert L(iv('.76e-9'),iv('113e-9'))<iv('3.2')
    assert iv('.25e-15')+iv('1.05e-9')*p*iv('.0431')<iv('.337e-15')
    assert 18*2**19*iv('1.8')*iv('.24e-15')>iv('4e-9')
    assert 19*1800000*iv('3.2')*iv('.337e-15')<iv('37e-9')
    assert 38*(iv('1e-15')/17+1800000*(iv('1e-15')/2**20+iv('1.05e-9')/2**36))<iv('0.01e-9')
    print('Discrete single-crossing bounds verified')
def verify():
    data()
    crossing()
    for eta,up in [('1.05e-15',False),('1.06e-15',True)]:test(18,757692,757692,eta,up)
    for k,n,up in [(17,1980000,True),(18,757691,True),(18,757692,False),
                   (19,1170000,True),(20,1980000,True),(21,2750000,True)]:
        z=certify_base(k,n)
        print('clean',k,n,z-1)
        assert z<1 if up else z>1
        if n==757692:assert z>iv('1.00000004752') and z<iv('1.00000004754')
    # Middle intervals, including two individual adjacent crossover points.
    for lo,hi,eta,win in [(1170000,1500000,'3.1e-9',18),
                        (1500000,1650000,'3.62e-9',18),
                        (1712380,1712380,'3.75281244e-9',18),
                        (1712381,1712381,'3.752814e-9',19)]:
        for k in (18,19):test(k,lo,hi,eta,k!=win)
    for k in (18,19):
        for eta,up in [('3.2e-9',False),('4.2e-9',True)]:test(k,1650000,1800000,eta,up)
    for lo,hi,eta,ks in [(1800000,1980000,'3.84e-9',(18,)),
                         (1980000,2750000,'4.1e-9',(17,18,20)),
                         (2750000,None,'4.8e-9',(17,18,20))]:
        test(19,lo,hi,eta,False)
        for k in ks:test(k,lo,hi,eta,True)
    a,b=pars('4.8e-9')
    assert 27**2*iv(1)/2**27/(256*16*b*(2-iv(1)/2**27))<iv('0.56')
    for k in range(21,27):
        z=infinite(k,b*16/k,a)+2*k*b
        print('large k',k,z-1)
        assert z<1
    for eta,up in [('4.942158e-9',False),('4.942160e-9',True)]:
        a,b=pars(eta)
        z=infinite(19,b,a)
        print('limit',eta,z-1)
        assert z<1 if up else z>1
    print('PASS')
if __name__=='__main__':verify()
