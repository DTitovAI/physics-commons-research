"""PC-91453. Outward fixed-point interval certificate, pure Python 3."""
if not __debug__: raise RuntimeError("Run without optimization, assertions are required.")
from fractions import Fraction as Q

U = 10**30
K = 16

class I:
    def __init__(self, a, b=None):
        self.lo, self.hi = a, a if b is None else b
    def __neg__(s):
        return I(-s.hi,-s.lo)
    def __add__(s,x):
        x=box(x)
        return I(s.lo+x.lo,s.hi+x.hi)
    __radd__=__add__
    def __sub__(s,x): return s+(-x)
    def __rsub__(s,x): return x+(-s)
    def __mul__(s,x):
        x=box(x)
        v=[i*j for i in (s.lo,s.hi) for j in (x.lo,x.hi)]
        return I(min(v)//U,-((-max(v))//U))
    __rmul__=__mul__
    def __truediv__(s,x):
        x=box(x)
        assert x.lo>0
        return s*I(U*U//x.hi,-((-U*U)//x.lo))
    def __rtruediv__(s,x): return box(x)/s
    def __pow__(s,n):
        assert isinstance(n,int) and n>=0
        out=box(1)
        for _ in range(n): out=out*s
        return out

def box(x):
    if isinstance(x,I): return x
    assert type(x)==int
    return I(U*x)

def mul(a,b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(K+1)]
def plus(a,b): return [u+v for u,v in zip(a,b)]
def minus(a,b): return [u-v for u,v in zip(a,b)]
def shift(a): return [box(0)]+a[:-1]
def scale(t,a): return [t*x for x in a]

def coeffs(r):
    s=1-r
    L=range(K+1)
    ar=[r/(i+r) for i in L]
    ass=[box(1)]+[s/(i+s) for i in range(1,K+1)]
    b=[box(1)/(i+1) for i in L]
    h=[box(i*(i+2))/(3*(i+1)) for i in L]
    t=[-i/((i+1)*(i+r)) for i in L]
    v=[-i*(i**3+3*i**2*r+2*i*i+5*i*r+r)/(3*(i+1)*(i+r)**2) for i in L]
    asp=[box(0)]+[i*(i*i-1+3*s*(i+1))/(3*r*(i+s)**2) for i in range(1,K+1)]
    bb=mul(b,b)
    base=mul(ar,ass)
    den=minus(base,scale(r*s,shift(bb)))
    num=mul(b,base)
    num=plus(num,scale(1/r,mul(minus(mul(h,t),mul(b,v)),ass)))
    num=minus(num,mul(mul(b,ar),asp))
    num=plus(num,shift(mul(bb,plus(scale(r*s,b),h))))
    # The constant coefficient of den and of num is exactly one.
    den[0]=box(1)
    dd=mul(den,den)
    out=[box(1)]
    for i in range(1,K+1):
        out.append(num[i]-sum(dd[j]*out[i-j] for j in range(1,i+1)))
    return out[1:]

def tail(x):
    m=K+1
    # 18 sum_{l >= m} l^3 x^l
    a=1-x
    return 18*x**m*(m**3/a+3*m*m*x/a**2+3*m*x*(1+x)/a**3+x*(1+4*x+x*x)/a**4)

def totals(lo,hi):
    r=I(int(lo*U),-int((-hi*U)//1))
    cs=[max(Q(0),Q(e.hi,U)) for e in coeffs(r)]
    d=Q(14,25)
    # Extra diagonal slope, with the removable endpoint r=1 included.
    t=hi*hi
    delta=2*d*(1-t)*(3-t)/((3-d)*(2*(3+t)+(1-d)*(1-t)*(3-t)))
    def chk(x,b,c):
        return sum(h*x**i*(c(i) if i>1 else b) for i,h in enumerate(cs,1))+tail(x)
    a=chk(d*d,Q(39,11)**3/(27*Q(14,11)**2),lambda i:2*i-1)
    b=chk(Q(9,25),4*(4-delta)**3/243,lambda i:2*i-1-delta)-delta
    c=chk(Q(1,4),2,lambda i:3*i-1)
    return a,b,c
def certify():
    todo=[(Q(1,2),Q(1))]
    passed=0
    worst=[Q(0)]*3
    while todo:
        a,b=todo.pop()
        tests=totals(a,b)
        if max(tests)<Q(999,1000):
            worst=list(map(max,worst,tests))
            passed+=1
        else:
            assert b-a>Q(1,2**22),(a,b,[float(k) for k in tests])
            m=(a+b)/2
            todo.extend([(a,m),(m,b)])
    print('Reflection pairs through',K,'and geometric cubic tail')
    print('Closed subintervals certified:',passed)
    print('Global upper bounds rounded up in millionths:',[-((-w*10**6)//1) for w in worst])
    print('All three bounds strictly below 999/1000.')
if __name__=='__main__': certify()
