"""Exact arithmetic. Neither part is needed as an oracle in the proof."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as families
from math import comb, factorial, gcd
from functools import reduce

def log_lower(x):
    t = (x-1)/(x+1)
    return 2*sum(t**(2*j+1)/(2*j+1) for j in range(6))

def constants():
    c, R = F(11,20), F(3,10)
    b0, T0 = F(167,200), F(49,50)
    assert R < c and 2*c*c < 1 and 1-c*c > b0*b0
    assert sum((-1)**j*T0**(2*j)/factorial(2*j) for j in range(4)) > c
    assert 1-2*R*c+R**2 == F(19,25)
    assert (1-2*R*c+R**2)**9 < R**2
    assert 1/(1-R**2)+R/(1-R**3)<F(71,50)
    assert 2*c-R>=F(4,5) and F(2,5) > (F(71,50)-F(4,25))*R
    arg = 2*R/(1-R**2)+3*R**2/(1-R**3)
    assert arg < 1 and 3*R/2<1
    assert log_lower(F(72,19)) > c*F(19,8)
    assert log_lower(F(5)) > F(8,5)
    phase = T0+b0*min(F(8,5)/c,F(19,8)*(1+c/5-F(1,75)))
    assert phase > F(22,7)
    print('sector bounds passed; argument coefficient', arg,
          'phase clearance above 22/7', phase-F(22,7))

# Coefficients in increasing powers of u=q-1.
def path(length):
    # Conditional counts for fixed endpoints via one-step colour extension.
    a,b=[1],[0]
    for _ in range(length):
        a,b=[0]+b,[x-y+z for x,y,z in zip(a+[0],b+[0],[0]+b)]
    return a,b

def mul(p,q):
    t=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            t[i+j]+=x*y
    return t

def poly(lengths):
    a,b=[1],[1]
    for s in lengths:
        x,y=path(s)
        a,b=mul(a,x),mul(b,y)
    p=[x+y for x,y in zip(a+[0],[0]+b)]
    while not p[-1]:
        p.pop()
    return p  # P(q)/q

def outside(p,r):
    # On the unit circle |f|=|reverse(f)|. With a,b constant/leading,
    # b*f-a*reverse(f) drops the constant term. Rouche plus induction
    # gives the interior count, first excluding boundary roots upwards.
    n=len(p)-1
    w=[v*r.numerator**j*r.denominator**(n-j) for j,v in enumerate(p)]
    marks=[]
    while len(w)>1:
        a,b=w[0],w[-1]
        assert abs(a)!=abs(b)
        marks.append(abs(a)<abs(b))
        v=[b*x-a*y for x,y in zip(w[1:],reversed(w[:-1]))]
        g=reduce(gcd,v)
        w=[x//g for x in v]
    assert w[0]
    inside=0
    for d,same in enumerate(reversed(marks),1):
        inside=inside+1 if same else d-1-inside
    return n-inside

def test():
    constants()
    for k,h in [(9,374),(10,406),(12,467)]:
        r=F(h,100)
        t=poly((2,)*k)
        assert t==[0]+[comb(k,j)*(-1)**(k-j)+int(j==k-1) for j in range(k+1)]
        assert outside(t,r)==2 and outside(t,r+F(1,100))==0
        count=0
        for lengths in families(range(1,5),k):
            if lengths==(2,)*k: continue
            assert outside(poly(lengths),r)==0, lengths
            count+=1
        print('paths',k,'extreme open interval',r,r+F(1,100),'other multisets excluded',count)
    print('All checks passed.')

if __name__=='__main__':
    assert __debug__
    test()
