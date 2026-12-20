"""Run with python3 -B verify.py, with assertions enabled. No network, no solver."""
from fractions import Fraction as Q
from collections import Counter
from math import factorial
import runpy
from pathlib import Path
from enclosure import margin,bernstein,prove
from characters import char_series

if not __debug__: raise RuntimeError("Assertions are required")
def berncheck(label,value,second=False,ring=False):
    cc=Counter();z=bernstein(margin(value,second,ring));prove(z,cc)
    assert sum(Q(n,4**k) for k,n in cc.items())==1
    print(label, value, 'degrees',len(z)-1,len(z[0])-1,'positive boxes',dict(sorted(cc.items())))
def check():
    runpy.run_path(str(Path(__file__).with_name('geometry.py')),run_name='__main__')
    berncheck('one face',Q(7133,10000))
    berncheck('second moment at 0.432',Q(38,100),True)
    berncheck('ring',Q(691,1000),ring=True)
    try:prove(bernstein(margin(Q(69,100),ring=True)),Counter())
    except AssertionError as exc:
        assert str(exc)=='nonpositive dyadic corner'
        print('negative control: the same upper witness does not certify 0.690')
    else:raise ArithmeticError("unexpected")
    u0=Q(68,100);A=Q(28,1000);D=Q(24,1000)
    bound=9-24*A-32*D+(384+32/u0)*A*A+(384+192/u0)*D*D
    assert bound<Q(829,100)
    print('ring factor <=',bound)
    n=50; mass,first=char_series(n)
    tail=Q(6**(n+1),factorial(n+1))*Q(n+2,n+2-6)
    d=Q(42253,100000);delta=Q(15355,100000)
    for p in range(4):
        for q in range(4-p):
            assert first[p,q]>=6*(mass[p,q]+tail)*(d+delta*int(p+q>0))
    assert Q(4,6)>d+delta
    print('electric floor',d,'extra for nontrivial sector',delta)
    M=Q(1745,1000); a=Q(303,1000); b=Q(192,100)
    assert 1/(18*d**4)<M<3*a*b and 0<a<b
    def gap(u):
        v=Q(38,100)+Q(586,1000)*(u-Q(432,1000))
        return 2*u-(a+4*(b-a)*(u-d)/delta+v/b)
    L=Q(431,1000);U=Q(691,1000)
    assert gap(L)>0 and gap(L+1)<gap(L)
    print('lower obstruction at 0.431',gap(L))
    print('interval',L,U,'width',U-L)
    assert U-L==Q(26,100)
def relaxed():
    # Coefficient of the trivial representation in (chi + bar chi)^j.
    t={(0,0):1}; mm=[]
    for j in range(85):
        mm.append(t.get((0,0),0));v=Counter()
        for (p,q),a in t.items():
            for i,k in ((1,0),(-1,1),(0,-1),(0,1),(1,-1),(-1,0)):
                if p+i>=0 and q+k>=0:v[p+i,q+k]+=a
        t=v
    def interval(b,j):
        # integral of (ReTr/3)^j exp(b ReTr), 0<=j<=2.
        z=sum(mm[k+j]*Q(b,2)**k/(6**j*factorial(k)) for k in range(81))
        err=Q((3*b)**81,factorial(81))*Q(82,82-3*b)
        return z-err,z+err
    for b,lo,hi in [(3,580,581),(4,677,678)]:
        za,zb=interval(b,0)
        l=interval(b,1)[0]/zb;u=interval(b,1)[1]/za
        v=interval(b,2)[0]/zb
        s=1-interval(2,0)[1]*interval(b-2,0)[1]/za
        assert Q(lo,1000)<l<=u<Q(hi,1000)
        assert 0<s<1 and u*u<(1-(1-s)**4)*v and 2*b<=Q(829,100)
        print('relaxed one-face witness at',b,'mean strictly between',Q(lo,1000),Q(hi,1000))
if __name__=='__main__':
    check()
    relaxed()

