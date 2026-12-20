"""Exact comparisons using rational enclosures for pi. Run without -O."""
from fractions import Fraction as F
assert __debug__

def arc(q):
    # 14 terms through j=13 end on a negative term.
    low=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(14))
    return low,low+F(1,29*q**29)
a,b=arc(5)
c,d=arc(239)
lo,hi=16*a-4*d,16*b-4*c # Machin identity
assert F(31415926535897932,10**16)<lo<hi<F(31415926535897933,10**16)
def sq(gap):
    assert 0<gap<F(1,178)
    return (F(1,2)+82*gap/(1-178*gap))**2
def old(k):return F(1,16*(3*k*k-5*k+3)-2)
S=T=F(0)
central=F(1)
j=0
for k in range(2,513):
    while 2*j+3<k:
        weight=central/(2*j+1)
        S+=weight/(2*j+3)
        T+=weight
        central*=F(2*j+1,2*j+2)
        j+=1
    assert S>=T/k
    Bmin=F(1,k)+2*(S-T/k)/hi
    Bmax=F(1,k)+2*(S-T/k)/lo
    assert Bmax>=Bmin>F(1,4)
    if k>=28:assert Bmin>sq(old(k))
    elif k>=5:assert Bmax<sq(old(k))
    if k==100:assert Bmin>sq(F(415,10**8)) and old(k)<F(212,10**8)
    if k in [27,28,100,512]:
        # Decimal display only; the assertions above do not use this.
        x=float(Bmin)**0.5-0.5
        print(k,'new, old (approximate gaps)',format(x/(82+178*x),'.11g'),format(float(old(k)),'.11g'))
assert 47**2*512>840**2 and 16*(3*512**2-5*512+3)-2>47*512**2
print('Exact switch at 28 against the inverse-square expression for k>=5; finite range through 512 passed.')
