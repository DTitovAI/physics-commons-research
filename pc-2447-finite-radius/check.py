"""Explicit rational bands for all three microscopic kernels. No ODE library."""
from fractions import Fraction as Q

K=Q(1,100000)
err=Q(1,100000)
S=10**10

def above(v):
    return Q((v*S)//1+1,S)
def below(v):
    return -above(-v)
def low(x):
    return (1-K)*x*x
def high(x):
    return (1+10*K)*x*x

# Lists of rational radii, lower and upper heights in units of K.
# All models use the same bands. The generator uses only polynomial envelopes.
def generate(n):
    lo,hi=1-err,1+err
    rows=[(Q(0),lo,hi)]
    a=b=Q(0)
    for i in range(2*n):
        r=Q(i,n)
        s=Q(i+1,n)
        delta=s*s-r*r
        B=b/r**3 if i else high(hi)
        slope=above((B+4*K*high(hi))/(2*(1-2*K*s*s*B)))
        lo=below(lo-delta*slope)
        if lo<=0:return None
        a+=(s**3-r**3)*low(lo)
        b+=(s**3-r**3)*high(hi)
        A=a/s**3
        hi=above(hi-delta*below(A/2))
        rows.append((s,lo,hi))
        if hi<s*s*A:return rows
    return None

def verify(rows):
    assert rows[0][0]==0 and rows[0][1]<1<rows[0][2]<2
    a=b=Q(0)
    for (r,l,h),(s,L,H) in zip(rows,rows[1:]):
        assert 0<=r<s and 0<L<l<h<2 and L<H<h
        B=b/r**3 if r else high(h)
        a+=(s**3-r**3)*low(L)
        b+=(s**3-r**3)*high(h)
        A=a/s**3
        assert 0<2*K*s*s*B<1
        assert 2*(l-L)*(1-2*K*s*s*B)>(s*s-r*r)*(B+4*K*high(h))
        assert 2*(h-H)<(s*s-r*r)*A
    assert H<s*s*A
    return s,H,s*s*A-H

if __name__=='__main__':
    # e^(8K) <= 1/(1-8K) < 1+10K
    assert 1/(1-8*K)<1+10*K
    for n in (2,4,8,16,32,64):
        rows=generate(n)
        if rows is None:
            print(n,"no certificate at this resolution through r=2")
        else:
            r,h,gap=verify(rows)
            print(n,"cells used",len(rows)-1,"r",r,"upper depth / K",h,
                  "gap in units of K exceeds",below(gap))
    assert rows and gap>0
    # Newtonian Plummer control. With Y=(1+r^2)^(-1/2) the
    # dimensionless escape ratio (m/r)/Y=r^2/(1+r^2) never exceeds 1.
    for r in (Q(1,10),Q(1),Q(100),Q(10**6)):
        assert r*r/(1+r*r)<1
    print("All strict rational tests passed.")
