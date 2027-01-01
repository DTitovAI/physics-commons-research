"""Independent direct shell enclosures for the two smooth force examples.
Integer comparisons, with no reference to the Fourier code or gamma functions.
"""
from collections import Counter
from fractions import Fraction as F

def verify(p):
    if not p:
        raise ArithmeticError("spacing check")
scale=10**22
M=80
counts=Counter()
rings=Counter()
for i in range(-M,M+1):
    for j in range(-M,M+1):
        m=max(abs(i),abs(j),abs(i+j))
        if not 1<=m<=M:
            continue
        n=i*i+i*j+j*j
        verify(4*n>=3*m*m)
        rings[m]+=1
        counts[n]+=1
verify(all(rings[m]==6*m for m in range(1,M+1)))

def lattice(p):
    low=sum(scale*k//(n**p) for n,k in counts.items())
    tail=6*F(4,3)**p*F(1,(2*p-2)*M**(2*p-2))
    return F(low,scale), F(low+len(counts),scale)+tail

L,U=lattice(3)
P,Q=lattice(6)
def pressure(d,sign):
    return (L*d**6-Q+sign*d**14/16,U*d**6-P+sign*d**14/16)

def fmt(n):
    return "%d.%07d" % divmod(n,10**7)

def enclose(sign):
    lo,hi=98*10**5,10**7
    while hi-lo>1:
        center=(lo+hi)//2
        a,b=pressure(F(center,10**7),sign)
        if b<0:
            lo=center
        elif a>0:
            hi=center
        else:
            lo,hi=center-1,center+1
            break
    verify(pressure(F(lo,10**7),sign)[1]<0)
    verify(pressure(F(hi,10**7),sign)[0]>0)
    print("slope times 16 =",sign,":",fmt(lo),"< d <",fmt(hi))
    return lo,hi

short,center,long=[enclose(sign) for sign in (1,0,-1)]
verify(center[0]-short[1]>10**4 and long[0]-center[1]>10**4)
print("Strict lower bound on separation:",fmt(long[0]-short[1]))
print("PASS. Includes analytic bounds on the omitted lattice rings.")

# Rigorous simultaneous bounds for every admissible local profile, for the
# pure 12-6 base and for that base with the critical inverse-cube attraction.
from math import isqrt
x=sum(isqrt((k*scale)**2//n**3) for n,k in counts.items())
low3=F(x,scale)
high3=F(x+len(counts),scale)+F(6*8,5*M)
verify(F(8,5)**2>F(4,3)**3)
for invcube,low,high in ((False,988,993),(True,968,972)):
    def radial(d):
        t=d**-3/2 if invcube else F(0)
        return (6*d**-12*(L*d**6-Q)+t*low3-d*d/2,
                6*d**-12*(U*d**6-P)+t*high3+d*d/2)
    verify(radial(F(low,1000))[1]<0)
    verify(radial(F(high,1000))[0]>0)
    print("Coefficient of added inverse cube", "1/3" if invcube else "0",
          "with arbitrary allowed w:",low,"< 1000*d <",high)
print("PASS. The inverse cube reduces d by more than 0.016 throughout the local class.")
# Dropping the pressure adjustment predicts the original spacing at
# nonzero force. At the entire original bracket the derivative in the
# example with slope +1/16 is strictly positive, and with -1/16 negative.
a,b=(F(j,10**7) for j in center)
verify(L*a**6-Q+a**14/16>0)
verify(U*b**6-P-a**14/16<0)
print("Control: dropping the force term leaves opposite nonzero derivatives at the old spacing.")
