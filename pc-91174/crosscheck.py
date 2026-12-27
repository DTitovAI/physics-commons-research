"""Different arithmetic for the certificate, then small Fourier diagnostics."""
from fractions import Fraction as F
from math import sin,cos,sqrt,pi,asinh
# Encode cos(2kt) with equal coefficients at +/-k and i*sin(2kt)
# with opposite coefficients. The second coordinate in complex encoding
# contributes a minus sign to the product. All Laurent coefficients are real.
def add(*args):
    res={}
    for a in args:
        for k,v in a.items():res[k]=res.get(k,0)+v
    return res
def scale(v,x):return {k:v*a for k,a in x.items()}
def mul(*args):
    res={0:1}
    for a in args:res=add(*[{k+j:v*u for k,v in res.items()} for j,u in a.items()])
    return res
def wave(coeffs,start=1,sign=1):
    return {s*j:F(c*(1 if s==1 else sign),2*10**6)
            for j,c in enumerate(coeffs,start) for s in (-1,1)}
one={0:1}
C=wave([10**6])
S=wave([10**6],sign=-1)
H=add(one,wave([298370,-6524,-2947,1317,-370,74]))
X=wave([-114576,136101,-89968,43212,-16172,4610,-835],2)
Y=wave([11459,9662,-14391,9688,-4612,1679,-424],2,-1)
area=sum((1-4*k*k)*w*H[-k] for k,w in H.items())
g=add(one,scale(-1,H))
series=one
for _ in range(17):series=add(one,mul(g,series))
B=add(scale(3,one),scale(-1,C))
width=mul(B,series)[0]/4
# P.A^-1.P = |P|^2/2 + (P.n)^2/2
N=add(mul(add(scale(3,one),C),X,X),scale(-1,mul(B,Y,Y)),scale(-2,mul(S,X,Y)))
E=-F(2,3)*mul(H,H,X)[0]-F(2,45)*mul(N,H,H,H,H,H)[0]
assert F(0)<E and (width+E)**2*area*F('10.393151')**2>64
print('Laurent upper check OK. Bound before rounding',8/sqrt(float(area))/float(width+E))
# Verify the maximum formula by factoring c^2-p(t) as (a-1/a)*(t-t0)^2*(t+q)
a=F(41,25)
t0=(a*a+1)/(3*(a*a-1))
c2=(1+t0)**2*(a*(1-t0)+t0/a)
q=(c2-a)/((a-1/a)*t0**2)
assert q>0
for t in (F(-1),F(0),F(1,2),F(1)):
    assert c2-(1+t)**2*(a*(1-t)+t/a)==(a-1/a)*(t-t0)**2*(t+q)
assert c2*F('9.814891')**2<256
print('lower factorization OK. Bound before rounding',16/sqrt(float(c2)))
# Numerical check of actual truncated matrix products Wsum * invWsum.
# This is diagnostic. The proof covers the infinite sums.
def sinc(x):return sin(x)/x if x else 1.
def test(x,y):
    A=B=C=D=E=F=0.
    for j in range(-8,9):
        for k in range(-8,9):
            u=x+2*pi*j
            v=y+2*pi*k
            r=sqrt(u*u+v*v)
            w=sinc(u/2)*sinc(v/2)
            u,v=u/r,v/r
            f=w**2/r
            g=w**8*r/2
            A+=f*(2-u*u)
            B-=f*u*v
            C+=f*(2-v*v)
            D+=g*(1+u*u)
            E+=g*u*v
            F+=g*(1+v*v)
    tr=A*D+C*F+2*B*E
    det=(A*C-B*B)*(D*F-E*E)
    eig=(tr+sqrt(max(0.,tr*tr-4*det)))/2
    z=(sinc(x/2)*sinc(y/2))**2
    assert eig<=z*(2-z)+2e-7
    return eig
t=[0,.0001,.005,.1,.2,.4,.7,.99,1]
vals=[test(i*pi,j*pi) for i in t for j in t if i or j]
print(len(vals),'finite alias tests OK')
# For one square, the diagonal block is scalar by symmetry.
# The scalar integral of the tent is 4*(asinh(1)-(sqrt(2)-1)/3).
d=8*pi*sqrt(pi)/(6*(asinh(1)-(sqrt(2)-1)/3))
assert d<10.393151 and d>9
print('one-cell quotient at area pi',d)
