"""Rational certificate for the four-dimensional interval, plus diagnostics."""
from fractions import Fraction as Q
from math import sinh,asinh,sqrt,exp,pi,cos,sin,acos,comb
def atan_bounds(m):
    # alternating sum at 1/m
    h=sum(Q((-1)**i,(2*i+1)*m**(2*i+1)) for i in range(8))
    return h,h+Q(1,17*m**17)
a,b=atan_bounds(5)
d,e=atan_bounds(239)
plo,phi=16*a-4*e,16*b-4*d
assert Q(31415,10000)<plo<phi<Q(31416,10000)
cl,ch=Q(4074,1000),Q(4075,1000)
assert cl<64/(5*phi)<64/(5*plo)<ch
r=Q(1,100)
t=2*r
assert Q(1,6)/(1-t*t/20)<Q(1,5)
f=1+t*t/5
assert ch*t/5+9*f**2/(1-2*t*f)<10
assert (1+(r*f)**2)*f**3*12 < Q(1203,100)
assert cl*cl-16-60*r*r>0
assert 2*(Q(7,5)*ch+10*Q(49,25)*r)<12
# (1-u/2)^3 <= (1-7u/10)^2 for 0<=u<=2/5
B=Q(2,5)
assert -Q(1,10)+Q(26,100)*B-B*B/8<0 and Q(26,100)-B/4>0
# Integral lower bound, using sqrt(2)*sqrt(2/5) = sqrt(4/5)
v=Q(89443,100000)
assert v*v>Q(4,5)
J=B-Q(1203,100)*32/(15*plo)*B**3*v*(Q(2,7)-B/9)
assert J>Q(287,1000)
loss=max(ch-6*x-cl*Q(287,1000)*(1-12*x) for x in (0,r))
assert loss<3
print("Exact interval checks (n=4, 0<r<=1/100): integral >",Q(287,1000),
      "loss coefficient <=",loss,"< 3")
print("Guaranteed fraction at r=1/100 is greater than",1-3*r)

# Diagnostic: in the sparse limit compare the angular integral in the proof
# to a separate zero-cell formula in D'Achille et al., Proposition 5.1.
def angular(n,t,N=24000):
    h=n-1
    num=den=alt=0.
    for j in range(N):
        u=(j+0.5)*pi/(2*N)
        z=sin(u)
        wt=sin(2*u)**(n-2)
        den+=wt
        num+=wt*exp(2*h*asinh(z*sinh(t)))
        alt+=wt*(sqrt(1+sinh(t)**2)-z*sinh(t))**(-2*h)
    return num/den,alt/den
# The published formula has numerator z^(n-2), and a cosh(t)^(-h)
# factor before the (1-z*tanh(t))^(-2h) angular average.
from math import cosh
errs=[]
for n in (3,4,5,8):
    for t in (.001,.01,.15,.45):
        u,w=angular(n,t)
        errs.append(abs(w*cosh(t)**(n-1)/u-1))
        assert abs(w*cosh(t)**(n-1)/u-1)<1e-9,(n,t,u,w)
        assert exp((n-1)*t)<u<exp(2*(n-1)*t)
print("Two zero-cell formulas agree in 16 angular quadratures (diagnostic). Maximum relative residual",max(errs))
def H(u):
    return (acos(u)-u*(5-2*u*u)*sqrt(1-u*u)/3)/pi
assert abs(H(0)-.5)<1e-12 and H(1)==0.
for k in range(1,1000):
    u=k/1000.
    if u>=.6:assert H(u)<=32*sqrt(2)/(15*pi)*(1-u)**2.5*(1-(1-u)/2)+1e-12
    # Trigger the normalization issue if the factor of two in the
    # signed-depth test is omitted.
    assert H(u/2)>H(u)
print("Cap normalization and one-sided enclosure checks passed.")

# Rational hyperboloid model. A point at signed distance -t is (C,-S,0).
# A candidate at distance s from it has signed normal component
# -S*cosh(s)+C*sinh(s)*cos(angle). Test the threshold directly.
def cs(z):
    return (1+z*z)/(1-z*z),2*z/(1-z*z)
cross=0
for a in range(1,13):
    C,S=cs(Q(a,100))
    for b in range(1,36):
        D,T=cs(Q(b,100))
        for j in range(-1,21):
            z=Q(j,20)
            assert (-S*D+C*T*z>=S)==(z>=S/C*100/b)
            cross+=1
    D,T=cs(S/C)
    assert -S*D+C*T==S
print("Exact signed cap tests:",cross,"plus 12 collinear equality configurations checked separately.")
