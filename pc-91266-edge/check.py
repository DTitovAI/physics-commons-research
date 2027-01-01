"""Exact rational checks for the two explicit test functions. Standard library."""
from fractions import Fraction as F
from math import comb, factorial

def integrate(poly, length=1):
    return sum(F(coef, n+1)*length**(n+1) for n,coef in enumerate(poly))

def prod(x,y):
    out=[0]*(len(x)+len(y)-1)
    for j,u in enumerate(x):
        for l,v in enumerate(y):
            out[j+l]+=u*v
    return out

# Lower test. Use r=x/d^2 instead of the variable u of the proof.
d,p,l=F(4,3),F(29,20),-F(13,32)
f=[p+l,-p-2*l,l]
assert p+2*l>0 and l<0
J=lambda i: sum(F(comb(i,k)*(-1)**k,2*k+1) for k in range(i+1))
g=[d*p*J(1), d*l*J(2)]
assert sum(g)==1
gf=integrate([0,0,0]+prod(g,g))
term=2*integrate(f)-4*d*sum(F(coef,2*i+3) for i,coef in enumerate(f))
lower=d**2*(term-integrate(prod(f,f))+gf)
assert lower==F(33552943,122472000)
print("quadratic lower test, g(0), bound:",sum(g),lower)

# Signed trial. G = H((x-1)/s). 
s,e=F(18,25),F(11,100)
hp=[F(4,3),-F(8,3),1]
assert integrate(hp,2)==0
tv=2*integrate(hp,F(2,3))
assert tv==F(64,81)
ratio=e*8*(1+2*s)/(3*s)
assert ratio==F(671,675)<1
# Convolution with 1/sqrt(u) in the derivative formula after removing sqrt(u).
D=[hp[0],2*hp[1],2*hp[2]*F(4,3)]
assert D[2]>0 and D[0]+2*D[1]+4*D[2]==D[0]
print("tail ratio cap:",ratio)
H=[0]+[F(b,j+1) for j,b in enumerate(hp)]
def A(n):
    val=0
    power=[1]
    for j in range(n+1):
        val+=comb(n,j)*(-1)**(n-j)*s*integrate(prod(H,power),2)/(2*(n-j)+1)
        power=prod(power,[1,s])
    return val
def delta(j):
    return sum(F(comb(j,i)*(-1)**i,(2*i+1)*(2*(j-i)+1)) for i in range(j+1))
cut=F(9,4)
r=cut/2
remote=F(1,2)+(r-r**3/6+r**5/120)/cut+e*tv
assert remote<1 and F(1,2)+F(1,6)+e*tv<1
c2=delta(2)/2-2*e*A(1)-e**2*A(0)**2
c4=2*e*(A(3)/6-cut**2*A(5)/120)-delta(4)/24
assert c2==F(584,3515625)>0 and c4==F(40385154736,5767822265625)>0
upper=F(1,3)-e*A(0)
assert upper==F(559,1875)<F(1,3)
print("modulus margins on [0,9/4], coefficients:",c2,c4)
print("modulus cap beyond 9/4:",remote)
print("signed trial, moment:",upper)

# A rational enclosure for the conversion factor. Machin and cosh.
def atan_small(z,n):
    return sum((-1)**j*z**(2*j+1)/(2*j+1) for j in range(n))
pl=16*atan_small(F(1,5),14)-4*atan_small(F(1,239),15)
pu=16*atan_small(F(1,5),15)-4*atan_small(F(1,239),14)
al,au=F(176274717403,10**11),F(176274717404,10**11)
def cosh_part(x):
    return sum(x**(2*i)/factorial(2*i) for i in range(12))
assert cosh_part(al)+2*al**24/factorial(24)<3<cosh_part(au)
lo,hi=pl*al**2*lower/8,pu*au**2*upper/8
assert F(33429,100000)<lo<hi<F(36380,100000)
assert lower*pl**2/8>F(1,6)
print("endpoints, decimal display:",float(lo),float(hi))
print("certified outer interval: (0.33429, 0.36380)")
