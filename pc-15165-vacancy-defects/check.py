"""Rational certificates for constants, plus independent boundary and ray checks."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
import math
import cmath

if not __debug__:
    raise RuntimeError("run without -O")

def root(x):
    d=10**18
    a=math.isqrt(int(F(x)*d*d))
    lo,hi=F(a,d),F(a+1,d)
    assert lo**2<=x<hi**2
    return lo,hi

def H(q):
    return sum(q)**2-2*sum(x*x for x in q)

s,t=root(3)
Alo,Ahi=s/4,t/4
blo,bhi=F(1,2)-Ahi,F(1,2)-Alo
assert 6*bhi<Alo and 7*blo>Ahi
assert 2*bhi<F(7,50)
assert (1+s)/4>Ahi+F(3,2)*bhi+F(7,50)
assert (s+2*root(2)[0])/4>1
count=0
for a,b,c in combinations_with_replacement(range(1,4),3):
    if c<2 or a+b<c:
        continue
    q=[a,b,c]
    assert H(q)>=16*(F(1,2)+F(7,50)*q.count(3))**2
    count+=1
assert count==8
print("nonobtuse payment vertices",count)

# Alternating Taylor bounds and the rational upper bound pi < 355/113.
x=F('0.89666')
assert sum((-1)**i*x**(2*i+1)/math.factorial(2*i+1) for i in range(7)) < F(25,32)
assert 2*F(355,113)-7*x < F('.007')
assert 2*F(355,113)-6*x < F('.904')
assert sum((-1)**i*F('.904')**(2*i)/math.factorial(2*i) for i in range(8)) > F('.618')
assert 1-F(25,32)**2<F('.625')**2
assert 2*F('1.28')**2<F('3.28') and F('3.28')*F('.007')<F('.023')
assert 2-2*F('.625')*F('1.28')>=F('.4')
assert F('.023')/F('.4')<F('.058')
assert (1-F('.058')**2)*F(25,32)/(4*(1-F('.618')))>F('.508')
assert 12*(F('.508')-Ahi)>2*Ahi
print("degree-seven two-star obstruction passed")

L=F(23,20)
R=F(49,50)
Astlo,Asthi=[a/4 for a in root(4*R**2-1)]
assert Ahi*(1/R**2-1)<F('.018')
assert 4*blo>12*F('.018')
for m in range(7,13):
    assert 2*blo*(m-6)>m*F('.018')
    if m>7:
        assert (2*m-13)*blo>m*F('.018')
assert 2*blo>7*F('.018')
assert 6*(Ahi-Astlo)<F('.070')
g=L*root(4-L**2)[0]/4-Ahi
f=L*root(4*R**2-L**2)[0]/4-Asthi
assert min(2*g,f+g)>F('.070')
assert g>F('.249')*(L-1)
assert t*L/2-root(1-L**2/4)[0]<F('1.19')*(L-1)
assert F('1.19')<F('4.8')*F('.249')
assert F('4.8')**2*F('.070')<s
print("reinsertion estimates passed")

for n in range(4):
    q=[F('1.21')]*n+[F(1)]*(3-n)
    slack=49*H(q)-3*(1+2*sum(q))**2
    assert slack>0 if n else slack==0
print("short bond vertices",4)

R=F(7,25)
a=F(19,100)
assert F('1.733')*(R-a)<3*a*R
assert F('1.733')>t
count=0
for lengths in combinations_with_replacement([1,1+R,1+2*R],3):
    q=[v*v for v in lengths]
    clipped=sum(min(R,l-1) for l in lengths)
    if clipped==0:
        assert H(q)==3
    else:
        assert H(q)>(F('1.733')+4*a*clipped)**2
    count+=1
print("clipped length vertices",count)
ell=1+2*R
assert H([1,1,ell**2])<(s+4*a*(ell-1))**2
print("unclipped inequality fails on the long edge as expected")

# The ray labels at offsets 0 or +/-1 along an integer transverse axis
# determine all overlaps. Check shared lines in every direction exactly.
steps=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
lines={}
for j,(x,y) in enumerate(steps):
    for k in [j-1,j,j+1]:
        e=k%3
        p,q=steps[e]
        key=(e,p*y-q*x)
        lines.setdefault(key,[]).append(((x*p+y*q)*2+x*q+y*p,1 if k%6==e else -1))
assert len(lines)==9
for pair in lines.values():
    (i,a),(j,b)=sorted(pair)
    assert i<j and a==-1 and b==1
print("oppositely directed disjoint ray pairs",len(lines))

# Independent finite floating checks on complex data. No proof uses roundoff.
omega=cmath.exp(1j*math.pi/3)
rot=cmath.exp(1j*math.pi/6)
def cross(x,y):
    return (x.conjugate()*y).imag
for k in range(6):
    norm=2+abs(1+omega**(-k-1))**2
    lam=math.sqrt(3)/4*abs(omega**k-1)**2-(omega**k).imag/2
    assert abs(lam-[0,0,math.sqrt(3)/2,math.sqrt(3),math.sqrt(3),math.sqrt(3)/2][k])<1e-12
    if k>=2:
        assert norm<=4*lam*math.sqrt(3)+1e-12
for n in range(1,101):
    u=[complex(math.sin(7*j*n),math.cos(2*j+n))/5 for j in range(6)]
    x=[omega**j+u[j] for j in range(6)]
    b=[x[(j+1)%6]-x[j] for j in range(6)]
    a0=math.sqrt(3)/4
    B=6*a0-sum(cross(x[j],x[(j+1)%6])/2 for j in range(6))+a0*sum(abs(k)**2-1 for k in b)
    h=[rot*b[j-1]-b[j]/rot for j in range(6)]
    assert abs(2*B-sum((c.conjugate()*g).real for c,g in zip(u,h)))<1e-12
    assert B<=sum(abs(g)**2 for g in h)/(2*math.sqrt(3))+1e-12
    for j in range(6):
        v=complex(math.sin(n+j),math.cos(2*n-j))
        assert abs(omega**3*(v-b[j]+omega*b[j])-(b[j]-omega*v)/omega)<1e-12
print("Fourier modes 6, boundary identity examples 100")

# Deterministic stress tests of local inequalities.
from math import *
from random import Random
from itertools import product
R=Random(20261219)
A=sqrt(3)/4
c=(.5-A)*6/pi
n=0
pay=0
multi=0
obt=0
for _ in range(160000):
 a=pi/6+R.random()*pi/2
 b=pi/6+R.random()*(2*pi/3-a)
 g=pi-a-b
 m=.5/sin(min(a,b,g))
 if m>1:continue
 r=R.uniform(m,1.)
 sides=sorted([2*r*sin(u) for u in [a,b,g]])
 area=prod(sides)/(4*r)
 left=area-A-c*sum(max(0,u-pi/3)for u in [a,b,g])
 charges=[.14*min(1,max(x*x-2,0)) for x in sides]
 if max(a,b,g)>pi/2:
  if charges[1]:
   assert left>=charges[1]-1e-12
   obt+=1
  else:
   assert left+charges[-1]>=-1e-12
   pay+=left<0
 else:
  if charges[1]>0:multi+=1
  assert left>=sum(charges)-1e-12
 n+=1
print('triangle shapes checked, needing a transfer, multiple long nonobtuse, obtuse with second long side',n,pay,multi,obt)
for i in range(3000):
 u=[complex(R.uniform(-1,1),R.uniform(-1,1)) for j in range(6)]
 w=complex(.5,sqrt(3)*.5)
 z=sqrt(3)/4-.19
 s=sum((u[j].conjugate()*w**j).real for j in range(6))
 l=sum(max(0,-(u[j].conjugate()*w**(j+k)).real) for j in range(6)for k in [-1,0,1])
 d=sum(abs(u[j]-u[j-1])**2 for j in range(6))
 q=sum((u[j-1].conjugate()*u[j]).imag for j in range(6))/2
 assert s+l>=sqrt(3)/2*sum(map(abs,u))-1e-12
 assert z*d-q<=(sqrt(3)-3*.19)*sum(abs(t)**2 for t in u)+1e-12
print('hexagon projection and spectral inequalities',3000)
