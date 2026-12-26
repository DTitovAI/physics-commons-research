"""Finite consistency checks for the five-component contact law. Run without -O."""
from fractions import Fraction as F
from itertools import product, permutations
from math import sin,cos,pi
import cmath
if not __debug__: raise ValueError("assertions required")
def up(x,i):
    return tuple(v+(j==i) for j,v in enumerate(x))
def matmul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def tr(a):
    return sum(a[i][i] for i in range(len(a)))
def inv(a):
    n=len(a)
    t=[[F(y) for y in row]+[F(i==j) for j in range(n)] for i,row in enumerate(a)]
    for i in range(n):
        t[i]=[x/t[i][i] for x in t[i]]
        for j in range(n):
            if i!=j:t[j]=[x-t[j][i]*y for x,y in zip(t[j],t[i])]
    return [row[n:] for row in t]
s=2
ed=[(x,i) for x in product(range(s+1),repeat=3) for i in range(3) if x[i]<s]
keep=[(x,i) for x,i in ed if all(x[j]==1 for j in range(3) if j!=i) and (x,i)!=((1,1,0),2)]
D=[]
weights=[]
for x,i in ed:
    for j in range(i+1,3):
        if x[j]==s: continue
        face={(x,i):1,(up(x,i),j):1,(up(x,j),i):-1,(x,j):-1}
        D.append([face.get(e,0) for e in keep])
        weights.append({(0,1):1,(0,2):-1,(1,2):0}[i,j])
dt=list(zip(*D))
L=matmul(dt,D)
Q=matmul(dt,[[x*t for x in row] for row,t in zip(D,weights)])
B=matmul(inv(L),Q)
cross=F(3,2)*tr(B)
var=F(3,2)*tr(matmul(B,B))
print('D5 Dirichlet side 2 linearized Gaussian, cross',cross,'traceless variance',var)
assert cross==0 and var==F(7,4)
for bond in [((0,0,1),0), ((0,1,0),0),((0,1,1),1),((1,0,1),0)]:
 z=[]
 for x,i in ed:
    for j in range(i+1,3):
        if x[j]==s: continue
        face={(x,i):1,(up(x,i),j):1,(up(x,j),i):-1,(x,j):-1}
        z.append([F(face.get(bond,0))])
 def gram(x):return matmul(list(zip(*x)),x)[0][0]
 def project(x):return matmul(D,matmul(inv(L),matmul(dt,x)))
 m=[[x[0]-y[0]] for x,y in zip(z,project(z))]
 q=project([[t*j[0]] for t,j in zip(weights,m)])
 assert gram(project(m))==0
 assert gram(q)==F(61,288)
 print('boundary',bond,'linear variance one color',gram(q))

# Gauge links on an asymmetric patch, exact unit quaternions.
def mul(q,r):
    a,b,c,d=q
    e,f,g,h=r
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
def conj(q):
    return (q[0],-q[1],-q[2],-q[3])
def step(x,i,s):
    return tuple(v+s*(k==i) for k,v in enumerate(x))
def link(x,i,s):
    if s<0:return conj(link(step(x,i,-1),i,1))
    a,b,c=x
    u=2+a+3*b-c+2*i
    v=1-a+2*b+c+3*i
    t=3+a-b-2*c+i
    p=u*u+v*v+t*t
    return tuple(F(w,p+1) for w in (1-p,2*u,2*v,2*t))
def square(L,x,i,j,s):
    y=step(x,i,1)
    z=step(x,j,s)
    return mul(mul(L(x,i,1),L(y,j,s)),mul(L(step(y,j,s),i,-1),L(z,j,-s)))
def bond(L,x,l,i,j):
    def petal(k):
        a,b=[square(L,x,l,k,s) for s in (1,-1)]
        return [(y-z)/2 for z,y in zip(a[1:],b[1:])]
    return -sum(y*z for y,z in zip(petal(i),petal(j)))
def site(L,i,j):
    l=3-i-j
    return sum(bond(L,x,l,i,j) for x in [(0,0,0),step((0,0,0),l,-1)])/2
baseq=[site(link,i,j) for i,j in [(0,1),(0,2),(1,2)]]
assert all(baseq) and len(set(map(abs,baseq)))==3
for p in permutations(range(3)):
    for signs in product((1,-1),repeat=3):
        def transformed(x,i,s):
            y=[0]*3
            for k in range(3):y[p[k]]=x[k]*signs[k]
            return link(tuple(y),p[i],s*signs[i])
        for i,j in [(0,1),(0,2),(1,2)]:
            assert site(transformed,i,j)==signs[i]*signs[j]*site(link,p[i],p[j])
print("48 signed permutations x 3 shear entries, exact quaternion comparison passed")

# Test the two-sheet lift on point masses, including a seam point.
def wave(t):return cmath.exp(1j*t)
for i,j in product(range(-4,5),repeat=2):
    a,b=i*pi/4,j*pi/4
    t,u=(a+b)/2,(a-b)/2
    for n,m in product(range(-5,6),repeat=2):
        got=(wave(n*t+m*u)+wave(n*(t+pi)+m*(u+pi)))/4
        wanted=0 if (n+m)%2 else wave(a*(n+m)/2+b*(n-m)/2)/2
        assert abs(got-wanted)<1e-13
print("9801 Fourier lift tests passed")
# Signed Hankel tail at lag 6. Check the polynomial division that
# bounds the regular part even for a pole near frequency zero.
for y in [F(51,100),F(3,4),F(1023,1024),F(65535,65536)]:
    for t in [F(0),F(1,500),F(1,3),F(3,2)]:
        x=(1-t*t)/(1+t*t)
        c=[F(1),x]
        for n in range(2,7):c.append(2*x*c[-1]-c[-2])
        den=1-2*y*x+y*y
        assert (c[6]-y*c[5])/den==(F(1,2)+(1-y*y)/(2*den)-sum(y**i*c[i] for i in range(6)))/y**6
print("lag-six Poisson identity, exact near-pole and regular tests passed")

# Direct covariance sum on the N=4 periodic dual edge lattice.
# Invert its divergence symbol using integer cell origins (not centre phases).
# Remove the harmonic mode throughout this finite comparison.
N=4
mesh=list(product(range(N),repeat=3))
roots=(1,1j,-1,-1j)
def shift(x,i,t):
    return tuple((v+t*(k==i))%N for k,v in enumerate(x))
def cov(i,j,x):
    val=0j
    for k in mesh[1:]:
        w=[roots[r]-1 for r in k]
        mat=(i==j)-w[i].conjugate()*w[j]/sum((v*v.conjugate()).real for v in w)
        val+=roots[sum(p*q for p,q in zip(x,k))%N]*mat
    assert abs(val.imag)<1e-10
    return val.real/N**3
P={(i,j,x):cov(i,j,x) for i,j in product(range(3),repeat=2) for x in mesh}
# Normal 0 averaged along axis 1 and normal 1 averaged along axis 0.
# The bond starts at a vertex, the face origins differ by negative shifts.
def C(i,j,x):
    return sum(P[i,j,shift(shift(x,1-i,-s),1-j,t)] for s,t in product((0,1),repeat=2))/4
d4=1.5*sum(P[0,0,x]**2 for x in mesh)
o4=1.5*sum(P[0,1,x]**2 for x in mesh)
g4=3*sum(C(0,0,x)*C(1,1,x)+C(0,1,x)*C(1,0,x) for x in mesh)
def moment_grid(n,offset):
    r=[sin(pi*(k+offset)/n)**2 for k in range(n)]
    d=o=g=0
    for x,y,z in product(r,repeat=3):
        b=x+y+z
        if b==0:continue
        d+=1.5*(1-x/b)**2
        o+=1.5*x*y/b**2
        g+=3*(1-x)*(1-y)*(z/b+2*x*y/b**2)
    return [v/n**3 for v in (d,o,g)]
for x,y in zip([d4,o4,g4],moment_grid(N,0)):
    assert abs(x-y)<1e-12,(x,y)
assert abs(d4+2*o4-(1-1/N**3))<1e-12
print("N=4 zero mode removed, position vs Fourier d, o, gamma:",d4,o4,g4)
for m in [16,32,64]:
    d,o,g=moment_grid(m,.5)
    assert abs(d+2*o-1)<1e-11
    assert .5<=d-o and 0<g<=.75
    print("midpoint illustration only, N, alpha, gamma, z:",m,d-o,g,(2*(d-o)/g)**.5)
# Rigorous interval calculation. Grid and function bounds use integer units 1/H.
from math import isqrt
H=2**50
def mesh_sines(level):
    a=[(0,0),(H,H)]
    for _ in range(level):
        half=[]
        for l,u in a:
            v=isqrt(H*(H-l))
            w=isqrt(H*(H-u))
            half.append((max(0,(H-v-1)//2),(H-w+1)//2))
        half[0]=(0,0)
        half[-1]=(H//2,H//2)
        a=half+[(H-u,H-l) for l,u in reversed(half[:-1])]
    return a
def updiv(x,y):
    return (x+y-1)//y
def enclosure(level):
    knots=mesh_sines(level)
    n=len(knots)-1
    cells=[(a[0],b[1]) for a,b in zip(knots,knots[1:])]
    J0=J1=G0=G1=0
    for i,(x,X) in enumerate(cells):
        for j in range(i+1):
            y,Y=cells[j]
            s=x+y
            S=X+Y
            r=isqrt(H*H*s//(H+s))
            R=isqrt(H*H*S//(H+S))
            # For J use the smaller product with V at the larger sum,
            # and conversely. V spans an unbounded interval at zero.
            jl=x*y*(2*S+H)*R//(2*S*S*(H+S))
            ju=H//4 if not s else min(H//4,updiv(X*Y*(2*s+H)*(r+1),2*s*s*(H+s)))
            gl=(H-X)*(H-Y)*(H-R-1+2*jl)//(H*H)
            gu=updiv((H-x)*(H-y)*(H-r+2*ju),H*H)
            assert 0<=jl<=ju and 0<=gl<=gu
            mult=2 if i!=j else 1
            J0+=mult*jl
            J1+=mult*ju
            G0+=mult*gl
            G1+=mult*gu
    a0=1-F(9*J1,2*n*n*H)
    a1=1-F(9*J0,2*n*n*H)
    g0=F(3*G0,n*n*H)
    g1=F(3*G1,n*n*H)
    assert a0>0 and g0>0
    z0,z1=2*a0/g1,2*a1/g0
    print("N",n,"outward bounds on z squared:",z0,z1)
    digits=10000
    print("z in units 1/10000:",isqrt(int(z0*digits**2)),isqrt(int(z1*digits**2))+1)
    return z0,z1
zlo,zhi=enclosure(10)
assert F(16829,10000)**2<zlo<=zhi<F(16954,10000)**2
print("certified: 1.6829 < z_contact < 1.6954")
