"""Independent numerical diagnostics. No imports from the interval verifier.
Checks sampled values only. This file is not part of the interval proof."""
from math import pi, exp, cos, sin, tan, sqrt, prod, fsum
from cmath import exp as cexp
from collections import Counter
from itertools import product

def check(ok,*data):
    if not ok: raise ValueError(data)

R=sorted({(j*j+j*k+k*k)%36 for j in range(36) for k in range(36)})
heads=[n for n in range(1,72) if n%36 in R]
K=pi/36
sig=.34*pi
L=2*pi/sqrt(3)
h=lambda n: .54*pi if n<36 else .48*pi
def shape(s):
    return prod(4*sin(K*(s-j))**2 for j in R)
def jet(n):
    y=n%36
    Q=4*K*K*prod(4*sin(K*(y-j))**2 for j in R if y!=j)
    d=2*K*sum(1/tan(K*(y-j)) for j in R if y!=j)
    return Q,d
def sample_basis(n,b):
    period=36 if n<36 else 72
    k=pi/period
    alpha=sig if n==-1 else h(n)
    def basis(x):
        if n==-1:return shape(x)
        y=k*(x-n)
        return shape(x)*(k/tan(y) if b else (k/sin(y))**2)
    # Recover Fourier coefficients from values rather than factor multiplication.
    grid=[period*(j+.375)/128 for j in range(128)]
    data=[basis(x) for x in grid]
    def freq(j):
        vals=[y*cexp(2j*k*j*x) for x,y in zip(grid,data)]
        return complex(fsum(y.real for y in vals),fsum(y.imag for y in vals))/128
    return [(alpha+2j*k*j,(1 if j==0 else 2)*freq(j)) for j in range(1+15*(period//36))]
labels=[(n,b) for n in heads for b in (0,1)]+[(0,0),(-1,0)]
bases=[sample_basis(*z) for z in labels]
dual=[[(L*L/z,L*c/z) for z,c in p] for p in bases]
def direct(n,j,b,r):
    if j<0 or (n-j)%(36 if j<36 else 72):return 0.
    Q,d=jet(n)
    f=Q*exp((h(n)-h(j))*n)
    if b:return r*f
    return f*(d-h(j) if r else 1.)
def at(p,n,r):
    return fsum((c*((-z) if r else 1)*cexp((h(n)-z)*n)).real for z,c in p)
N=2*len(heads)
matrix=[]
pins=[]
for side in [0,1]:
    for n,r in labels[:N]:
        P=[direct(n,j,b,r) for j,b in labels]
        Q=[at(p,n,r) for p in dual]
        row=(P,Q) if side==0 else (Q,P)
        matrix.append(row[0][:N]+row[1][:N])
        pins.append(3.94*(P[-2]+Q[-2])+.054*(row[1][-1]-row[0][-1]))
def solve(M,b):
    T=[r[:]+[c] for r,c in zip(M,b)]
    for j in range(len(T)):
        im=max(range(j,len(T)),key=lambda i:abs(T[i][j]))
        T[j],T[im]=T[im],T[j]
        for i in range(j+1,len(T)):
            f=T[i][j]/T[j][j]
            for k in range(j+1,len(T)+1):T[i][k]-=f*T[j][k]
    x=[0.]*len(T)
    for i in reversed(range(len(T))):
        x[i]=(T[i][-1]-fsum(v*y for v,y in zip(T[i],x)))/T[i][i]
    return x
def field(co):
    terms={}
    for group,coeff in zip((bases,dual),co):
        for poly,u in zip(group,coeff):
            for z,c in poly: terms[z]=terms.get(z,0.)+u*c
    return lambda s:fsum((v*cexp((sig-z)*s)).real for z,v in terms.items())
shell=Counter(i*i+i*j+j*j for i in range(-21,22) for j in range(-21,22) if i or j)
check(sorted((n,m) for n,m in shell.items() if n<=18)==
      [(1,6),(3,6),(4,6),(7,12),(9,6),(12,6),(13,12),(16,6)])
def probe(mode,t):
    w=lambda n:shell[n]*exp(-t*(n-1))
    p,q,u=[fsum(n**j*w(n) for n in shell) for j in range(3)]
    if mode=='A':
        w0=u/q-1/t
        a,v=-1.,-1/(1-w0)
    else:
        c=(t*u-2*q)/(exp(t)+p-t*q)
        v=1/(t*(1+c)-1)
        a=v*(1+c)
    d=v-t*a
    ell=-d-sig*a
    # Use all 29 positive nodes including the samples dropped in the verifier.
    def target(n,r):
        y=n-1
        return ((d-t*v*y) if r else (a+v*y))*exp(-t*y+h(n)*n)
    rhs=[x-y*ell for x,y in zip([target(n,r) for n,r in labels[:N]]+[0.]*N,pins)]
    sol=solve(matrix,rhs)
    err=max(abs(fsum(u*v for u,v in zip(row,sol))-b) for row,b in zip(matrix,rhs))
    check(err<1.e-9,err)
    co=[sol[:N]+[3.94*ell,-.054*ell],sol[N:]+[3.94*ell,.054*ell]]
    z0=field(co)
    z1=field(list(reversed(co)))
    check(abs(z1(0) if mode=='A' else (c*v*exp(t)-z0(0)))<1.e-7,mode,t)
    # Non-integral probes. Omit a tiny neighborhood of the origin.
    lower=[1.e100,1.e100]
    for i in range(23*16):
        s=(i+.5)/16
        y=s-1.
        f=(a+v*y if mode=='A' else (s+c)*v)*exp(sig*s-t*y)
        vals=[f-z0(s),z1(s)]
        for k,val in enumerate(vals):
            check(val>0,mode,t,s,k,val)
            lower[k]=min(lower[k],val)
    print(mode,'%.6g'%t,'min sampled slacks',*('%.4g'%v for v in lower))
for mode in 'AB':
    for t in [L,4.,5.,8.,16.,23.99,24.,64.,128.]:probe(mode,t)


# Exact check in units of 1/9 for all five-layer words with central offset 0.
# The squared horizontal form is X^2+XY+Y^2, X=3i+offset, Y=3j+offset.
seen=Counter()
for w in product(range(3),repeat=5):
    if w[2]!=0 or any(x==y for x,y in zip(w,w[1:])):continue
    counts=Counter()
    for k,r in enumerate(w):
        for i,j in product(range(-4,5),repeat=2):
            X,Y=3*i+r,3*j+r
            counts[X*X+X*Y+Y*Y+6*(k-2)**2]+=1
    vertical=int(w[0]==0)+int(w[4]==0)
    expect={0:1,9:12,18:6}
    if vertical:expect[24]=vertical
    check({n:v for n,v in counts.items() if n<27}==expect,w,counts)
    check(counts[27]>=6,w)
    seen[vertical]+=1
check(seen=={0:4,1:8,2:4},seen)
print('Barlow five-layer counts by vertical returns',sorted(seen.items()))
print('PASS diagnostics only')

