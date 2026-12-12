"""Direct Fourier enumeration in physical wavevectors and rational arithmetic.

Evaluate the first nonlinear forcing without a reduced shear formula or
a symmetry reduction. Coefficients are pairs of real 3-vectors (real, imag).
"""
from fractions import Fraction as F
from itertools import product

assert __debug__
Z = (F(0),)*3
ZERO = (Z,Z)

def mul(c,u):
    return tuple(c*x for x in u)

def add(u,v):
    return tuple(x+y for x,y in zip(u,v))

def dot(u,v):
    return sum(x*y for x,y in zip(u,v))

def combine(x,y):
    return tuple(add(a,b) for a,b in zip(x,y))

def wave(A,k,v,sine=False):
    assert dot(k,v)==0
    for r in (-1,1):
        j=mul(r,k)
        w=(Z,mul(F(-r,2),v)) if sine else (mul(F(1,2),v),Z)
        A[j]=combine(A.get(j,ZERO),w)

def project(k,v):
    if not dot(k,k):
        return v
    return add(v,mul(-dot(k,v)/dot(k,k),k))

def enumerate_pairs(A,N):
    raw={}
    mean={}
    for (p,(ar,ai)),(q,(br,bi)) in product(A.items(),repeat=2):
        k=add(p,q)
        # -i[(ar+i ai).q] (br+i bi)
        u,v=dot(ar,q),dot(ai,q)
        assert (u,v)==(dot(ar,k),dot(ai,k))
        pair=add(mul(v,br),mul(u,bi)),add(mul(v,bi),mul(-u,br))
        raw[k]=combine(raw.get(k,ZERO),pair)
        if not k[2]:
            x,y=dot(ar[:2],k[:2]),dot(ai[:2],k[:2])
            a,b=mean.get(k,(0,0))
            mean[k]=(a+N*(x*bi[2]+y*br[2]),b+N*(y*bi[2]-x*br[2]))
    out={k:tuple(project(k,w) for w in pair) for k,pair in raw.items()}
    for k,(r,i) in out.items():
        assert dot(k,r)==dot(k,i)==0
        assert out[mul(-1,k)]==(r,mul(-1,i))
        if not k[2]:
            assert mean[k]==(N*r[2],N*i[2])
    transfer={k:dot(u,r)+dot(v,i) for k,(u,v) in A.items()
              for r,i in [out.get(k,ZERO)]}
    assert sum(transfer.values())==0
    return out,transfer

def spectral(A):
    return {k:tuple((u[i]*u[j]+v[i]*v[j],v[i]*u[j]-u[i]*v[j])
             for i in range(3) for j in range(3)) for k,(u,v) in A.items()}

def low(N,L,s):
    sol={}
    wave(sol,(2,1,0),(-1,2,0),True)
    for j in (-N*L,N*L):
        wave(sol,(2,0,j),(0,F(1,2),0))
        wave(sol,(0,1,j),(F(s,2),0,0))
    out,t=enumerate_pairs(sol,N)
    assert out[2,1,0]==(Z,(F(3,40)*s,-F(3,20)*s,0))
    assert sum(t[k] for k in t if not k[2])==F(3,8)*s
    for j in (-2*N*L,2*N*L):
        r,i=out[2,1,j]
        assert r==Z and i[2] and dot(i,(-1,2,0))==-s*F(3,16)
    return spectral(sol)

def moving(N,ls,s):
    sol={}
    wave(sol,(1,0,0),(0,0,F(1,N)),True)
    for l,c in ls.items():
        wave(sol,(0,0,N*l),(0,c,0))
        wave(sol,(1,0,N*l),(0,s*c,0))
    out,t=enumerate_pairs(sol,N)
    for l,c in ls.items():
        part=sum(value for k,value in t.items() if dot(k,k)<=(N*l)**2)
        assert part==s*F(l,4)*c**2,(part,l,s)
        assert sum(v for k,v in t.items() if abs(k[2])==N*l)==0
    return spectral(sol)

def general(N):
    sol={}
    wave(sol,(0,1,0),(1,0,0))
    wave(sol,(2,0,0),(0,0,F(3,N)),True)
    wave(sol,(2,3,N),(2,-1,F(-1,N)))
    wave(sol,(1,1,-N),(1,1,F(2,N)),True)
    out,_=enumerate_pairs(sol,N)
    assert any((r[2] or i[2]) for k,(r,i) in out.items() if not k[2])

for n in [1,2,5,17,1000003]:
    general(n)
    for l in [1,3,7,31,1024]:
        assert low(n,l,1)==low(n,l,-1)
        for block in [{l:1},{l:F(3,5),l+1:-F(4,5)}]:
            assert moving(n,block,1)==moving(n,block,-1)
print('Exact physical convolution: 50 feedback fields, 100 moving-cutoff fields, 5 mean tests.')
print('Low pair transfer at unit amplitude +/-3/8. Moving sphere +/-L*c_L^2/4.')
print('Projection, 2L generation, energy balance, matched spectra and mean identity passed.')
