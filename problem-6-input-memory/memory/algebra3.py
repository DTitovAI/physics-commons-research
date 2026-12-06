"""Exact three-qubit Pauli calculations using a=sqrt(7)."""
import json
from math import gcd
from pathlib import Path
from itertools import product
if not __debug__: raise ValueError("assertions required")
O=(0,0); E=(1,0); R=(0,1); SCALE=(0,7)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[0],x[1]-y[1]
def prod(x,y):
    a,b=x;c,d=y
    return a*c+7*b*d,a*d+b*c
def sign(x):
    a,b=x
    if a==0:return (b>0)-(b<0)
    if b==0 or (a>0)==(b>0):return (a>0)-(a<0)
    return 1 if (a*a>7*b*b)==(a>0) else -1
def scl(n,x):return n*x[0],n*x[1]
def ys(p):return (p&(p>>3)&7).bit_count()
def ph(p,q):return (ys(p)+ys(q)-ys(p^q)+2*((p>>3)&q).bit_count())%4
F=[[ph(i,j)for j in range(64)]for i in range(64)]
def advance(u,p,s):
    y=[]
    for q in range(64):
        j=F[p][q]
        if j%2:y.append(add(u[q],scl(s*(j-2),u[q^p])))
        else:y.append(add(prod(R,u[q]),scl(s*(1-j),u[q^p])))
    assert sign(y[0])==1
    return y
def token(i):return scl(1 if i>=0 else -1,(O,SCALE,(7,0),R,E)[abs(i)])
def root():return [token(1+((q|(q>>3))&7).bit_count())for q in range(64)]
def state(path):
    u=root()
    assert len(path)%2==0
    for p,s in zip(path[::2],path[1::2]):u=advance(u,p,s)
    return u
def keys(u):
    a,b=u[0];den=a*a-7*b*b
    assert den
    out=[]
    for x in u:
        h,j=prod(x,(a,-b));g=gcd(h,j,den)*(1 if den>0 else -1)
        out.append((h//g,j//g,den//g))
    return out
def magnitude(k):
    a,b,d=k;return (a,b,d)if (a,b)>=(0,0) else (-a,-b,d)
def profile(u):return tuple(sorted(map(magnitude,keys(u))))
def iso(u,v):
    # Identify actual signed symplectic equivalences. Sorted absolute spectra only prune.
    U=keys(u);V=keys(v);c={};can={}
    for i in range(1,64):
        c.setdefault(magnitude(V[i]),[]).append(i)
    if profile(u)!=profile(v):return
    for i in range(1,64):
        opt=[]
        for j in c[magnitude(U[i])]:
            if U[i]==V[j]:opt.append((j,1))
            if U[i][:2]==(-V[j][0],-V[j][1]):opt.append((j,-1))
        can[i]=opt
    def rec(M):
        if len(M)==64:return [M[i][0]*M[i][1] for i in range(64)]
        m=min((i for i in range(1,64)if i not in M),key=lambda i:len(can[i]))
        used={j for j,e in M.values()}
        for n,h in can[m]:
            if n in used:continue
            N={}
            for i,(j,e) in M.items():
                diff=(F[n][j]-F[m][i])%4
                if diff%2:break
                r=h*e*(1-diff);a,b,d=V[n^j]
                if U[m^i]!=(r*a,r*b,d):break
                N[m^i]=n^j,r
            else:
                z=rec({**M,**N})
                if z:return z
    return rec({0:(0,1)})
def verify_map(u,v,M):
    assert len(M)==64 and sorted(map(abs,M))==list(range(64)) and M[0]==0
    signs=[1 if i>=0 else -1 for i in M];T=list(map(abs,M))
    for i in range(64):
        assert prod(v[0],u[i])==scl(signs[i],prod(u[0],v[T[i]]))
        for j in (1,2,4,8,16,32):
            assert T[i^j]==T[i]^T[j]
            assert (F[T[i]][T[j]]-F[i][j])%4==1-signs[i]*signs[j]*signs[i^j]
def vcol(i,B):
    if i<126:
        s=[O]*64;s[0]=SCALE;s[i%63+1]=scl(1 if i<63 else -1,SCALE)
        return s
    return [token(int(k)) for k in B[i-126]]
def check(u,B,cert):
    den=cert[0]
    assert len(den)==2 and all(type(i)==int for i in den) and sign(den)>0
    rhs=[O]*64
    for j,a,b in cert[1:]:
        assert all(type(t)==int for t in (j,a,b)) and 0<=j<len(B)+126 and sign((a,b))>=0
        for k,p in enumerate(vcol(j,B)):rhs[k]=add(rhs[k],prod((a,b),p))
    lhs=[prod(den,p) for p in u]
    assert lhs[1:]==rhs[1:]
    assert sign(sub(lhs[0],rhs[0]))>=0
    return lhs[0]==rhs[0]
