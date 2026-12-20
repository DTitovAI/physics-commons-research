"""Exact small test instances. Python 3 standard library. Run without -O."""
from fractions import Fraction as F
from itertools import product
from math import comb
assert __debug__

def mat(n, f):
    return [[F(f(i,j)) for j in range(n)] for i in range(n)]
def eye(n):
    return mat(n,lambda i,j:i==j)
def scale(a,x):
    return [[a*z for z in row] for row in x]
def add(*xs):
    return [[sum(v) for v in zip(*rs)] for rs in zip(*xs)]
def sub(x,y):
    return add(x, scale(-1,y))
def kron(x,y):
    n=len(y)
    return mat(len(x)*n,lambda i,j:x[i//n][j//n]*y[i%n][j%n])
def psd(x):
    a=[row[:] for row in x]
    assert a==[list(row) for row in zip(*a)]
    r=0
    for k,row in enumerate(a):
        w=row[k]
        if w<0:return -1
        if not w:
            if any(row[k+1:]):return -1
            continue
        r+=1
        for i in range(k+1,len(a)):
            if a[i][k]:
                b=a[i][k]/w
                for j in range(k+1,len(a)):
                    a[i][j]-=b*row[j]
    return r

d,A,B=2,5,2
def parts(i):
    return i//(A*B),(i//B)%A,i%B
def ix(x,a,b):
    return (x*A+a)*B+b
def marg(j,keep):
    if keep=='A':
        return mat(d*A,lambda i,k:sum(j[i*B+b][k*B+b] for b in range(B)))
    return mat(d*B,lambda i,k:sum(j[ix(i//B,a,i%B)][ix(k//B,a,k%B)] for a in range(A)))
def attachA(bmat):
    def entry(i,j):
        x,a,b=parts(i)
        y,c,e=parts(j)
        return (a==c)*bmat[x*B+b][y*B+e]/A
    return mat(d*A*B,entry)
piB=scale(F(1,B),eye(B))
uniform=kron(eye(d),piB)
flat=attachA(uniform)
def coeff(x,a,b):
    if a==0:return F(x==b,3)
    return F(2*(a==1+2*b+x),3)
u=[coeff(*parts(i)) for i in range(d*A*B)]
J=mat(len(u),lambda i,j:u[i]*u[j])
ja,jb=marg(J,'A'),marg(J,'B')
assert psd(J)==1 and psd(ja)==2
ent=mat(4,lambda i,j:i in (0,3) and j in (0,3))
assert jb==add(scale(F(1,9),ent),scale(F(8,9),uniform))
t=F(4,3)
assert psd(sub(scale(t,uniform),jb))==3
assert psd(sub(scale(t-F(1,100),uniform),jb))<0
assert psd(sub(scale(4,uniform),ent))==3
assert psd(sub(scale(F(399,100),uniform),ent))<0

def verify(j,v,w,x,m):
    for y in (v,w,x):
        assert psd(sub(y,j))>=0
    assert marg(v,'A')==scale(m,marg(j,'A'))
    assert marg(w,'B')==scale(m,marg(j,'B'))
    assert marg(v,'B')==marg(x,'B')==scale(m,uniform)
    assert marg(w,'A')==marg(x,'A')
    assert sum(x[i][i] for i in range(len(x)))==d*m

V=scale(4,kron(ja,piB))
verify(J,V,scale(4,J),V,4)
# Apply the two-residual construction with surplus A-extension mass.
b=F(5,4)
W=scale(b,J)
X=add(J,attachA(sub(marg(V,'B'),jb)),kron(sub(marg(W,'A'),ja),piB))
verify(J,add(V,scale(b-1,kron(ja,piB))),add(W,scale(3,attachA(jb))),X,4+b-1)
print('Depolarizing isometry: g_B=4 witness, h_B=4/3 witness, entangled-vector tests and two-residual completion OK')
D=add(J,attachA(sub(scale(t,uniform),jb)))
assert psd(sub(D,J))>=0 and marg(D,'B')==scale(t,uniform)
for h in (F(1,2),F(1,10),F(1,1000)):
    L=add(scale(1-h,J),scale(h/t,D))
    m=t/h
    v=add(D,kron(sub(scale(m,marg(L,'A')),marg(D,'A')),piB))
    w=add(D,attachA(sub(scale(m,marg(L,'B')),marg(D,'B'))))
    x=add(D,scale(m-t,flat))
    verify(L,v,w,x,m)
print('Smoothing: all extension equations and PSD differences for h=1/2,1/10,1/1000 OK')
def record(y,drop=False):
    a,b=y
    if a==b==2:return {(2,2):3}
    if 2 not in y:
        return {y:1,(1-a,b):F(1,2),(a,1-b):F(1,2),(2,2):1}
    i=1 if a==2 else 0
    f=list(y)
    f[i]=1-y[i]
    row={y:1,tuple(f):1}
    for j in range(2):
        k=f[:]
        k[1-i]=j
        row[tuple(k)]=F(1,2)
    if drop:
        row[y]+=F(1,2)
        row[tuple(f)]-=F(1,2)
    return row
symbols=list(product(range(3),repeat=2))
def totals(bad):
    rows={y:record(y,bad) for y in symbols}
    assert all(sum(row.values())==3 and row[y]>=1 for y,row in rows.items())
    return {tuple(sum(rows[u,v].get(z,0) for u in (a,2) for v in (b,2)) for z in symbols)
            for a,b in product(range(2),repeat=2)}
assert totals(False)=={(1,1,1,1,1,1,1,1,4)} and len(totals(True))>1
print('Two uses: nine rows, four inputs, mass 3, residual nonnegative. Altered flip weights fail NS as expected.')
for k in (2,3,4,5):
    for x,y in product(range(k),repeat=2):
        out=[((y+i)%k,(x+i)%k) for i in range(k)]
        for col in zip(*out):assert sorted(col)==list(range(k))
for x,y in product(range(2),repeat=2):
    out=[(y,2),(2,x),(1-y,1-x)]
    for col in zip(*out):assert sorted(col)==[0,1,2]
for n in range(1,101):
    mean=F(sum(comb(n,k)*max(k,n-k) for k in range(n+1)),2**n)
    assert (2*mean-n)**2<=n
print('Common shift and flagged-direction NS witnesses OK. Mask bound checked for n=1..100.')
