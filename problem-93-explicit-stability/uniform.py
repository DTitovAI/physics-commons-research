"""Uniform local certificate for the six-mode reduction of the three-photon CZ problem.
Python 3.9+ standard library. No floating-point operations or external data.
"""
from itertools import combinations_with_replacement
from functools import lru_cache
from math import isqrt, factorial, comb

# Z[sqrt(2),sqrt(3)] and its complexification, ordered 1,s,r,sr.
def add(a,b):
    return (a[0]+b[0],a[1]+b[1],a[2]+b[2],a[3]+b[3])
def scale(a,b):
    return (a[0]*b,a[1]*b,a[2]*b,a[3]*b)
def mul(X,Y):
    a,b,c,d = X
    e,f,g,h = Y
    return (a*e+2*b*f+3*c*g+6*d*h, a*f+b*e+3*(c*h+d*g),
            a*g+c*e+2*(b*h+d*f), a*h+d*e+b*g+c*f)
Z=(0,0,0,0)
class C:
    __slots__=('x','y')
    def __init__(self,x=Z,y=Z):
        self.x=(x,0,0,0) if type(x) is int else x
        self.y=(y,0,0,0) if type(y) is int else y
    def __bool__(self):
        return self.x!=Z or self.y!=Z
    def __neg__(self):
        return C(scale(self.x,-1),scale(self.y,-1))
    def __add__(self,b):
        if type(b) is int: b=C(b)
        return C(add(self.x,b.x),add(self.y,b.y))
    __radd__=__add__
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return -self+b
    def __mul__(self,b):
        if type(b) is int: return C(scale(self.x,b),scale(self.y,b))
        if not self or not b: return zero
        if b.y==Z: return C(mul(self.x,b.x),mul(self.y,b.x))
        return C(add(mul(self.x,b.x),scale(mul(self.y,b.y),-1)),
                 add(mul(self.x,b.y),mul(self.y,b.x)))
    __rmul__=__mul__
    def bar(self): return C(self.x,scale(self.y,-1))
zero,one,I,s,r=C(),C(1),C(0,1),C((0,1,0,0)),C((0,0,1,0))
t2=6+2*s*r
# Numerators of U with denominator 6. Rows 2,3 have omitted multiplier sqrt(t2).
U=[[-2,2*s,-4,-2*s],[-2*s,-2,2*s,-4],
   [s,s*(r-s),r-s,-1],[s*(r-s),-s,-1,s-r]]
U=[[one*(U[i][j] if max(i,j)<4 else 6*int(i==j))
    for j in range(6)] for i in range(6)]
def wt(k): return t2 if k in (2,3) else one
for j in range(6):
    for k in range(6):
        assert not sum(wt(i)*U[i][j]*U[i][k] for i in range(6))-36*int(j==k)
outs=list(combinations_with_replacement((0,1,4,5),2))
inp=[(4,5),(0,5),(1,5),(0,4),(1,4),(0,1),(0,0),(1,1)]
def ix(a,b): return outs.index(tuple(sorted((a,b))))
@lru_cache(None)
def perm(rows,cols):
    if not rows: return one
    return sum((U[rows[0]][v]*perm(rows[1:],cols[:j]+cols[j+1:])
                for j,v in enumerate(cols) if U[rows[0]][v]),zero)
def plus(d,k,v):
    if v: d[k]=d.get(k,zero)+v
def build():
    # Divide by 2*6^4 for value and J, by 4*6^4 for Q.
    V,Jac,Quad=[],[],[]
    for a,b in inp:
        col=[a,b,2,3]
        for i,j in outs:
            def value(c):
                return perm((i,j,2,3),tuple(sorted(c)))*t2*(s if i==j else 2)
            V.append(value(col))
            D,H={},{}
            for l,v in enumerate(col):
                for u in range(6):
                    c=col[:]
                    c[l]=u
                    z=6*u+v
                    plus(D,z,value(c))
                    for m in range(l):
                        for p in range(6):
                            g=c[:]
                            g[m]=p
                            y=6*p+col[m]
                            a0=value(g)
                            plus(H,36*z+y,a0)
                            plus(H,36*y+z,a0)
            Jac.append(D)
            Quad.append(H)
    return V,Jac,Quad
V,Jac,Quad=build()

def trans(A,n):
    T=[{} for _ in range(n)]
    for i,d in enumerate(A):
        for j,v in d.items(): T[j][i]=v.bar()
    return T
def gram(A):
    # A A^*. Rows are sparse.
    n=len(A)
    out=[[zero]*n for _ in range(n)]
    for i,row in enumerate(A):
        for j in range(i+1):
            a,b=(row,A[j]) if len(row)<=len(A[j]) else (A[j],row)
            val=sum((v*b[k].bar() for k,v in a.items() if k in b),zero)
            out[i][j]=(val if a is row else val.bar())
            out[j][i]=out[i][j].bar()
    return out
def real(A):
    out=[[v.x for v in row]+[scale(v.y,-1) for v in row] for row in A]
    out+=[[v.y for v in row]+[v.x for v in row] for row in A]
    return out
def mix(Z0,A):
    out=[]
    for d in Z0:
        for j in range(10):
            row={}
            for k,v in d.items():
                for l,w in A[10*k+j].items(): plus(row,l,v*w)
            out.append(row)
    return out
def linear(F,D):
    out={}
    for k,v in F.items():
        for j,b in D[k].items(): plus(out,j,v*b)
    return out

def tangents(c,o,D):
    # Denominator 36*D^2. The two omitted row factors enter quadratically.
    R=[[one*(c if i<2 else D) if i==j else I*o if i+j==1 else zero
        for j in range(6)] for i in range(6)]
    RU=[[sum(R[i][a]*U[a][j] for a in range(6)) for j in range(6)] for i in range(6)]
    out=[]
    for u in range(7):
        a=[int(k==u)-int(k==6) for k in range(8)]
        b=a[:4]+[a[0]+a[4],a[1]+a[5]]
        f=a[4:]+[0,0]
        L=[]
        for i in range(6):
            for j in range(6):
                if u<6:
                    g=sum(b[k]*wt(k)*RU[k][i].bar()*RU[k][j]
                          +36*f[k]*R[k][i].bar()*R[k][j] for k in range(6))
                else:
                    g=(U[0][i]*U[1][j]+U[1][i]*U[0][j]-36*int(i+j==1))*D*D
                L.append(I*g)
        out.append([z.x for z in L]+[z.y for z in L])
    return out

def node(n,i):
    D=n*n+i*i
    c,o=n*n-i*i,2*n*i
    x,y=c*c-o*o,2*c*o
    # c,o over D and x,y over D^2. Input mixing over 2D^2, unnormalized repeats.
    R=[[one*c,I*o],[I*o,one*c]]
    Z0=[{0:one*2*D*D},{1:2*D*c*one,2:-I*2*D*o},
        {3:-I*2*D*o,4:2*D*c*one},{5:2*x*one,6:-I*y,7:-I*y}]
    J=mix(Z0,Jac)
    Q=mix(Z0,Quad)
    dj=4*6**4*D**2
    dq=2*dj
    # T in output axes pulled back by R^*, denominator 2D^2.
    T={ix(4,5):2*D*D*one,30+ix(0,1):-2*x*one,
       30+ix(0,0):I*s*y,30+ix(1,1):I*s*y}
    for k,w in enumerate([5,4]):
        for l in range(2): T[10*(k+1)+ix(l,w)]=R[k][l].bar()*2*D
    for k in range(4):
        for l in range(10):
            a=sum(v*V[10*j+l] for j,v in Z0[k].items())
            assert not 9*a-2*6**4*s*r*T.get(10*k+l,zero)
    # F over 24D^5. G over 24D^4.
    df=24*D**5
    dg=24*D**4
    W=[[6*D**4+I*s*x*y,s*x*x-4*I*x*y],[-s*x*x-4*I*x*y,6*D**4-I*s*x*y]]
    A=10*x*x+6*y*y
    F={ix(4,5):one*A*D,30+ix(0,1):-2*x*D**3*one,
       30+ix(0,0):(-x-3*I*s*y)*D**3,30+ix(1,1):(x-3*I*s*y)*D**3}
    for k,w in enumerate([5,4]):
        for l in range(2):
            F[10*(k+1)+ix(l,w)]=sum(R[k][j]*W[j][l] for j in range(2))
    assert not sum(F[k]*T[k] for k in F)-df*2*D*D
    m,z=-2*x*x,-s*(8*x*x+6*y*y)
    B=[[m+6*I*s*x*y,z-6*I*x*y],[-z-6*I*x*y,m-6*I*s*x*y]]
    G=[[zero]*6 for _ in range(6)]
    for j in range(2):
        G[j][j]=(8*x*x+12*y*y)*one
        G[2+j][2+j]=dg*one
        G[4+j][4+j]=(A+6*D**4)*one
        for k in range(2):
            G[2+k][j]=B[j][k]
            G[j][2+k]=B[j][k].bar()
    FJ=linear(F,J)
    for j in range(36):
        assert not FJ.get(j,zero)*9*dg-s*r*G[j%6][j//6]*df*dj
    # Return real symmetric matrices with a common positive denominator per matrix.
    def scalar(b,d0,M):
        v=sum(z*z.bar() for z in M)
        assert v.y==Z
        return [[(b-v).x]],d0
    nf=scalar(3249*df*df,10000*df*df,(z*100 for z in F.values()))
    nj=scalar(289*dj*dj,25*dj*dj,(z*5 for row in J for z in row.values()))
    QQ=real(gram(Q))
    qmat=[[add((144*dq*dq*int(a==b),0,0,0),scale(v,-25))
           for b,v in enumerate(row)] for a,row in enumerate(QQ)]
    M=linear(F,Q)
    def second(a,b):
        v=M.get(36*(a%36)+b%36,zero)
        if a<36 and b<36: return v.x
        if a>=36 and b>=36: return scale(v.x,-1)
        return scale(v.y,-1)
    mm=[[add((9*df*dq*int(a==b),0,0,0),scale(second(a,b),-20))
         for b in range(72)] for a in range(72)]
    P=tangents(c,o,D)
    dp=36*D**2
    JJ=real(gram(trans(J,36)))
    GG=real([[G[a//6][b//6]*G[b%6][a%6] for b in range(36)] for a in range(36)])
    # Hermitian projection is (I+involution)/2.
    flip=[(a//36)*36+6*(a%6)+(a%36)//6 for a in range(72)]
    sign=[1]*36+[-1]*36
    dk=4*dg**2*dj**2*dp**2
    def entry(a,b):
        i,j=flip[a],flip[b]
        t=add(add(GG[a][b],scale(GG[i][b],sign[a])),
              add(scale(GG[a][j],sign[b]),scale(GG[i][j],sign[a]*sign[b])))
        val=add(scale(t,484*(dk//(4*dg**2))),scale(JJ[a][b],81*(dk//dj**2)))
        for v in P: val=add(val,scale(mul(v[a],v[b]),16*(dk//dp**2)))
        return add(val,(-dk*int(a==b),0,0,0))
    K=[[entry(a,b) for b in range(72)] for a in range(72)]
    return D,[nf,nj,(qmat,25*dq*dq),(mm,20*df*dq),(K,dk)]
# Evaluate real coefficients with two-sided integer bounds for all three radicals.
N=20
ROOT=1<<256
GRID=1<<176
UNIT=1<<64
roots=[ROOT]+[isqrt(j*ROOT*ROOT) for j in (2,3,6)]
def enclose(D,M,d):
    vals=[]
    num=GRID*D**10
    den=ROOT*d*N**20
    for a,row in enumerate(M):
        for b in range(a+1):
            x=row[b]
            assert x==M[b][a]
            z=sum(v*w for v,w in zip(x,roots))
            rad=sum(abs(v) for v in x[1:])
            mid=(num*z)//den
            assert rad*num<den
            # True scaled entry differs from mid by <2.
            vals.append(mid)
    return vals

# N+1 values at j/N to degree-N Bernstein coefficients on [0,1].
def weights():
    cols=[]
    for i in range(N+1):
        a=[1]
        for j in range(N+1):
            if j==i: continue
            v=[0]*(len(a)+1)
            for k,h in enumerate(a):
                v[k]-=j*h
                v[k+1]+=(N-j)*h
            a=v
        cols.append([h*(-1)**(N-i)*comb(N,i) for h in a])
    return list(zip(*cols))
def subtract_diag(v,n,penalty):
    for a in range(n): v[a*(a+3)//2]-=penalty
    return v
def controls(samples,n):
    out=[]
    for k,w in enumerate(weights()):
        den=GRID*factorial(N)*comb(N,k)
        assert sum(w)==factorial(N)*comb(N,k)
        err=2*sum(map(abs,w))
        bound=1+(UNIT*err+den-1)//den
        col=[(UNIT*sum(a*b for a,b in zip(data,w)))//den for data in zip(*samples)]
        out.append(subtract_diag(col,n,n*bound))
    return out
def positive(v,n):
    # Lower-bound the true Schur complement in Loewner order at every step.
    A=[v[i*(i+1)//2:(i+1)*(i+2)//2] for i in range(n)]
    for i in range(n-1,-1,-1):
        x=A[i]
        d=x[i]
        if d<=0: return False
        for j in range(i):
            if x[j]:
                row=A[j]
                for k in range(j+1): row[k]-=(x[j]*x[k])//d
            A[j][j]-=i
    return True
def certify(ctrl,n,depth=0):
    if all(positive(v,n) for v in ctrl): return [depth]
    if depth>=12: raise ArithmeticError("subdivision depth exhausted")
    left=[ctrl[0]]
    right=[ctrl[-1]]
    while len(ctrl)>1:
        ctrl=[subtract_diag([(a+b)//2 for a,b in zip(v,w)],n,n)
              for v,w in zip(ctrl,ctrl[1:])]
        left.append(ctrl[0])
        right.append(ctrl[-1])
    return certify(left,n,depth+1)+certify(right[::-1],n,depth+1)
def verify():
    if not __debug__: raise RuntimeError("Enable assertions")
    blocks=[[] for _ in range(5)]
    dims=[1,1,80,72,72]
    for i in range(N+1):
        D,mats=node(N,i)
        for block,(M,d),n in zip(blocks,mats,dims):
            assert d>0 and len(M)==n and all(len(row)==n for row in M)
            block.append(enclose(D,M,d))
    print("U orthogonal. 21 exact nodes: target, FT, FJ, symmetry and enclosures verified.")
    for name,samples,n in zip(["F norm","J Frobenius","Q flat","FQ quadratic","conditioning"],blocks,dims):
        depths=certify(controls(samples,n),n)
        assert sum(1<<(12-i) for i in depths)==4096
        print(name,"size",n,"positive, dyadic leaf depths in order",depths)
    print("All five inequalities certified on the full angle range by symmetry.")
if __name__=='__main__': verify()
