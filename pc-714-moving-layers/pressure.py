"""Exact finite-matrix tests for compressed derivatives and moving pressure.
Single positive or negative angular n. D_i = i A_i, where A_i is real.
No floating point arithmetic. No assertions of PDE certification.
"""
from fractions import Fraction as F
from itertools import product

assert __debug__

def plus(*xs):
    return [sum(row) for row in zip(*xs)]

def scale(a,x):
    return [a*v for v in x]

def minus(x,y):
    return plus(x,scale(-1,y))

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def mv(A,v):
    return [dot(row,v) for row in A]

def solve(A,b):
    rows=[list(map(F,row+[v])) for row,v in zip(A,b)]
    for j in range(len(rows)):
        pivot=next(i for i in range(j,len(rows)) if rows[i][j])
        rows[j],rows[pivot]=rows[pivot],rows[j]
        rows[j]=scale(1/rows[j][j],rows[j])
        for i in range(len(rows)):
            if i!=j and rows[i][j]:
                rows[i]=minus(rows[i],scale(rows[i][j],rows[j]))
    out=[r[-1] for r in rows]
    assert mv(A,out)==b
    return out

def test(N,n,seed):
    # For 8<=N<16 the slow ball has radius 1.
    assert 8<=N<16 and n
    H=[h for h in product((-1,0,1),repeat=3) if dot(h,h)<=1]
    count=len(H)
    axes=range(3)
    z=[F(0)]*count
    unit=[[F(i==j) for j in range(count)] for i in range(count)]
    modes=[h for h in H if any(h)]
    # Each input slope comes from independent real sine potentials on three axes.
    def shift(j,r,full=False):
        for i,v in enumerate(r):
            if not v:continue
            for p in modes:
                if p[j]:
                    x=tuple(plus(H[i],p))
                    if full or x in H:
                        yield x,v
    def mult(j,r,ds=0):
        out=z.copy()
        for h,y in shift(j,r):
            out[H.index(h)]+=y*amp(j,ds)
        return out
    def amp(j,ds=0):
        return F(1+(seed*(j+1)+3*ds)%5,2000)
    x=N*n
    def base(j,u):
        return [(h[j]+(x if j==2 else 0))*v for h,v in zip(H,u)]
    def a(j,u):
        return minus(base(j,u),scale(x,mult(j,u)))
    def div(U):
        return plus(*(a(j,U[j]) for j in axes))
    def lap(u):
        return scale(-1,plus(*(a(j,a(j,u)) for j in axes)))
    def lap0(u):
        return scale(-1,plus(*(base(j,base(j,u)) for j in axes)))
    def matrix(op):
        return [list(row) for row in zip(*(op(u) for u in unit))]
    A3=matrix(lambda u:a(2,u))
    Lap=matrix(lap)
    def vector(j):
        return [F((j+seed)*(l+1)%11-5,13) for l in range(count)]
    v=[vector(1),vector(2)]
    v.append(solve(A3,scale(-1,plus(a(0,v[0]),a(1,v[1])))))
    assert div(v)==z
    def qdot(U,ds=0):
        return plus(*(mult(j,U[j],ds) for j in axes))
    nu=F(3,N*N)
    # Unconstrained velocity derivative including an arbitrary real forcing.
    b=[plus(vector(j+4),scale(nu,minus(lap(v[j]),lap0(v[j])))) for j in axes]
    raw=[plus(scale(nu,lap0(u)),b[j]) for j,u in enumerate(v)]
    # If pressure is i*p the real correction to raw is +A*p.
    p1=solve(Lap,minus(div(raw),scale(x,qdot(v,1))))
    comm=minus(qdot([lap0(u) for u in v]),lap0(qdot(v)))
    C=plus(qdot(v,1),scale(nu,comm))
    p2=solve(Lap,minus(div(b),scale(x,C)))
    assert p1==p2
    dv=[plus(raw[j],a(j,p2)) for j in axes]
    assert div(dv)==scale(x,qdot(v,1))
    assert any(comm)
    # Track the internal tails in the reconstruction twice.
    # w_i=A_3 y_i, C_i=-i y_i. Thus D_i C_i=A_i y_i.
    Y=[solve(A3,v[j]) for j in (0,1)]
    defect=scale(-1,plus(a(0,Y[0]),a(1,Y[1]),v[2]))
    rhs=plus(*(minus(a(j,a(2,Y[j])),a(2,a(j,Y[j]))) for j in (0,1)))
    assert a(2,defect)==rhs
    def tail(i,j,u):
        out=z.copy()
        for h,w in shift(j,u,True):
            if h in H:continue
            for p in modes:
                k=tuple(plus(h,p))
                if p[i] and k in H:out[H.index(k)]+=x*x*amp(i)*amp(j)*w
        return out
    alt=plus(*(minus(tail(2,j,Y[j]),tail(j,2,Y[j])) for j in (0,1)))
    assert alt==rhs
    return int(any(rhs))

cases=list(product((8,13,15),(-17,-1,1,2,29),(1,2,4)))
nonzero=sum(test(*args) for args in cases)
assert nonzero
print('Exact pressure tests:',len(cases),'cases with 7 retained slow modes each.')
print('Direct constrained derivative agrees with (4) including both corrections.')
print('Reconstruction identity (10) and discarded-product formula agree.')
print('Nonzero compressed curl commutators:',nonzero)
