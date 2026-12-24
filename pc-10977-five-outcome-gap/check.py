"""Exact checks for PC-10977. Standard Python. The symbolic lift is proved in proof.md."""
from fractions import Fraction as F
from itertools import product

def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]
def tr(a):
    return sum(row[i] for i, row in enumerate(a))
def transpose(a):
    return [list(row) for row in zip(*a)]
def mul(a, b, *args):
    bt = transpose(b)
    c = [[sum(x*y for x,y in zip(row,col) if x and y) for col in bt] for row in a]
    return mul(c,*args) if args else c
def scale(z,a):
    return [[z*x for x in row] for row in a]
def add(*aa):
    return [[sum(col) for col in zip(*rows)] for rows in zip(*aa)]
def sub(a,b):
    return add(a,scale(-1,b))
def eliminate(a, test_positive=False):
    n=len(a)
    b=[r+s for r,s in zip(a,eye(n))]
    for j in range(n):
        if test_positive:
            assert b[j][j]>0
        z=b[j][j]
        b[j]=[x/z for x in b[j]]
        for i in range(n):
            if i!=j and b[i][j]:
                b[i]=[x-b[i][j]*y for x,y in zip(b[i],b[j])]
    ans=[r[n:] for r in b]
    assert mul(a,ans)==eye(n)
    return ans

def symbolic(R,C,L,Q):
    # Encode exponent triples as base-32 digits in one variable.
    # Products below have degree <= 24 per variable, so there are no carries.
    from math import lcm
    x,y,z=1,32,32**2
    v=[x+y,y+z,z+x,0,z,x+y+z]
    c=C[3][3]
    s={}
    h={}
    for i,a in enumerate(v):
        s[2*a]=s.get(2*a,0)+1
        for j,b in enumerate(v):
            h[a+b]=h.get(a+b,0)+C[i][j]/c
    def conv(f,g):
        d={}
        for a,t in f.items():
            for b,u in g.items():
                d[a+b]=d.get(a+b,0)+t*u
        return {k:r for k,r in d.items() if r}
    p=conv(s,h)
    def entry(a,b):
        return [[{} for j in range(b)] for i in range(a)]
    def increase(out,poly,factor,shift):
        for a,t in poly.items():
            out[a+shift]=out.get(a+shift,0)+t*factor
    def outer(T,poly,factor=1):
        A=entry(18,18)
        rows=[[(v[i],w) for i,w in enumerate(row) if w] for row in T]
        for i,a in enumerate(rows):
            for j,b in enumerate(rows):
                for u,w in a:
                    for r,t in b:
                        increase(A[i][j],poly,factor*w*t,u+r)
        return A
    center=outer(mul(R,C),s,-1/c)
    As=[center]+[outer(T,h) for T in L]
    star=entry(18,18)
    for i,j in product(range(18),repeat=2):
        increase(center[i][j],p,Q[i][j],0)
        if i==j:
            increase(star[i][j],p,1,0)
        for A in As:
            increase(star[i][j],A[i][j],-1,0)
    As.append(star)
    # Scale once to work with integers throughout the product checks.
    den=lcm(*(t.denominator for A in As for row in A for f in row for t in f.values()),
            *(t.denominator for t in p.values()))
    def clear(f):
        return {a:int(t*den) for a,t in f.items() if t}
    p=clear(p)
    As=[[[clear(f) for f in row] for row in A] for A in As]
    for i,A in enumerate(As):
        assert A==transpose(A)
        for j,B in enumerate(As):
            for a,b in product(range(18),repeat=2):
                out={}
                for t in range(18):
                    if A[a][t] and B[t][b]:
                        for u,w in A[a][t].items():
                            increase(out,B[t][b],w,u)
                assert {u:w for u,w in out.items() if w}==(conv(p,A[a][b]) if i==j else {})
    print("Coefficient identities for all 25 ordered polynomial matrix products verified.")

def embeddings():
    T=eye(18)
    for j,u,w,sgn in [(1,2,1,1),(1,5,4,-1),(2,3,5,1),(2,4,0,-1)]:
        i=6*j+u
        T[i][i]=F(4,5)
        T[w][i]=sgn*F(3,5)
    L=[ [row[i:i+6] for row in T] for i in (0,6,12)]
    R=mul(eliminate(transpose(T)), eye(6)*3)
    C=eliminate(mul(transpose(R),R),True)
    Q=mul(R,C,transpose(R))
    assert Q==transpose(Q)==mul(Q,Q) and tr(Q)==6
    for j,A in enumerate(L):
        assert mul(transpose(R),A)==mul(transpose(A),A)==eye(6)
        for k in range(j+1,3):
            cross=scale(0,eye(6))
            for m,u,w,sgn in [(1,2,1,1),(1,5,4,-1),(2,3,5,1),(2,4,0,-1)]:
                if j==0 and k==m:
                    cross[w][u]=sgn*F(3,5)
            assert mul(transpose(A),L[k])==cross
    assert F(2,15)<=C[3][3]<=F(8,15)
    assert sum(abs(t) for row in C for t in row)<=144*C[3][3]
    print("Embedding, dual and cross blocks exact. c0 =", C[3][3])
    symbolic(R,C,L,Q)
    for x,y,z,e in [(0,0,0,F(1)),(1,1,1,F(1)),(1,-2,3,F(1,2)),
                    (2,0,-1,F(1,3)),(-1,-1,-1,F(1,5)),(3,4,2,F(1,16))]:
        X,Y,Z=e*x,e*y,e*z
        v=[[t] for t in (X*Y,Y*Z,Z*X,F(1),Z,X*Y*Z)]
        vv=mul(v,transpose(v))
        s=tr(vv)
        q=tr(mul(C,vv))
        h=q/C[3][3]
        p=s*h
        A=[sub(scale(p,Q),scale(s/C[3][3],mul(R,C,vv,C,transpose(R))))]
        A.extend(scale(h,mul(t,vv,transpose(t))) for t in L)
        A.append(sub(scale(p,eye(18)),add(*A)))
        assert [tr(B)/p for B in A]==[5,1,1,1,10]
        for i,B in enumerate(A):
            assert transpose(B)==B
            for j,D in enumerate(A):
                assert mul(B,D)==scale(p if i==j else 0,B)
        M=mul(transpose(L[0]),A[1],L[0])
        assert M==scale(h,vv)
        score=sum(M[i][i] for i in range(3))/e**4+M[3][3]-4*M[3][5]/e**3
        assert score==h*(1+(x*y)**2+(y*z)**2+(z*x)**2-4*x*y*z)
    print("All ordered products, ranks, pullback and separator exact at six test points.")

def grid():
    # Pairs of ordinary integers, no complex floating point.
    def times(x,y):
        a,b=x
        c,d=y
        return a*c-b*d,a*d+b*c
    def ip(x,y):
        return times((x[0],-x[1]),y)
    def norm(x):
        return x[0]**2+x[1]**2
    rows=[0,0]
    points=[(0,0),(1,0),(-1,0),(0,1),(0,-1),(2,0),(0,2),(-2,0),(1,1)]
    for v in product(points,repeat=6):
        a,b,c,d,e,f=v
        if ip(b,c)!=ip(e,f) or ip(f,d)!=ip(a,e):
            continue
        rows[int((0,0) in v)]+=1
        assert norm(ip(d,f))**2==norm(a)*norm(b)*norm(c)*norm(d)
        assert sum(map(norm,v[:4]))>=4*ip(d,f)[0]
    assert rows==[1100,4093]
    print("Gaussian integer grid, feasible tuples without / with a zero coordinate:", *rows)

def moments():
    m=[[1,2,2,2],[2,16,1,1],[2,1,16,1],[2,1,1,16]]
    for a in (m,[[2,F(5,4)],[F(5,4),1]]):
        eliminate(sub(a,scale(F(1,8),eye(len(a)))),True)
    assert 1+3-4*F(5,4)==-1
    print("Both low moment blocks exceed I/8. Quartic value = -1.")
    for k in (2,18,19,40):
        D=12*k
        N=(D+1)**3
        B=1
        while B<(128*N)**2:
            B*=4
        assert 16*864**(2*k)<B**(D+5)
        for j in range(1,24*k-6+1):
            assert j+4<=2*D and j*j+13*j<=2*j*(D+7)
        print("k =",k,"D =",D,"B = 2^%d"%(B.bit_length()-1),
              "epsilon = 2^-%d"%((B.bit_length()-1)*(2*D+12)))
if __name__=="__main__":
    embeddings()
    grid()
    moments()
    print("Finite tests only. No full tensor array or optimizer is used.")
