"""Python 3.9+, SymPy 1.13.3. Polynomial isolation and integer bounds.
Only rational/integer comparisons certify the inequalities. Float is used
for display and for suggesting skew matrices whose residuals are checked.
"""
import sympy as sp
from fractions import Fraction as Q
from math import factorial, isqrt, prod
from itertools import product
R=sp.Rational
g,z=sp.symbols('g z')
def basis(n):
    return [(i,m-i) for m in range(n+1) for i in range(m,-1,-1)]
def degree(w):
    return sum(w[0])-sum(w[1])
def fac(x):return factorial(x[0])*factorial(x[1])
states=basis(2)
S=list(product(states,states))
pop=[x for x in S if degree(x)==0]
low=[x for x in S if degree(x)==1]
big=[x for x in product(basis(3),states) if degree(x)==1]
n=6
def gen(L,exchange,shift=0):
    idx={w:i for i,w in enumerate(L)}
    M=sp.zeros(len(L))
    def put(x,y,f):
        if f!=0:M[idx[(x,y)],j]+=f
    def u(w):return (R(4,5),R(7,11))[w[0]] if sum(w)<2 else 1
    def v(w):return (R(3,5),R(6,11))[w[0]]
    for j,(x,y) in enumerate(L):
        a,b=x;c,d=y
        put(x,y,R(50,9)*(u(x)*u(y)-1)-R(a+c+20*(b+d),2)+shift*(a-c))
        put((a-1,b),(c-1,d),a*c)
        put((a,b-1),(c,d-1),20*b*d)
        if sum(x)<2 and sum(y)<2:put((a+1,b),(c+1,d),R(50,9)*v(x)*v(y))
        put((a-1,b+1),y,exchange*a)
        put((a+1,b-1),y,-exchange*b)
        put(x,(c-1,d+1),exchange*c)
        put(x,(c+1,d-1),-exchange*d)
    return M

def inside(a,b,d):return max(abs(a-d),abs(b-d))
def ub(f,x):
    # Horner enclosure of a univariate polynomial on a rational interval
    lo=hi=0
    for c in sp.Poly(f,g).all_coeffs():
        w=[k*v for k in (lo,hi) for v in x]
        lo=min(w)+c;hi=max(w)+c
    return lo,hi
def certify_matrix(M,X,Y):
    # All entries affine in g,z. Verify invertibility by a Neumann test.
    def center(x):
        t=(x[0]+x[1])/2
        return R(sp.floor(t*10**15),10**15)
    a,b=center(X),center(Y)
    norm=lambda A:max(sum(abs(u) for u in A.row(i)) for i in range(A.rows))
    B=M.subs({g:a,z:b})
    E=norm(M.diff(g))*inside(*X,a)+norm(M.diff(z))*inside(*Y,b)
    assert norm(B.inv(method='DM'))*E<1

def visible(X,f):
    # The linear penultimate subresultant identifies the double pole.
    sr=sp.subresultants(f,sp.diff(f,z),z)
    h=sp.Poly(sr[-2],z)
    assert h.degree()==1
    aa=ub(h.nth(1),X);bb=ub(-h.nth(0),X)
    assert aa[0]*aa[1]>0
    roots=[u/v for u in bb for v in aa]
    Y=(min(roots),max(roots))
    assert -R(564,100)<Y[0]<=Y[1]<-R(563,100)
    A=gen(pop,g)
    A[0,:]=sp.Matrix([[fac(i) if i==j else 0 for i,j in pop]])
    e0=sp.eye(len(pop))[:,0]
    B=sp.zeros(len(big),len(pop));C=sp.zeros(1,len(big))
    # Source [a^dagger,rho_ss], readout Tr(a rho).
    for j,(x,y) in enumerate(pop):
        B[big.index(((x[0]+1,x[1]),y)),j]+=1
        if y[0]:B[big.index((x,(y[0]-1,y[1]))),j]-=y[0]
    for j,(x,y) in enumerate(big):
        if (x[0]-1,x[1])==y:C[0,j]=x[0]*fac(y)
    H=z*sp.eye(len(big))-gen(big,g)
    zero=sp.zeros
    N=A.row_join(zero(len(pop),len(big))).col_join((-B).row_join(H))
    N=N.row_join(e0.col_join(zero(len(big),1)))
    N=N.col_join(zero(1,len(pop)).row_join(C).row_join(zero(1,1)))
    certify_matrix(A,X,Y)
    certify_matrix(N,X,Y)
    # Ordinary detuning inserts i times the difference of A occupations.
    # In the low block the determinant derivative is linear in the diagonal
    # insertion. Bound it at the midpoint by exact polynomial derivatives.
    L=z*sp.eye(8)-gen(low,g)
    dh=-sum((x[0]-y[0])*L.minor_submatrix(i,i).det(method='domain-ge')
            for i,(x,y) in enumerate(low))
    for fn in (dh,sp.diff(f,g),sp.diff(f,z,2)):
        a,b=0,0
        for v in sp.Poly(fn,z).all_coeffs():
            w=[u*t for u in (a,b) for t in Y]
            r=ub(v,X)
            a=min(w)+r[0];b=max(w)+r[1]
        assert a*b>0
    print('Bright double pole %.9f at g %.9f. Detuning derivative nonzero.'%(float(Y[0]),float(X[0])))

def candidates():
    f=gen(low,g).charpoly(z).as_expr()
    q=[(z+R(105,4))**2-j*j*(R(19,4)**2-g*g) for j in (1,3,5)]
    assert sp.expand(gen(big,g).charpoly(z).as_expr()-f*q[0]**3*q[1]**2*q[2])==0
    polys=[sp.discriminant(f,z)]+[sp.resultant(f,h,z) for h in q]+[4*g-19]
    roots=[]
    for kind,u in enumerate(polys):
        assert u.subs(g,0)!=0
        isol=sp.intervals(u,eps=R(1,10**65))
        for (a,b),m in isol:
            if b<0:continue
            assert 0<a<=b and (b<R(1,5) or a>R(1,5))
            if kind==0 and R(496,100)<a<b<5:visible((a,b),f)
            roots.append((a,b,kind))
    roots.sort()
    assert [sum(k==j for a,b,k in roots) for j in range(5)]==[4,4,3,3,1]
    assert all(roots[i][1]<roots[i+1][0] for i in range(len(roots)-1))
    assert sum(1 for a,b,k in roots if k==0 and R(496,100)<a<b<5)==1
    return roots

# Fixed-point enclosures for a joint exponential and derivative.
from math import comb
U=10**47
P=10**25
def eye(m,mult=1):return [[mult*int(i==j) for j in range(m)] for i in range(m)]
def tr(A):return list(zip(*A))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mm(A,B):
    rows=tr(B)
    return [[dot(a,b) for b in rows] for a in A]
def size(A):return max(sum(map(abs,row)) for row in A)
def ceil(a,b):return -(-a//b)
def scaled(A,d):return [[x//d for x in row] for row in A]
def add(A,B):return [[x+y for x,y in zip(a,b)]for a,b in zip(A,B)]
def exponential(V,h):
    # Rows of h are exact to <2/U per entry. All errors use the infinity norm.
    m=len(h)
    assert size(h)+2*m<U
    Z=eye(m,U)
    err=0
    S=Z
    se=0
    for j in range(1,56):
        err=ceil(err*U+size(Z)*2*m,U*j)+m
        Z=scaled(mm(Z,h),U*j)
        S=add(S,Z)
        se+=err
    se+=ceil(3*U,factorial(56))
    for j in range(7):
        se=ceil((2*size(S)+se)*se,U)+m
        S=scaled(mm(S,S),U)
    assert se*10**32<U
    n=len(V)
    return {(o,i):(S[u][v],S[u][v+n],se) for u,o in enumerate(V) for v,i in enumerate(V)}
def channel(lo,hi):
    assert hi-lo<=R(1,10**65)
    E={}
    for k in range(-2,3):
        V=[w for w in S if degree(w)==k]
        A=gen(V,lo)
        D=sp.diag(*[x[0]-y[0] for x,y in V])
        M=A.row_join(D).col_join(sp.zeros(len(V)).row_join(A))
        assert max(abs(t) for t in gen(V,1)-gen(V,0))<20
        h=[[int(sp.floor(x*7*U/1280)) for x in row] for row in M.tolist()]
        E.update(exponential(V,h))
    J=eye(36,0);H=eye(36,0)
    eta=Q(4,5)
    for i,(r,x) in enumerate(S):
        for j,(s,y) in enumerate(S):
            if sum(r)-sum(x)!=sum(s)-sum(y):continue
            values=[Q(0),Q(0)]
            err=Q(0)
            for p,q in basis(2-max(sum(x),sum(y))):
                a,b=x[0]+p,x[1]+q
                c,d=y[0]+p,y[1]+q
                u,v,e=E[(((a,b),(c,d)),(r,s))]
                factor=comb(a,p)*comb(c,p)*factorial(p)*comb(b,q)*comb(d,q)*factorial(q)*(1-eta)**(p+q)
                values[0]+=factor*u;values[1]+=factor*v
                err+=factor*e
            square=eta**(sum(x)+sum(y))*Q(fac(x)*fac(y),fac(r)*fac(s))
            amp=isqrt(U**2*square.numerator//square.denominator)
            for A,c in zip((J,H),values):
                est=c*amp*P/U**2
                a=round(est)
                # Error <1/P includes dyad normalization and output loss.
                assert abs(est-a)+((amp+1)*err+abs(c))*P/U**2<1
                A[i][j]=a
    for i in range(36):
        for j in range(i,36):
            a=J[i][j];b=H[i][j]
            assert abs(a-J[j][i])<2 and abs(b+H[j][i])<2
            J[j][i]=a;H[j][i]=-b
    for i in range(6):
        for j in range(6):
            assert abs(sum(J[6*i+l][6*j+l] for l in range(6))-P*int(i==j))<=6
            assert abs(sum(H[6*i+l][6*j+l] for l in range(6)))<=6
    return J,H
def positive(A):
    # Bareiss elimination. Every leading principal minor must be positive.
    m=len(A)
    assert all(A[i][j]==A[j][i] for i in range(m)for j in range(i))
    T=[list(row) for row in A]
    d=1
    for k in range(m):
        p=T[k][k]
        assert p>0,('nonpositive pivot',m,k)
        for i in range(k+1,m):
            for j in range(k+1,m):
                T[i][j],r=divmod(T[i][j]*p-T[i][k]*T[k][j],d)
                assert r==0
        d=p
def choose(A,b):
    # Suggestion only, no float comparison is used in a certificate.
    m=len(b)
    for k in range(m):
        j=max(range(k,m),key=lambda i:abs(A[i][k]))
        A[k],A[j]=A[j],A[k];b[k],b[j]=b[j],b[k]
        v=A[k][k]
        for i in range(k+1,m):
            x=A[i][k]/v
            if not x:continue
            b[i]-=x*b[k]
            for j in range(k+1,m):A[i][j]-=x*A[k][j]
    for i in reversed(range(m)):
        b[i]=(b[i]-sum(A[i][k]*b[k]for k in range(i+1,m)))/A[i][i]
    return b
def sub(M,t):return [[M[i][j] for j in t] for i in t]
def blocks(weights):
    for k in range(-2,3):
        yield [i for i,w in enumerate(S) if degree(w)==k and weights[i//6]]
W=10**19
def cert(J,D,weights):
    # Solve for a real skew X with Y_ij=X_ij/weights_i. Certify the rounded Y.
    Y=eye(36,0)
    active=[i for i in range(36)if weights[i//6]]
    for t in blocks(weights):
        js=sub(J,t)
        for i in range(len(t)):js[i][i]-=P//10**10+36
        positive(js)
        ids=[(i,j)for i in t for j in t if i<j]
        lkp={v:j for j,v in enumerate(ids)}
        A=[];b=[]
        for i,j in ids:
            row=[0.]*len(ids)
            for a,h,sign in [(i,j,1),(j,i,-1)]:
                for c in t:
                    if c==a:continue
                    key=(a,c)if a<c else (c,a)
                    row[lkp[key]]+=sign*(1 if a<c else -1)*J[c][h]/(P*weights[a//6])
            A.append(row);b.append(2*D[i][j]/P)
        x=choose(A,b)
        for u,(i,j) in zip(x,ids):
            a,b=weights[i//6],weights[j//6]
            m=round(W*u/(a*b))
            Y[i][j]=b*m
            Y[j][i]=-a*m
            assert a*Y[i][j]==-b*Y[j][i]
    H=mm(Y,J)
    residual=max(abs(2*W*D[i][j]-H[i][j]+H[j][i]) for i in active for j in active)
    assert (residual+2*W+2*size(Y))*10**13 < 2*W*P
    M=mm(H,tr(Y))
    # Bound errors of the rounded Choi matrix in Tr_out(Y J Y^T).
    assert 36*size(Y)**2*10**14 < W**2*P
    return [[sum(M[6*i+k][6*j+k] for k in range(6))for j in range(6)]for i in range(6)]
def compare(a,b,label):
    J,D=channel(a,b)
    D0=W**2*P
    probs=[39,22,0,39,0,0]
    H=cert(J,D,probs)
    q=sum(t*H[i][i] for i,t in enumerate(probs))
    val=Q(q,100*D0)
    assert 0<val<1
    if label=='regular':assert val>Q(1918,10000)
    else:
        # Certify an affine upper bound in photon number at mean one.
        weights=[384,232,1,384,1,1] if b<1 else [360,280,1,360,1,1]
        B=cert(J,D,weights)
        assert all(B[i][j]==0 for i in range(6) for j in range(6) if sum(states[i])!=sum(states[j]))
        cap=188*D0//1000
        assert B[0][0]>0
        for t,c in [([1,2],cap),([3,4,5],2*cap-B[0][0])]:
            mat=sub(B,t)
            positive([[c*int(i==j)-x for j,x in enumerate(row)]for i,row in enumerate(mat)])
    return val
if __name__=='__main__':
    roots=candidates()
    print('Distinct candidates',len(roots))
    for a,b,kind in [(R(1,5),R(1,5),'regular')]+roots:
        info=compare(a,b,kind)
        print('%10s  g=%.9f  fixed-probe center=%.9f'%(kind,float(a),float(info)),flush=True)
    print('Regular F > .1917, every candidate optimized F < .1881')
    print('PASS')
