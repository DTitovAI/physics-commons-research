"""Integer certificate for the real octonion algorithm. Python 3, no dependencies."""
from decimal import Decimal, localcontext
from pathlib import Path
import json
from itertools import combinations

if not __debug__:
    raise RuntimeError("Please run with assertions enabled")
Q = 10 ** 60
FREE = (7, 18, 23)
VARS = [i for i in range(31) if i not in FREE]
N = 92

def tr(A):
    return list(zip(*A))

def prod(A, B):
    cols = tr(B)
    return [[sum(x*y for x, y in zip(a, b)) for b in cols] for a in A]

def add(A, B, sign=1):
    return [[x+sign*y for x, y in zip(a, b)] for a, b in zip(A, B)]

def table(n, val=0):
    return [[val]*n for i in range(n)]

def eye(n, diag=1):
    return [[diag*int(i==j) for j in range(n)] for i in range(n)]

def scale(k, A):
    return [[k*t for t in a] for a in A]

def quat(v, left):
    a,b,c = v
    d = 1 if left else -1
    return [[0,-a,-b,-c],[a,0,-d*c,d*b],[b,d*c,0,-d*a],[c,-d*b,d*a,0]]

def block(A,B,C,D):
    return [list(a)+list(b) for a,b in list(zip(A,B))+list(zip(C,D))]

def hmat(k):
    L = quat(eye(3)[k], True)
    Z = table(4)
    return block(Z,scale(-1,L),L,Z)

def construction(t, j=None):
    # value, or directional derivative in coordinate j with direction one.
    # An input entry t is an integer numerator in units of 1/Q.
    delta = [Q*int(i==j) for i in range(31)]
    R = quat(t[:3],False)
    dR = quat(delta[:3],False)
    M = [scale(Q**6,hmat(k)) if j is None else table(8) for k in range(3)]
    for side in [0,1]:
        sign = 1-2*side
        L = scale(sign,quat(t[3:6],True))
        dL = scale(sign,quat(delta[3:6],True))
        # D = (I+iR)(I+iL), in units of 1/Q^2.
        A = add(eye(4,Q*Q),prod(R,L),-1)
        B = scale(Q,add(R,L))
        dA = scale(-1,add(prod(dR,L),prod(R,dL)))
        dB = scale(Q,add(dR,dL))
        c,e,dc = (t[6],Q,delta[6]) if side else (Q,0,0)
        for col in range(4):
            x,y,dx,dy = [[a[col] for a in mat] for mat in [A,B,dA,dB]]
            F,G,dF,dG = [table(4) for _ in range(4)]
            for a in range(4):
                for b in range(4):
                    re = x[a]*x[b]-y[a]*y[b]
                    im = x[a]*y[b]+y[a]*x[b]
                    dr = dx[a]*x[b]+x[a]*dx[b]-dy[a]*y[b]-y[a]*dy[b]
                    di = dx[a]*y[b]+x[a]*dy[b]+dy[a]*x[b]+y[a]*dx[b]
                    F[a][b],G[a][b] = c*re-e*im,c*im+e*re
                    dF[a][b],dG[a][b] = dc*re+c*dr-e*di,dc*im+c*di+e*dr
            C = block(F,G,G,scale(-1,F))
            dC = block(dF,dG,dG,scale(-1,dF))
            for k in range(3):
                pos = 7+8*k+side*4+col
                U = scale(t[pos],C) if j is None else add(scale(delta[pos],C),scale(t[pos],dC))
                M[k] = add(M[k],U,-1)
    return M

def residual(M,S):
    H,U,V=M
    P=add(prod(H,S),scale(Q,U),-1)
    T=prod(V,S)
    return sum(P,[])+[T[i][j]-T[j][i] for i,j in combinations(range(8),2)]

def eval_system(x):
    assert len(x)==95 and all(type(v) is int for v in x)
    S=[x[i:i+8] for i in range(31,95,8)]
    M=construction(x)
    f=residual(M,S)
    cols=[residual(construction(x,i),S) for i in VARS]
    for k in range(64):
        D=table(8)
        D[k//8][k%8]=Q
        cols.append(residual((M[0],table(8),M[2]),D))
    J=tr(cols)
    assert len(J)==N and all(len(a)==N for a in J) and len(f)==N
    return f,J,M,S

def approximate_inverse(J):
    # Only a proposal. The actual inverse-defect test below uses integers.
    with localcontext() as ctx:
        ctx.prec=95
        n=len(J)
        A=[[Decimal(x)/Q**7 for x in r]+list(map(Decimal,e)) for r,e in zip(J,eye(n))]
        for i in range(n):
            k=max(range(i,n),key=lambda j:abs(A[j][i]))
            A[i],A[k]=A[k],A[i]
            p=A[i][i]
            A[i]=[v/p for v in A[i]]
            for j in range(n):
                if j==i or not A[j][i]:
                    continue
                p=A[j][i]
                A[j]=[v-p*y for v,y in zip(A[j],A[i])]
        return [[int(round(v*Q)) for v in a[n:]] for a in A]

def norm(A):
    return max(sum(map(abs,row)) for row in A)

def det(A):
    # fraction-free elimination
    B=[list(r) for r in A]
    n=len(B)
    prev=sgn=1
    for i in range(n-1):
        k=next(k for k in range(i,n) if B[k][i])
        if i!=k:
            B[k],B[i]=B[i],B[k]
            sgn=-sgn
        pivot=B[i][i]
        for j in range(i+1,n):
            for z in range(i+1,n):
                num=B[j][z]*pivot-B[j][i]*B[i][z]
                q,r=divmod(num,prev)
                assert r==0
                B[j][z]=q
        prev=pivot
    return sgn*B[-1][-1]

def check(x):
    f,J,M,S=eval_system(x)
    Y=approximate_inverse(J)
    den=Q**8
    # x -> x - (Y/Q) F(x), radius 1/R in max norm.
    R=10**36
    assert max(map(abs,x))<15*Q
    assert all(abs(x[k])*100>Q for k in (3,4,5))
    assert sum(y*y for y in x[:3])<Q**2//2 and sum(y*y for y in x[3:6])<Q**2//2
    assert max(map(abs,x[7:31]))<5*Q
    B=42*65552*16**5
    defect=norm(add(eye(N,den),prod(Y,J),-1))
    delta=norm(prod(Y,[[t] for t in f]))
    assert 4*delta*R<den
    assert 4*defect<den
    assert 4*norm(Y)*B<Q*R
    print('center coordinates / variables / residuals',len(x),len(VARS)+64,len(f))
    print('max norm of preconditioner below',norm(Y)//Q+1)
    print('integer bounds for displacement, defect, derivative variation passed')
    # Each determinant has entries <= 32 and perturbation <= 6*4097*16^5/R.
    # A common crude bound 8! 8 M^7 times entry variation suffices if the
    # coordinate box is small enough. Use the tighter entry bound for S.
    d=abs(det(M[0]))
    assert all(abs(v)<15*Q**6 for row in M[0] for v in row)
    assert d*R>40320*8*16**7*6*4097*16**5*Q**48
    print('H nonsingular')
    markers=[-30,-15,-9,-8,0,17,26,40,110]
    signs=[]
    for a in markers:
        A=add(eye(8,a*Q),scale(10,S),-1)
        d=det(A)
        assert abs(d)*R>40320*8*32**7*(10*Q)**8
        signs.append(1 if d>0 else -1)
    assert all(a*b==-1 for a,b in zip(signs,signs[1:]))
    print('markers times 10',markers)
    print('characteristic signs',signs)
    print('all strict inequalities passed')
if __name__=='__main__':
    check(json.loads(Path(__file__).with_name('center.json').read_text()))
