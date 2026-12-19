"""Exhaust the low spectral region using Neumann test polynomials and a complement estimate.
NumPy proposes trial columns. All acceptance decisions use Arb or exact rational arithmetic.
"""
import itertools, sys
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
import numpy as np
from flint import arb, acb, arb_mat, acb_mat, ctx
ctx.prec=144

def rat(x):
    return arb(x.numerator)/x.denominator

def upper_norm(a):
    b=a.conjugate().transpose()*a
    return [abs(b[i,i]).upper().sqrt().upper() for i in range(b.ncols())]

def inner_coords(l,n):
    # Cholesky of the radial monomial Gram matrix, G = H^t H.
    H=arb_mat(n,n)
    for i in range(n):
        for j in range(i,n):
            z=arb(1)/(2*l+2*i+2*j+3)-sum(H[k,i]*H[k,j] for k in range(i))
            H[i,j]=z.sqrt() if i==j else z/H[i,i]
        assert H[i,i]>0
    return H

def polynomials(m,L,N):
    # N Neumann polynomials per angular channel, powers 0..N.
    # The first k vectors have identity solid moments, the others zero.
    k=3-m
    n=N+2
    cols=(L-m+1)*N
    rows=(L-m+2)*n
    U,A,Z=[arb_mat(rows,cols) for i in range(3)]
    E=arb_mat(rows,k)
    ix=k
    Hs={l:inner_coords(l,n) for l in range(m,L+2)}
    def coupling(l):
        return (arb((l+1)**2-m*m)/((2*l+1)*(2*l+3))).sqrt()
    for l in range(m,L+1):
        H=Hs[l]
        first=(l-m)*n
        if l<=2:
            E[first,l-m]=1
        orth=[]
        for j in range(N):
            C=arb_mat(n,1)
            C[j,0]=1
            C[j+1,0]=-arb(l+2*j)/(l+2*j+2)
            if l<=2 and j==0:
                B=C/(H*C)[0,0]
                C=B
                col=l-m
            else:
                if l<=2:
                    C=C-B*(H*C)[0,0]
                for v,w in orth:
                    C=C-v*(w.transpose()*(H*C))[0,0]
                v=H*C
                C=C/((v.transpose()*v)[0,0].sqrt())
                orth.append((C,H*C))
                col=ix
                ix+=1
            X=arb_mat(n,1)
            Y=arb_mat(n,1)
            for i in range(n-1):
                X[i,0]=-2*(i+1)*(2*l+2*i+3)*C[i+1,0]
                Y[i+1,0]=C[i,0]
            pieces=[(U,first,H*C),(A,first,H*X),
                    (Z,first+n,(Hs[l+1]*C)*coupling(l))]
            if l>m:
                pieces.append((Z,first-n,(Hs[l-1]*Y)*(-coupling(l-1))))
            for mat,offset,u in pieces:
                for i in range(n):
                    mat[offset+i,col]=u[i,0]
    assert ix==cols
    return U,A,Z,E,n

@lru_cache(None)
def setup(m,L,N):
    with ctx.workprec(760):
        U,A,Z,E,n=polynomials(m,L,N)
    def approx(M):
        return np.array([[float(x.mid()) for x in row] for row in M.tolist()])
    approxU,approxA,approxZ=map(approx,(U,A,Z))
    k=3-m
    tests=approxU[:,k:].T
    return tuple(map(acb_mat,(U,A,Z,E))),n, [tests @ v for v in (approxU,approxA,approxZ)]

def witness(m,g,t,L,N):
    (U,A,Z,E),n,(H,K,S)=setup(m,L,N)
    k=3-m
    T=K+float(g.mid())*S-complex(t.mid())*H
    B=T[:,k:]
    Y=np.vstack((np.eye(k),np.linalg.solve(B,-T[:,:k])))
    def jtranspose(x):
        a=x.transpose()
        for i in range(a.nrows()):
            for j in range(a.ncols()):
                if (j//n)%2:
                    a[i,j]=-a[i,j]
        return a
    def project(x):
        return x-E*(E.transpose()*x)
    C=acb_mat(Y.tolist())
    u=U*C
    z=Z*C
    r=A*C+z*g-u*t
    jt=jtranspose(u)
    basic=jt*r,jt*z,-(jt*u),upper_norm(project(r)),upper_norm(u-E),upper_norm(project(z))
    def second():
        V=acb_mat(np.vstack((np.zeros((k,k)),np.linalg.solve(B,H @ Y))).tolist())
        v=U*V
        f=project(A*V+(Z*V)*g-v*t-u)
        L0=-jt*v
        G0=jtranspose(v)*z
        return L0+L0.transpose(),G0+G0.transpose(),upper_norm(f),upper_norm(v)
    return basic,second

def rotate(w):
    # Nonsingular congruence. Test with an approximate right singular basis.
    (D,Dg,Dt,r,q,h),second=w
    k=len(r)
    if k==1:return w
    Q=acb_mat(np.linalg.svd(np.array([[complex(x.mid()) for x in row] for row in D.tolist()]))[2].conj().T.tolist())
    assert Q.det().is_finite() and 0 not in Q.det()
    def weights(a):
        return [sum(abs(Q[i,j])*a[i] for i in range(k)).upper() for j in range(k)]
    return (Q.transpose()*D*Q,Q.transpose()*Dg*Q,Q.transpose()*Dt*Q,weights(r),weights(q),weights(h)),None

def determinant(D):
    # Each entry is (value, dx, dg, dxx, dxg).
    k=len(D)
    a=b=c=d=e=acb(0)
    for pi in itertools.permutations(range(k)):
        s=(-1)**sum(pi[i]>pi[j] for i in range(k) for j in range(i+1,k))
        f,u,v,w,z=acb(s),0,0,0,0
        for i,j in enumerate(pi):
            F0,Fu,Fv,Fw,Fz=D[i][j]
            f,u,v,w,z=f*F0,u*F0+f*Fu,v*F0+f*Fv,w*F0+2*u*Fu+f*Fw,z*F0+v*Fu+u*Fv+f*Fz
        a+=f;b+=u;c+=v;d+=w;e+=z
    return a,b,c,d,e

def enclose(m,g,t,w,G,X,Y,full=False):
    (D,Dg,Dt,r,q,h),second=w
    k=3-m
    T=(X*X+Y*Y).sqrt().upper()
    gap=20-t.real-X
    assert gap>0
    dg,dt=arb(0,G),acb(arb(0,X),arb(0,Y))
    R=[(r[i]+G*h[i]+T*q[i]).upper() for i in range(k)]
    p=[(b/gap).upper() for b in R]
    def err(v):
        a=arb(0,v.upper())
        return acb(a,a)
    def approx(i,j):
        return D[i,j]+Dg[i,j]*dg+Dt[i,j]*dt+err(R[i]*p[j])
    if not full:
        b=acb_mat([[approx(i,j) for j in range(k)] for i in range(k)])
        if 0 not in b.det() and b.det().is_finite():return True
        # A left preconditioner for interval nonsingularity
        try:
            C=b.mid().inv().mid()
            H=C*b
            if all(abs(H[i,i])>sum(abs(H[i,j]) for j in range(k) if i!=j) for i in range(k)):return True
        except (ZeroDivisionError,ValueError):pass
    else:
        Dtt,Dgt,s,v=second()
        z=[((s[i]+(T+G)*v[i]+p[i])/gap).upper() for i in range(k)]
        def loss(i,j,a):
            return z[i]*(a[j]+p[j])+v[i]*p[j]+z[j]*(a[i]+p[i])+v[j]*p[i]
    def entry(i,j):
        return (approx(i,j),
                Dt[i,j]+err(p[i]*q[j]+q[i]*p[j]+p[i]*p[j]),
                Dg[i,j]+err(p[i]*h[j]+h[i]*p[j]+p[i]*p[j]),
                Dtt[i,j]+err(loss(i,j,q)) if full else 0,
                Dgt[i,j]+err(loss(i,j,h)) if full else 0)
    out=determinant([[entry(i,j) for j in range(k)] for i in range(k)])
    assert all(v.is_finite() for v in out)
    return out if full else (0 not in out[0] or 0 not in out[1])

roots=[(0,F('5.62262239400526'),F('2.59580215043868')),
       (1,F('11.98552186222163'),F('9.05494441056401')),
       (2,F('20.05687854961989'),F('18.33738542780021')),
       (0,F('23.79512501032004'),F('16.70391873520038'))]
radius=F(1,128)
def root(m,a,b):
    g,t=rat(a),acb(rat(b))
    w=witness(m,g,t,22,14)
    h=rat(radius)
    d,dx,dg,dxx,dxg=enclose(m,g,t,w,h,h,h,True)
    assert 0 not in dg and 0 not in dxx
    B=acb_mat([[dg,dx],[dxg,dxx]])
    C=acb_mat([[1/B[0,0].real.mid(),0],[0,1/B[1,1].real.mid()]])
    R=acb_mat([[1,0],[0,1]])-C*B
    v0,v1,*_=enclose(m,g,t,w,arb(0),arb(0),arb(0),True)
    v=C*acb_mat([[v0],[v1]])
    for r in [h,arb(1)/10**7]:
        assert all(abs(v[i,0])+r*(abs(R[i,0])+abs(R[i,1]))<r for i in range(2)),(m,v,R)
    print('unique real double point',m,a,b,flush=True)

def check(m,real,part=0,parts=1):
    hi=F('18.5')
    lo=F([2,7,15][m] if real else ['8.75','13.75','17.75'][m])
    start=((F(part*240,parts),F((part+1)*240,parts)),(lo,hi),(F(0),F(0 if real else 240)))
    stack=[start]
    c=Counter()
    while stack:
        box=stack.pop()
        c['nodes']+=1
        if c['nodes']%10000==0:print('progress',m,part,c['nodes'],flush=True)
        if box[2][0]>box[0][1]:
            c['imag']+=1
            continue
        cen=[(a+b)/2 for a,b in box]
        widths=[(b-a)/2 for a,b in box]
        if any(mm==m and abs(cen[0]-a)+widths[0]<=radius and abs(cen[1]-b)+widths[1]<=radius and box[2][1]<=radius for mm,a,b in roots):
            c['root']+=1
            continue
        g,x,y=map(rat,cen)
        t=acb(x,y)
        longest=max(widths)
        if longest<=6:
            sizes=[(7,5),(12,9),(18,13),(25,16)]
            if cen[0]>55:sizes=sizes[1:]
            good=False
            for l,n in sizes:
                w=witness(m,g,t,l,n)
                if enclose(m,g,t,w,*map(rat,widths)):
                    c['L'+str(l)]+=1
                    good=True
                    break
                if max(w[0][3])<rat(longest/4) or (longest>=2 and l>=12):break
            if not good and m<2 and enclose(m,g,t,rotate(w),*map(rat,widths)):
                c['rotated']+=1
                good=True
            if good:continue
            if longest<F(1,100000):raise ValueError((box,w[0][3]))
        j=widths.index(longest)
        left,right=map(list,(box,box))
        left[j]=(box[j][0],cen[j]);right[j]=(cen[j],box[j][1])
        stack.extend((right,left))
    print('exhausted',m,'real' if real else 'complex',part,parts,dict(c),flush=True)

if __name__=='__main__':
    assert __debug__
    for row in roots:root(*row)
    for m in (0,1,2):
        for real in (True,False):check(m,real)
