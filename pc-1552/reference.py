"""Uniform all-input extension of the two-pass certificate. Called by verify.py."""
from itertools import product
from math import factorial as fact, comb
from fractions import Fraction as Q

# v is the verify module. This explicit argument also works with python -I via runpy.
def prove(v,ts,regular):
    P,I,F,W0=v.P,v.I,v.F,v.norm
    mm=v.mm
    eta=P([1,-1]); x=P([0,1])
    def transpose(a):return [list(row) for row in zip(*a)]
    def determinant(a):
        # Subset expansion along consecutive rows.
        states={0:P(1)}
        for row in a:
            other={}
            for mask,d in states.items():
                for j,w in enumerate(row):
                    if (mask>>j)&1:continue
                    z=mask|(1<<j)
                    sign=(-1)**(bin(mask>>(j+1)).count('1'))
                    other[z]=other.get(z,0)+d*w*sign
            states=other
        return states[(1<<len(a))-1]
    def plus(A,B):
        return [[x+y for x,y in zip(r,s)] for r,s in zip(A,B)]
    def times(A,c):
        return [[x*c for x in r] for r in A]
    def trace_out(M):
        return [[sum(M[k+i][k+j] for k in range(0,len(M),2)) for j in range(2)] for i in range(2)]
    def groups(t):
        # Each column of the amplitude matrix is labelled by two pump flags,
        # final cavity occupancy and the two undetected counts.
        A=v.ops(t)
        out={}
        idx=[[(0,0)],[(0,1),(1,0)],[(0,2),(1,1),(2,0)],[(1,2),(2,1)]]
        for p,q,f in product(range(2),range(2),range(6)):
            n=1+p+q-sum(F[f])
            for l,k in product(range(3),repeat=2):
                r=n-l-k
                if r<0:continue
                X=[];Y=[]
                for a,b in idx[r]:
                    j,h=a+l,b+k
                    for i in [1,2]:
                        u=w=I(0)
                        if max(j,h)<=2:
                            for m in range(6):
                                amp=A[3*p+j][m][i]*A[3*q+h][f][m]*comb(j,l)*comb(h,k)
                                u+=amp
                                w+=amp*(j+h+F[m][1]+F[f][1])
                        X.append(u);Y.append(w)
                out.setdefault((r,l+k),[]).append((X,Y,W0[f]*fact(l)*fact(k)))
        return out
    def little(g,r,R):
        # Vacuum and one-count Choi blocks, with eta^r suppressed.
        n=2*(r+1)
        def entry(i,j,skew):
            return P([sum(w*(b[i]*a[j]-a[i]*b[j] if skew else a[i]*a[j])
                     for a,b,w in g[r,m]) for m in range(4-r)])
        J=[[entry(i,j,False) for j in range(n)] for i in range(n)]
        G=[[entry(i,j,True) for j in range(n)] for i in range(n)]
        if r==0:
            # G(1) = 0 by trace preservation. Divide by eta before forming the bound.
            for row in G:
                for j,e in enumerate(row):
                    assert e.at(1).contains_zero()
                    row[j]=P([sum(e.c[:k]) for k in range(1,len(e.c))])
        W=[[P(R[i%2][j%2] if i//2==j//2 else 0) for j in range(n)] for i in range(n)]
        A=mm(W,J)
        pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
        # T W J + J W T = G. Parameterise the real skew matrix T.
        L=[[A[l][j]*(i==k)-A[k][j]*(i==l)+A[k][i]*(j==l)-A[l][i]*(j==k)
             for k,l in pairs] for i,j in pairs]
        d=determinant(L)
        v.positive(d)
        T=[[P() for _ in range(n)] for _ in range(n)]
        rhs=[G[i][j] for i,j in pairs]
        for k,(i,j) in enumerate(pairs):
            T[i][j]=determinant([row[:k]+[h]+row[k+1:] for row,h in zip(L,rhs)])
            T[j][i]=-T[i][j]
        # Rescale numerator and denominator jointly to keep powers well resolved.
        s=10**max(0,-d.at(0).bound())
        C=times(mm(T,W),s)
        d=d*s
        return trace_out(mm(mm(C,J),transpose(C))),d*d
    def large(chunk,r,R):
        # Gauge mixing is confined to one (collected count r, lost count m) group.
        u=[w for w in ([2,1,2] if r==2 else [2,2]) for _ in range(2)]
        n=len(chunk)
        def ip(a,b):
            return sum(a[i]*b[j]*R[i%2][j%2]*u[i] for i in range(len(u))
                       for j in range(i-i%2,i-i%2+2))
        G=[[ip(a,b) for b,_,_ in chunk] for a,_,_ in chunk]
        edges=[(i,j) for i in range(n) for j in range(i,n)]
        def terms(i,j,k,l):
            return ((G[l][j]*chunk[l][2] if i==k else 0)+
                    (G[k][j]*chunk[k][2] if i==l and l!=k else 0))
        L=[[terms(i,j,k,l)+terms(j,i,k,l) for k,l in edges] for i,j in edges]
        rhs=[ip(chunk[i][1],chunk[j][0])+ip(chunk[j][1],chunk[i][0]) for i,j in edges]
        coeff=v.solve(L,rhs)
        H=v.zero(n,n)
        for (i,j),c in zip(edges,coeff):
            # Any symmetric gauge works. Take exact decimal entries.
            h=round(Q(c.l+c.h,2*v.S)*10**13)
            H[i][j]=H[j][i]=I(Q(h,10**13))
        A=[[y-sum(H[i][j]*w*a[k] for j,(a,_,w) in enumerate(chunk))
            for k,y in enumerate(b)] for i,(_,b,_) in enumerate(chunk)]
        return [[sum(d*z[k+i]*z[k+j]*u[k] for z,(_,_,d) in zip(A,chunk)
                     for k in range(0,len(u),2)) for j in range(2)] for i in range(2)]
    def upperbound(t,a,b,bound):
        R=[[Q(a,10000),Q(b,10000)],[Q(b,10000),1-Q(a,10000)]]
        assert R[0][0]*R[1][1]>R[0][1]**2
        g=groups(t)
        n0,d0=little(g,0,R)
        n1,d1=little(g,1,R)
        # Factor 4 from the purification tangent bound. Divide the bound by eta.
        d=d0*d1
        M=plus(times(n0,d1*eta),times(n1,d0))
        for r,m in [(2,0),(2,1),(3,0)]:
            h=large(g[r,m],r,R)
            coef=d*eta*(x if m else eta if r==3 else 1)
            M=plus(M,[[coef*item for item in row] for row in h])
        slack=[[(d*bound if i==j else P())-M[i][j]*4 for j in range(2)] for i in range(2)]
        v.positive(slack[0][0]);v.positive(determinant(slack))
    cutoff=Q(511835,1000000)
    v.positive(regular[0]-regular[1]*cutoff)
    print('Regular B at 1/500: F/eta > 0.511835')
    for j,(t,(a,b),bound) in enumerate(zip(ts,[(1,50),(10,310),(200,1380),(200,1380),(6000,3500),(6000,3500)],
                                      [Q(511826,1000000),Q(5112,10000),Q(498,1000),Q(497,1000),Q(1,4),Q(1,4)])):
        upperbound(t,a,b,bound)
        print('EP',j+1,'arbitrary one-photon input with reference: F/eta <',bound,flush=True)
