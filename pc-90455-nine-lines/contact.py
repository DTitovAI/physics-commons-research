"""Analytic derivatives of the contact polynomials. No numerical optimality assumption."""
import numpy as np
from itertools import combinations
from math import isqrt
import json
from pathlib import Path
def mul(a,b):
    w,x,y,z=a;W,X,Y,Z=b
    return [w*W-x*X-y*Y-z*Z,w*X+x*W+y*Z-z*Y,w*Y-x*Z+y*W+z*X,w*Z+x*Y-y*X+z*W]
def rel(a,b):return mul([a[0],-a[1],-a[2],-a[3]],b)
def jets(seed,i,j,u):
    q=[[u[0]*0+1,0,0,0]]+[[u[0]*0+1]+list(u[k:k+3]) for k in range(0,24,3)]
    cols=[[mul(seed[l],q[l])]+([[0]*4]*3 if not l else [mul(seed[l],[int(d==m) for d in range(4)]) for m in (1,2,3)]) for l in (i,j)]
    A,B=cols
    C=[[rel(x,y) for y in B] for x in A]
    ix=list(range(3*i-3,3*i))+list(range(3*j-3,3*j))
    act=[k for k,v in enumerate(ix) if v>=0]
    h=[t for t in ix if t>=0]
    def F(m):
        a=C[0][0][m]
        b=[C[k+1][0][m] if k<3 else C[0][k-2][m] for k in act]
        H=[[C[min(k,l)+1][max(k,l)-2][m] if min(k,l)<3<=max(k,l) else 0 for l in act] for k in act]
        return a,b,H
    ran=range(len(h))
    def plus(A,B,k=1):
        return (A[0]+k*B[0],[A[1][i]+k*B[1][i] for i in ran],
                [[A[2][i][j]+k*B[2][i][j] for j in ran] for i in ran])
    def prod(A,B):
        a,b,H=A;c,d,K=B
        return a*c,[a*d[i]+c*b[i] for i in ran],[[a*K[i][j]+c*H[i][j]+b[i]*d[j]+d[i]*b[j] for j in ran] for i in ran]
    w,x,y,z=[prod(F(k),F(k)) for k in range(4)]
    g=prod(plus(x,y),plus(w,z))
    f=prod(y,z)
    return h,plus(plus(f,f),plus(f,f)),g
def edges(seed,u,active):
    for i,j in active:yield jets(seed,i,j,u)
def assemble(seed,w,active):
    n=len(active);t=w[24]
    F=[0]*(n+25);J=[[0]*(n+25) for _ in F]
    F[-1]=sum(w[25:])-1
    for k,(ix,(a,b,H),(c,d,G)) in enumerate(edges(seed,w,active)):
        p=w[25+k];F[k]=a-t*c;J[k][24]=-c
        for j,s in enumerate(ix):
            f=b[j]-t*d[j];J[k][s]=f;F[n+s]+=p*f
            J[n+s][25+k]=f;J[n+s][24]-=p*d[j]
            for l,y in enumerate(ix):J[n+s][y]+=p*(H[j][l]-t*G[j][l])
        J[-1][25+k]=1
    return F,J
def init(seed):
    P=list(combinations(range(9),2))
    r=[a[0]/c[0] for ix,a,c in edges(seed,[0.]*24,P)]
    act=[p for p,y in zip(P,r) if y<min(r)+1.e-5]
    x=np.zeros(len(act)+25);x[24]=np.mean(sorted(r)[:len(act)])
    J=np.array(assemble(seed,x,act)[1]);A=J[:len(act),:24]
    x[25:]=np.linalg.lstsq(np.vstack((A.T,np.ones(len(A)))),np.r_[np.zeros(24),1.],rcond=None)[0]
    return x,act
def compute(seed):
    x,act=init(seed)
    for k in range(5):
        F,J=assemble(seed,x,act);x-=np.linalg.solve(J,F)
    F,J=assemble(seed,x,act)
    A=np.array(J)[:21,:24]
    H=np.array(J)[21:45,:24]
    print('r',np.sqrt(x[24])/(2-np.sqrt(x[24])),'coords',max(abs(x[:24])),'stress',min(x[25:]),max(x[25:]))
    print('invnorm',np.linalg.norm(np.linalg.inv(J),ord=np.inf),'gradient norm',max(np.sum(abs(A),axis=1)))
    d=np.array([c[0] for _,_,c in edges(seed,x,act)])
    print('denominators',min(d),max(d),'weighted',sum(x[25:]*d))
    print('hess',np.linalg.eigvalsh(H)[-4:])
    for i in (1,3,10,30,100,300,1000,10000,100000):
        K=np.array([v*i for v in x[25:]])
        M=H-2*A.T@(K[:,None]*A)
        print('K',i,np.linalg.eigvalsh(M)[-1])
    return x,act
if __name__=='__main__':
    import sys
    q=np.loadtxt(sys.argv[1]);q/=np.linalg.norm(q,axis=1)[:,None]
    compute(q.tolist())
