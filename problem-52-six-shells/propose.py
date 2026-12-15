"""Optional search for one shell. Usage: python propose.py N, 1<=N<=6.
Uses NumPy, SciPy and Clarabel with SDP support. The separate checker
uses none of those packages. A solver verdict is never a certificate.
"""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
import check
from integrals import *
import numpy as np
N=int(sys.argv[1])
s=Shell(N)
D=2*N*N
O=[o[1] for o in s.orbs]
L=[[i for i,l in enumerate(O) if l==j] for j in range(N)]
A=np.array([float(s.core_field[a[0]]) for a in L])
def two(i,j,k,l):
 a,b,c,d=tuple(s.orbs[p] for p in (i,j,k,l))
 return float(raw_pair(a,b,c,d))/sqrt(float(norm(a)*norm(b)*norm(c)*norm(d)))
from math import sqrt,prod
import scipy.sparse as sp
import clarabel.clarabel as cl
def cg(j1,m1,j2,m2,J):
 M=m1+m2
 if not(abs(M)<=J and abs(j1-j2)<=J<=j1+j2):return 0.
 a,b,c=j1+j2-J,j1-j2+J,-j1+j2+J
 p=F((2*J+1)*prod(factorial(i) for i in (a,b,c,J+M,J-M,j1-m1,j1+m1,j2-m2,j2+m2)),factorial(j1+j2+J+1))
 u=F()
 for k in range(a+1):
    w=k,a-k,j1-m1-k,j2+m2-k,J-j2+m1+k,J-j1-m2+k
    if min(w)>=0:u+=F((-1)**k,prod(factorial(i) for i in w))
 return (1 if u>=0 else -1)*sqrt(p*u*u)
def couple(i,j,J,S,dual=False):
 _,l,m,t=s.orbs[i];_,h,p,v=s.orbs[j]
 sign=(-1)**(min(m,0)+min(p,0))
 if dual:sign*=(-1)**(h-p+(1-v)//2);p=-p;v=-v
 a=cg(l,m,h,p,J)
 b=(1. if S else 0.) if t==v else (1 if S else t)/sqrt(2)
 return sign*a*b*(sqrt(2) if l==h and not dual else 1)
def sectors(dual=False):
 res={}
 for i in range(N):
    for j in range(0 if dual else i,N):
        for J in range(abs(i-j),i+j+1):
            for S in range(2):
                if not dual and i==j and (J+S)%2:continue
                res.setdefault((J,S,(i+j)%2),[]).append((i,j))
 return res
pair=[(i,j) for i in range(D) for j in range(i+1,D)]
pindex={ij:k for k,ij in enumerate(pair)}
def pmap():
 d=0; groups={}
 for k,b in sectors().items():
    X=np.zeros((len(b),len(b)),int)
    for a in range(len(b)):
        for c in range(a+1):
            X[a,c]=X[c,a]=d;d+=1
    groups[k]=X
 nt=d+N
 M=defaultdict(dict)
 sec=sectors()
 eq=np.zeros((N,nt));cost=np.zeros(nt)
 for (J,S,p),block in groups.items():
    b=sec[J,S,p]
    blocks={}
    for i,j in pair:
        if (O[i],O[j]) not in b:continue
        cf=couple(i,j,J,S)
        if cf:blocks.setdefault(tuple(x+y for x,y in zip(s.orbs[i][2:],s.orbs[j][2:])),[]).append((i,j,b.index((O[i],O[j])),cf))
    assert len(blocks)==(2*J+1)*(2*S+1)
    for u in blocks.values():
        for i,j,x,z in u:
            for k,l,y,v in u:
                if s.orbs[j][2:]!=s.orbs[k][2:] and s.orbs[i][2:]!=s.orbs[k][2:]:continue
                M[i,j,k,l][block[x,y]]=z*v
    for i,j,x,z in blocks[0,0]:
        for k,l,y,v in blocks[0,0]:
            cost[block[x,y]]+=z*v*two(i,j,k,l)*(2*J+1)*(2*S+1)
    for i,(l,h) in enumerate(b):
        eq[l,block[i,i]]+=(2*J+1)*(2*S+1)
        eq[h,block[i,i]]+=(2*J+1)*(2*S+1)
 dims=np.array(list(map(len,L)))
 cost[-N:]=A*dims
 G=[]
 for (J,S,p),b in sectors(True).items():
    g=np.zeros((len(b),len(b),nt))
    comp=[[(i,j,couple(i,j,J,S,True)) for i in L[u] for j in L[v] if s.orbs[i][2:]==s.orbs[j][2:]] for u,v in b]
    assert all(abs(sum(a*a for _,_,a in row)-1)<1e-10 for row in comp)
    for x,cx in enumerate(comp):
        for y,cy in enumerate(comp):
            for i,j,u in cx:
                for k,l,v in cy:
                    if i==k and j==l:g[x,y,d+O[j]]+=u*v
                    if j==k or l==i: continue
                    sign=(1 if j<k else -1)*(1 if l<i else -1)
                    for r,w in M[(*sorted((j,k)),*sorted((l,i)))].items():g[x,y,r]-=u*v*sign*w
    G.append(g)
 return groups,eq,cost,dims,G
def run(dc,k):
 groups,E,c,dims,G=dc; nt=len(c)
 eq=np.zeros((N+1,nt));eq[:N]=E;eq[:N,-N:]=-(k-1)*np.diag(dims);eq[N,-N:]=dims
 rhs=np.array([0.]*N+[k])
 mat=[eq];b=[rhs]; cones=[cl.ZeroConeT(len(rhs))]
 def psd(Z,Y):
    ix,jx=np.tril_indices(len(Z))
    fac=np.where(ix==jx,1,sqrt(2))
    mat.append(-Y[ix,jx]*fac[:,None]);b.append(Z[ix,jx]*fac)
    cones.append(cl.PSDTriangleConeT(len(Z)))
 for key,H in groups.items():
    p=np.eye(nt)[H];psd(np.zeros_like(H),p)
    q=p.copy()
    for i,(l,h) in enumerate(sectors()[key]):q[i,i,-N+l]-=1;q[i,i,-N+h]-=1
    psd(np.eye(len(q)),q)
 for g in G:psd(np.zeros(g.shape[:2]),g)
 B=np.concatenate(b);M=sp.csc_matrix(np.vstack(mat))
 settings=cl.DefaultSettings();settings.verbose=False;settings.max_iter=130;settings.max_threads=2
 sol=cl.DefaultSolver(sp.csc_matrix((nt,nt)),c,M,B,cones,settings).solve()
 ordering=sorted(range(D),key=lambda i:(O[i],-s.orbs[i][3],-s.orbs[i][2]))[:k]
 hi=sum(A[O[i]] for i in ordering)+sum(float(s.diag[tuple(sorted((i,j)))]) for i,j in combinations(ordering,2))
 return sol,hi,M,B,cones
def get(n,row):
    z=row['z'];off=n+1
    flat=[round(x*check.T) for x in z[:off]]
    dims=[len(b) for b in check.sectors(n).values() for s in range(2)]
    dims+=[len(b) for b in check.sectors(n,True).values()]
    for m in dims:
        Q=np.zeros((m,m))
        for i,j in check.triangle(m):
            Q[i,j]=Q[j,i]=z[off]/(sqrt(2) if i!=j else 1)
            off+=1
        low=np.linalg.eigvalsh(Q)[0]
        L=np.linalg.cholesky(Q+np.eye(m)*(max(0.,-low)+1e-15*(1+abs(Q).max())))
        flat.extend(round(float(L[i,j])*check.T) for i,j in check.triangle(m))
    assert off==len(z)
    return flat

def main():
    assert 1<=N<=6
    model=pmap()
    data=check.construct(N)
    out=[]
    certified=[]
    for k in range(D+1):
        sol,_,_,_,_=run(model,k)
        factors=get(N,{'z':sol.z})
        lower=check.bound(data,k,factors)[0]
        out.append(factors)
        certified.append(lower)
    worst=min(certified[k-1]+certified[k+1]-2*data[-1][k] for k in range(1,D))
    assert worst>F(1,200)
    print('Exact minimum margin rounded down:',check.lower6(worst))
    with open(f'candidate{N}.json','x') as dst:
        dst.write('[\n'+',\n'.join(json.dumps(t,separators=(',',':')) for t in out)+'\n]\n')

if __name__=='__main__':main()
