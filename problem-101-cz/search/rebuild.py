"""Optional rediscovery of the fixed-horizon lower bound.
The packet in submission/ is the proof. This numerical code is for provenance.
Run from search/ after compiling kernel.cpp. See the README for commands.
"""
from pathlib import Path
from fractions import Fraction as Fr
from collections import defaultdict
from math import comb,sqrt
import ctypes as ct
import sys, os, json, math, itertools, functools, time, argparse
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from balance import balance

# Internal labels 12 and 13 mean conjugate drive and drive respectively.
# Physical excitation coordinates here have unit weight in the norm.
cache=functools.lru_cache(None)
def keys(m):
    return (sum((1-2*(i%2))*(1+i//4) for i in m if i<12),
         sum((1-2*(i%2)) for i in m if i%4>=2 or i>=12),
         sum(4<=i<8 or i>=12 for i in m)%2)
def ff(m):return sum((i%4>=2) for i in m)
def isred(m):return all(i not in m or i+1 not in m for i in [0,4,8,12])
def mons(d):
    for j in range(1,d+1):
        for m in itertools.combinations_with_replacement(range(8),j):
            if isred(m):yield m
def star(m):return tuple(sorted(i^1 for i in m))
def canon(m):return min(m,star(m))
@cache
def red(m):
    for i in (0,4,8,12):
        if i in m and i+1 in m:
            u=list(m);u.remove(i);u.remove(i+1)
            a=red(tuple(u))
            if i==12:return a
            b=red(tuple(sorted(u+[i+2,i+3])))
            return a+tuple((j,-v) for j,v in b)
    return ((canon(m),1),)

def diff(m,scaled=False):
    v=defaultdict(float)
    for j,i in enumerate(m):
        j0=i//4+1
        k=-1 if i%4<2 else 1
        u=12+int((i%2==0)==(k<0))
        a=tuple(sorted(m[:j]+(i^2,)+m[j+1:]))+(u,)
        fac=(j0 if k<0 else 1) if scaled else sqrt(j0)
        for b,t in red(a):v[b]+=t*fac*k/2
    return {k:t for k,t in v.items() if t}
def shape(B,F):
    f=[len(b) for b in B];print('sizes',len(F),len(B),sum(f),max(f),sum(k*(k+1)//2 for k in f),sum(k**3 for k in f),flush=True)

# Infeasible-start primal-dual steps with Nesterov-Todd scaling.
# Moment variables x, moment blocks S, Gram blocks Z, witness w.
lib=ct.CDLL(str(Path(__file__).resolve().with_name('kernel.dylib')))
def ptr(x):return ct.c_void_p(x.ctypes.data)
def sym(x):return (x+x.T)*.5
class SDP:
 def __init__(self,B,F,custom=None):
    self.B=B;self.F=F; shape(B,F)
    A,r,c,pos=custom;f=len(F)
    self.pos=pos;self.A=A[:f,:].toarray();self.r=r[:f];self.c=c;self.n=len(c);self.f=f
    self.b=np.array(list(map(len,B)),np.int32);self.N=sum(map(len,B))
    self.t=np.r_[0,np.cumsum(self.b*(self.b+1)//2)].astype('int32')
    self.i=[np.tril_indices(n) for n in self.b];self.fct=np.concatenate([np.where(i==j,1.,sqrt(2.)) for i,j in self.i])
    self.M=(-A[f:]).tocsr();self.M.sort_indices();self.M.data/=self.fct.repeat(np.diff(self.M.indptr))
    self.mt=self.M.T.tocsr()@sp.diags(self.fct**2)
    self.mt=self.mt.tocsr()
 def unpack(self,v):
    out=[]
    for n,ij,s,e in zip(self.b,self.i,self.t,self.t[1:]):
        m=np.empty((n,n));m[ij]=v[s:e];m.T[ij]=v[s:e];out.append(m)
    return out
 def pack(self,m):return np.concatenate([a[ij] for a,ij in zip(m,self.i)])
 def H(self,W):
    M=self.M
    if not all(q.dtype==np.int32 for q in (M.indices,M.indptr,self.b,self.t)):raise ValueError("need 32-bit indices")
    wr=np.concatenate([np.pad(v.ravel(),(0,len(v))) for v in W])
    H=np.zeros((self.n,self.n))
    lib.schur(self.n,len(self.B),ptr(self.b),ptr(self.t),ptr(M.indptr),ptr(M.indices),ptr(M.data),ptr(wr),ptr(H),max(1,min(8,int(os.getenv('T','4')))))
    return H+H.T
 def run(self,target):
    c,A,r,M,mt,n,f,N,b=self.c,self.A,self.r,self.M,self.mt,self.n,self.f,self.N,self.b
    x=np.zeros(n);w=np.zeros(f)
    I=[np.eye(k) for k in b];S=[i*.15 for i in I];Z=[i*(1/np.sqrt(N)) for i in I]
    jj=np.where(M.getnnz(axis=0)==0)[0]
    zv=jj if not len(jj) else jj[la.qr(A[:,jj],pivoting=True,mode='economic')[2][np.linalg.matrix_rank(A[:,jj]):]]
    start=time.time()
    for it in range(target+1):
        rp=M@x-self.pack(S);ra=r-A@x;rd=c-mt@self.pack(Z)-A.T@w
        mu=sum(np.sum(s*z) for s,z in zip(S,Z))/N
        err=max(np.max(abs(q)) for q in (rp,ra,rd))
        print(f'{it:2d} {time.time()-start:7.2f}   {c@x:.10f}  {r@w:.10f}   mu {mu:.1e} err {err:.1e}',flush=True)
        if it==target:
            return np.r_[-w,self.pack(Z)*self.fct]
        D=[];P=[];W=[];V=[];U=[];Si=[]
        for s,z in zip(S,Z):
            L=np.linalg.cholesky(s)
            lam,u=np.linalg.eigh(sym(L.T@z@L));d=np.sqrt(np.maximum(lam,1e-25))
            pp=(L@u)/np.sqrt(d)
            v=np.linalg.inv(pp)
            P.append(pp);D.append(d);V.append(v);W.append(sym(v.T@v));Si.append(sym((v.T/d)@v))
        H=self.H(W);H[zv,zv]=1.
        a=1/np.maximum(np.sqrt(np.maximum(H.diagonal(),0)),1e-7)
        a[H.diagonal()==0]=1
        e=1/np.linalg.norm(A*a,axis=1)
        h=np.empty((n+f,n+f),order='F')
        h[:n,:n]=H*a[None,:]*a[:,None]
        h[n:,:n]=A*a[None,:]*e[:,None];h[:n,n:]=h[n:,:n].T;h[n:,n:]=0.
        lu=la.lu_factor(h,check_finite=False,overwrite_a=True)
        def solveh(b1,b2):
            v=la.lu_solve(lu,np.r_[a*b1,e*b2],check_finite=False)
            return v[:n]*a,-v[n:]*e
        const=-c-mt@self.pack([sym(w@ds@w) for w,ds in zip(W,self.unpack(rp))])
        def direction(T):
            rhs=const if T is None else const+mt@self.pack(T)
            dx,ww=solveh(rhs,ra)
            ds=self.unpack(M@dx+rp)
            dz=[-z-sym(w@d@w) for z,w,d in zip(Z,W,ds)]
            if T is not None:dz=[z+t for z,t in zip(dz,T)]
            return dx,ww-w,ds,dz
        def limits(S,ds,Z,dz):
            l1=1.;l2=1.
            for v,p,d,g,t in zip(V,P,D,ds,dz):
                a=v/np.sqrt(d[:,None]);u=p/np.sqrt(d)
                l1=max(l1,-np.linalg.eigvalsh(sym(a@g@a.T))[0])
                l2=max(l2,-np.linalg.eigvalsh(sym(u.T@t@u))[0])
            return 1/l1,1/l2
        ds,dz=direction(None)[2:]
        ap,ad=limits(S,ds,Z,dz)
        mup=sum(np.sum((s+ap*g)*(z+ad*t)) for s,z,g,t in zip(S,Z,ds,dz))/N
        sigma=min(.85,max(.01,(mup/mu)**3))
        T=[]
        for v,p,d,g,t,si in zip(V,P,D,ds,dz,Si):
            corr=(v@g@v.T)@(p.T@t@p)
            T.append(sym(sigma*mu*si-v.T@((corr+corr.T)/(d[:,None]+d[None,:]))@v))
        dx,dw,ds,dz=direction(T)
        ap,ad=limits(S,ds,Z,dz)
        ap*=.965;ad*=.965
        x+=ap*dx;w+=ad*dw
        S=[sym(s+ap*g) for s,g in zip(S,ds)]
        Z=[sym(z+ad*t) for z,t in zip(Z,dz)]
    raise RuntimeError("iterate unavailable")

# Continuous-time inequalities in the Bernstein basis and sign-definite joins.
def makebase(d, filt=None):
    G=defaultdict(list)
    for a in itertools.chain([()],mons(d)):
        for u in [(),(12,)]:
            h=keys(a+u)
            if h[1]<1 or (filt and not filt(a+u)):continue
            G[h[:2]].append(a+u)
    return list(G.values())
def setup(d,m,p,H=7.61,typ='sos',cap=.12,filt=None,widths=None):
    F=[];B=[];q=[];pos={};rows=[];cols=[];data=[];co={}
    def num(a):return pos.setdefault(a,len(pos))
    def put(i,j,a):
        if a:rows.append(i);cols.append(num(j));data.append(a)
    if widths is None:widths=[H/(2*m)]*m
    end=p*m
    base=makebase(d,filt)
    def blocks(j):
        if typ=='bern':
            for r in range(p+1):
                for b in base:yield (0,r,0,b)
        if typ=='sos':
            assert p%2==0
            for g in (0,1):
                for b in base:yield (g,0,p//2-g,b)
            if j<2:
                for g in (2,3):
                    for b in makebase(d-1,filt):yield (g,0,p//2-1,b)
    for j in range(m):
        for r in range(p+1):co[num((j,r,()))]=1.
        for a in itertools.chain([()],mons(2*d)):
            if keys(a)[:2]!=(0,0) or a>star(a):continue
            odd=keys(a)[2]
            for r in range(p+1):
                t=j*p+r
                i=len(F);F.append(((j,r),a))
                rhs=-2. if t==0 and not ff(a) else 0.
                q.append(rhs)
                put(i,('cap',),rhs)
                if r==0 and j>0:put(i,(j-1,-1,a),1.)
                if r==p and j+1<m:put(i,(j,-1,a),-1.)
                if r==p and j+1==m and not odd:put(i,(j,-1,a),-2.)
                for b,x in diff(a).items():put(i,(j,r,b),x)
                for l,u in [(r-1,p-r+1),(r,2*r-p),(r+1,-r-1)]:
                    if 0<=l<=p:put(i,(j,l,a),u/widths[j])

    k=len(F)
    for j in range(m):
        for g,o,deg,b in blocks(j):
            blk=[(j,g,o,deg,h,a) for h in range(deg+1) for a in b]
            B.append(blk)
            for i,(_,_,_,_,h,a) in enumerate(blk):
                ac=star(a)
                for t in range(i+1):
                    l,c=blk[t][-2:]
                    w=sqrt(2.) if i!=t else 1.
                    basic=red(tuple(sorted(ac+c)))
                    if g<2:
                        r=h+l+g+o
                        fac=-float(comb(deg,h)*comb(deg,l))/comb(p,r) if typ=='sos' else -1.
                        for z,u in basic:put(k,(j,r,z),fac*u*w)
                    else:
                        x0=sum(widths[:j]);x1=x0+widths[j]
                        ee=(2,3) if g==2 else (6,7)
                        for t0,(val,bino) in enumerate(zip([x0*x0/4,x0*x1/4,x1*x1/4],[1,2,1])):
                            r=h+l+t0
                            fac=-comb(deg,h)*comb(deg,l)*bino/comb(p,r)
                            for z,u in basic:
                                put(k,(j,r,z),fac*u*w*val)
                                put(k,(j,r,canon(tuple(sorted(z+ee)))),-fac*u*w/(g-1))
                    k+=1
        GB=defaultdict(list)
        for a in itertools.chain([()],mons(d)):
            h=keys(a)
            if h[1]<0 or (h[1]==0 and h[0]<0):continue
            GB[h if j==m-1 else h[:2]].append(a)
        for b in GB.values():
            B.append([(j,-1,0,0,0,a) for a in b])
            for i,a in enumerate(b):
                ac=star(a)
                for t in range(i+1):
                    for z,u in red(tuple(sorted(ac+b[t]))):put(k,(j,-1,z),-u*(sqrt(2.) if i!=t else 1.))
                    k+=1
    put(k,('cap',),-1.);B.append([()]);k+=1
    co[num(('cap',))]=H+cap
    c=np.zeros(len(pos))
    for a,y in co.items():c[a]=y
    rhs=np.zeros(k);rhs[:len(q)]=q
    A=sp.csc_matrix((data,(rows,cols)),shape=(k,len(pos)));A.eliminate_zeros()
    print('A',A.shape,A.nnz,time.ctime(),flush=True)
    return SDP(B,F,(A,rhs,c,pos))

# Weighted least-squares projection, used only as a numerical aid.
def update(s,w,z,fit=1):
 M=s.M[:-1,:].copy()
 cidx=s.pos[('cap',)]
 # The last scalar cap row was removed above.
 MT=M.T@sp.diags(s.fct[:-1]**2)
 rhs=s.c-s.A.T@w;rhs[cidx]=0
 r=rhs-MT@z
 gap=s.r@w
 print('gap',gap,'max',max(abs(w)),'errs',max(abs(r)),np.sum(abs(r)),flush=True)
 if fit:
    zz=s.unpack(np.r_[z,0])
    tau=0.5
    W=[]
    for a in zz:
        u,V=np.linalg.eigh(a)
        u=(np.maximum(u,0)+max(1e-11,u[-1]*1e-10))**tau
        W.append(sym((V*u)@V.T))
    W[-1]=np.zeros((1,1))
    G=s.H(W)
    G[cidx,cidx]=1.
    a=1./np.sqrt(G.diagonal());H=G*a[:,None]*a
    lu=la.cho_factor(H,check_finite=False)
    for _ in range(3):
        t=a*la.cho_solve(lu,a*(rhs-MT@z),check_finite=False)
        z+=s.pack([sym(v@q@v) for v,q in zip(W,s.unpack(s.M@t))])[:-1]
 zz=s.unpack(np.r_[z,0])[:-1]
 u=np.array([np.linalg.eigvalsh(a)[0] for a in zz])
 print('fit',max(abs(rhs-MT@z)),'min',u.min(),'negative',np.sum(u<0),'sumneg',u[u<0].sum(),'tr',sum(np.trace(a) for a in zz),flush=True)
 return zz

# Remove redundant Gram blocks only if all pair products agree as real parts.
def embed(src,dst):
    def sig(a,b):return tuple(sorted(red(tuple(sorted(star(a)+b)))))
    opt=[[i for i,v in enumerate(dst) if sig(u,u)==sig(v,v)] for u in src]
    if not all(opt):return
    def go(indices):
        k=len(indices)
        if k==len(src):return indices
        for j in opt[k]:
            if j in indices:continue
            if all(sig(src[l],src[k])==sig(dst[i],dst[j]) for l,i in enumerate(indices)):
                hit=go(indices+[j])
                if hit:return hit
    return go([])

def compress(B,zz):
    todo=defaultdict(list)
    for b,Q in zip(B,zz):
        j,g,o,d=b[0][:4]
        todo[j,g,d].append((b,Q))
    for (j,g,d),chunk in todo.items():
        keep=[]
        for b,Q in sorted(chunk,key=lambda x:-len(x[0])):
            src=[q[-1] for q in b if q[-2]==0]
            for dst,C in keep:
                idx=embed(src,dst)
                if idx:
                    ids=[i+len(dst)*u for u in range(d+1) for i in idx]
                    C[np.ix_(ids,ids)]+=Q
                    Q[:,:]=0.
                    break
            else:keep.append((src,Q))

# Stabilize nearly singular squares and reflect the solution into the second half.
def pair(q):return [q.numerator,q.denominator]
@cache
def mon(a,r):
    return ''.join(str(a.count(j)) for j in [0,1,2,3,4,5,6,7,13,12])+('0123456789abcdefghijklmnopqrstuvwxyz'[r])
@cache
def T(p):
    return np.array([[comb(p,j)*comb(p-j,r-j)*(-1)**(r-j) if r>=j else 0 for j in range(p+1)] for r in range(p+1)],float)
def ef(a):return sqrt(2.0)**(a.count(6)+a.count(7))
def complete(s,zz,m,p):
    # Re-express a small positive constant on both the time interval
    # and the two unit spheres. Stabilizes nearly singular Gram factors.
    loc={}
    for b,A in zip(s.B,zz):
        for t,(j,g,o,l,h,a) in enumerate(b):
            x=tuple(sorted(i//2*2 for i in a if i<8))
            loc[j,g,h,x]=(A,t)
    def top(j,g,x,v):
        if g<0:
            A,i=loc[j,g,0,x]
            A[i,i]+=v
            return
        for tag in [0,1]:
            l=p//2-tag
            for h in range(l+1):
                A,i=loc[j,tag,h,x]
                A[i,i]+=v*comb(p,2*h+tag)/comb(l,h)**2
    shift=np.zeros(2*m)
    for b,A in zip(s.B,zz):
        j,g,_,l=b[0][:4]
        lam=np.linalg.eigvalsh(A)[0]
        if lam>0:continue
        if g>=2:continue
        eps=-1.03*lam+1e-11
        # Add to the actual (possibly conjugated) representatives here.
        for i,(_,_,_,_,h,a) in enumerate(b):
            A[i,i]+=eps if g<0 else eps*comb(p,2*h+g)/comb(l,h)**2
            if h:continue
            x=tuple(sorted(u//2*2 for u in a if u<8))
            if g>=0:
                for h1 in range(p//2+g):
                    B,k=loc[j,1-g,h1,x]
                    B[k,k]+=eps*comb(p,2*h1+1-g)/comb(p//2-1+g,h1)**2
            for k,u in enumerate(x):
                top(j,g,tuple(sorted(x[:k]+(u^2,))),eps)
            shift[2*j+(g<0)]+=eps
    print('compensation',shift,flush=True)
    return shift
def export(s,zz,w,d,m,p,H,path,prec=62):
    den=2**prec
    gap=(s.r@w)-H
    assert gap>1e-6
    shift=complete(s,zz,m,p)
    compress(s.B,zz)
    H=Fr(str(H)); knots=[k*H/(2*m) for k in range(2*m+1)]
    free=gap-sum(shift[::2])*float(H)/m-2*sum(shift[1::2])+shift[-1]
    assert free>0
    gap=free
    margin=Fr(math.floor(gap*.15*10**12),10**12)
    rate=1.+.57*gap/float(H)
    amount=.24*gap/(2*m-1)
    drift=np.r_[shift[::2],shift[::2][::-1]]+rate
    jumps0=np.r_[shift[1::2],shift[1::2][:-1][::-1]]+amount
    step=drift*float(H)/(2*m)
    offsets=np.r_[0,-np.cumsum(step[:-1]+jumps0)]+(np.sum(step)+np.sum(jumps0))/2
    cells=[dict(value={},drift=[]) for _ in range(2*m)]
    jumps=[[] for _ in range(2*m-1)]
    powers=[defaultdict(lambda:np.zeros(p+1)) for _ in range(m)]
    for ((j,r),a),v in zip(s.F,w):powers[j][a][r]=v
    for j in range(m):
        for rev in (False,True):
            cell=2*m-1-j if rev else j
            terms=[]
            for a,vec in powers[j].items():
                f=(-1)**(1+keys(a)[2]) * vec[::-1] if rev else vec
                co=(T(p)@f)*ef(a)
                if a==():
                    co[0]+=offsets[cell]
                    co[1]-=step[cell]
                st=star(a)
                for r,u in enumerate(co):
                    k=round(float(u)*den/(1 if st==a else 2))
                    if k:
                        terms.append([mon(a,r),k])
                        if st!=a:terms.append([mon(st,r),k])
            cells[cell]['value']=dict(den=den,terms=terms)
    sq=0;prod=0;nn=0
    for b,Q in zip(s.B,zz):
        j,g,o,l=b[0][:4]
        z=len(b)//(l+1)
        for rev in (False,True):
            if g==-1 and j==m-1 and rev:continue
            i=(2*m-1-j) if rev else j
            if g==-1:out=jumps[i-1 if rev else i]
            else:out=cells[i]['drift']
            guard=0 if g<0 else g+2 if (g>=2 and rev) else g
            C=T(l)[:,::-1] if rev else T(l)
            U=np.kron(C,np.eye(z))
            for k,(*_,a) in enumerate(b):
                U[:,k]*=ef(a)*((-1)**keys(a)[2] if rev else 1.)
            Q1=sym(U@Q@U.T)
            try:L=np.linalg.cholesky(Q1)
            except np.linalg.LinAlgError:
                v,Y=np.linalg.eigh(Q1)
                L=np.linalg.qr((Y*np.sqrt(np.maximum(v,0))).T)[1].T
            labels=[mon(a,h) for _,_,_,_,h,a in b]
            for k,col in enumerate(L.T):
                terms=[]
                for index in range(k,len(col)):
                    num=round(float(col[index])*den)
                    if num:terms.append([labels[index],num])
                if not terms:continue
                out.append(dict(guard=guard,weight=[1,1],poly=dict(den=den,terms=terms)))
                sq+=1;nn+=len(terms)
                prod+=len(terms)**2*(1 if not guard else 2 if guard==1 or j==0 else 4)
    v=sum(len(c['value']['terms']) for c in cells);nn+=v
    payload=dict(kind='separation',knots=list(map(pair,knots)),margin=pair(margin),cells=cells,interfaces=jumps,terminal=[])
    data=json.dumps(payload,separators=(',',':'))+'\n'
    print('horizon',str(H),'gap',gap,'margin',str(margin),'squares',sq,'terms',nn,'pairs',prod,'bytes',len(data),'brackets',data.count('[')+data.count('{'),flush=True)
    path=Path(path)
    path.mkdir(parents=True,exist_ok=True)
    return payload

H=7.61131
M=8
ITER=58
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("output",type=Path)
    parser.add_argument("--solve",action="store_true")
    parser.add_argument("--iteration",type=int,default=ITER)
    args=parser.parse_args()
    path=args.output.resolve()
    if (path/"certificate.json").exists():
        raise SystemExit("Choose a fresh output directory")
    s=setup(3,M,8,H)
    if args.solve:
        y=s.run(args.iteration)
    else:
        with np.load(Path(__file__).with_name("iterate.npz"),allow_pickle=False) as saved:
            y=saved["y"]
    w=-y[:s.f]
    z=y[s.f:-1]/s.fct[:-1]
    zz=update(s,w,z)
    doc=export(s,zz,w,3,M,8,H,path)
    doc=balance(doc)
    text=json.dumps(doc,separators=(",",":"))+"\n"
    (path/"certificate.json").write_text(text)
    print("Re-run both exact checks on the generated witness.")

if __name__=="__main__":
    main()
