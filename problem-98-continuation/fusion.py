"""Construct coupled copies of a published positive-cell certificate at a larger coupling."""
from collections import defaultdict,Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import lcm
from pathlib import Path
import argparse,gzip,json
import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh

from geometry import PREVIOUS
from certificate import quantize,local_atoms,add,group,transform
from mixed_cells import endpoints


def shifted(poly,sym,offset):
    return {tuple(sorted((*tuple(x+d for x,d in zip(transform(t[:3],sym),offset)),t[3]) for t in w)):v for w,v in poly.items()}


def footprint(record):
    return {s for c in record['points'] for s in endpoints(c)}|set(map(tuple,record['extra']))


def polynomials(record):
    g=F(record['rational_certificate']['g'])
    coeff=quantize(record,g)
    atoms=local_atoms(record['points'],record['extra'],record['operators'])
    base={};slope={}
    planar=[j for j,x in enumerate(record['operators']) if x[0]=='p']
    grid=100000
    pw=[round(coeff[j]/g*grid) for j in planar]
    pw[np.argmax(pw)]+=2*grid-sum(pw)
    pw={j:F(n,grid) for j,n in zip(planar,pw)}
    for j,(c,p) in enumerate(zip(coeff,atoms)):
        for w,value in p.items():
            add(base,w,c*value)
            add(slope,w,pw.get(j,0)*value)
    return g,base,slope


IDENTITY=(0,1,1,1,0,0,0)


def choices(rec,neigh):
    first=footprint(rec);second=footprint(neigh)
    seen={}
    for sym in group():
        image={transform(x,sym) for x in second}
        shifts={tuple(x-y for x,y in zip(a,b)) for a in first for b in image
                if all((x-y)%2==0 for x,y in zip(a,b))}
        for d in shifts:
            pts=frozenset(tuple(x+y for x,y in zip(s,d)) for s in image)
            # Deduplicate identical affine transforms (a group representative
            # followed by an even shift is an exact map of the whole lattice).
            aff=(*sym[:4],*(x+y for x,y in zip(sym[4:],d)))
            seen[aff]=(len(first|pts),sym,d,pts)
    return sorted(seen.values(),key=lambda v:(v[0],v[1],v[2]))


def add_poly(target,src,w=F(1)):
    for word,val in src.items():add(target,word,w*val)


@lru_cache(None)
def pairdata(name):
    path=PREVIOUS/('cell-'+name+'.json')
    if name=='59665' and not path.is_file():
        path=PREVIOUS/'cell.json'
    rec=json.loads(path.read_text())
    return rec,polynomials(rec)


def local_setup(a,b,slot):
    rec,(g,p0,p1)=pairdata(a)
    if b=='none':
        return dict(a=a,b=b,slot=slot,g=str(g),sym=IDENTITY,shift=(0,0,0),copies=1),p0,p1
    other,(h,q0,q1)=pairdata(b)
    # Both copies describe the same physical coupling even for different origins.
    li=choices(rec,other)
    n,sym,off,pts=li[slot]
    base=p0.copy();slope=p1.copy()
    add_poly(base,shifted(q0,sym,off))
    add_poly(base,shifted(q1,sym,off),g-h)
    add_poly(slope,shifted(q1,sym,off))
    return dict(a=a,b=b,slot=slot,g=str(g),sym=sym,shift=off,copies=2),base,slope


def mate(p):
    x,y,z=p
    return x+(1 if (y-z)%2==0 else -1),y+(1 if (x-z)%2==0 else -1),z


DIMER_U=np.array([[0,1,0,0],[1,0,1,0],[-1,0,1,0],[0,0,0,1]],dtype=np.int64)


class LocalPencil:
    """Exact local tensor kernels, streamed one conserved sector at a time."""
    def __init__(self,base,slope,declared_groups=None):
        sites={t[:3] for p in (base,slope) for w in p for t in w}
        pairs=sorted({tuple(sorted((p,mate(p)))) for p in sites if mate(p) in sites})
        singles=sorted(sites-{p for pair in pairs for p in pair})
        if declared_groups is None:
            groups=pairs+[(p,) for p in singles]
        else:
            groups=[tuple(group) for group in declared_groups]
            pairs=[g for g in groups if len(g)==2]
            assert groups[:len(pairs)]==pairs
            declared={p for group in groups for p in group}
            assert sites<=declared and len(declared)==sum(map(len,groups))
            sites=declared
        self.n=len(sites);self.f=len(pairs);self.groups=groups
        owner={p:i for i,g in enumerate(groups) for p in g}
        self.offset=np.cumsum([0]+[len(g) for g in groups])[:-1].tolist()
        self.radii=[2**len(g) for g in groups]
        self.den=[lcm(*(v.denominator for v in poly.values())) for poly in (base,slope)]
        dictionaries=[defaultdict(list),defaultdict(list)]
        for j,poly in enumerate((base,slope)):
            for w,v in poly.items():
                ids=tuple(sorted({owner[t[:3]] for t in w}))
                assert len(ids)<=4
                dictionaries[j][ids].append((w,int(v*self.den[j])))
            assert sum(abs(t) for data in dictionaries[j].values() for _,t in data)*512<2**62
        self.scale=max(2,max(sum(i<self.f for i in key) for key in set(dictionaries[0])|set(dictionaries[1])))
        self.kernels=[];active=set()
        for ids in sorted(set(dictionaries[0])|set(dictionaries[1])):
            points=[p for i in ids for p in groups[i]]
            n=2**len(points)
            U=np.array([[1]],dtype=np.int64)
            for i in ids:U=np.kron(U,DIMER_U if i<self.f else np.eye(2,dtype=np.int64))
            kernels=[]
            codes=list(product(*(range(self.radii[i]) for i in ids)))
            for dic in dictionaries:
                m=np.zeros((n,n),dtype=np.int64);bits=np.arange(n)
                for w,v in dic.get(ids,()):
                    fmask=zmask=ycount=0
                    for t in w:
                        bit=1<<(len(points)-1-points.index(t[:3]))
                        if t[3] in ('X','Y'):fmask|=bit
                        if t[3] in ('Z','Y'):zmask|=bit
                        ycount+=int(t[3]=='Y')
                    assert ycount%2==0
                    sign=np.array([(-1)**((int(x)&zmask).bit_count()+ycount//2) for x in bits],dtype=np.int64)
                    m[bits^fmask,bits]+=v*sign
                kernels.append(U.T@m@U)
            z=np.array([sum(i<self.f and s in (0,2) for i,s in zip(ids,v)) for v in codes],dtype=np.int8)
            steps=[]
            for row,col in zip(*np.nonzero((kernels[0]!=0)|(kernels[1]!=0))):
                old,new=codes[col],codes[row]
                for i,c,d in zip(ids,old,new):
                    if i<self.f and ((c==0)!=(d==0)):active.add(i)
                diff=sum((d-c)<<self.offset[i] for i,c,d in zip(ids,old,new))
                steps.append((int(col),int(row),int(diff),int(kernels[0][row,col]),int(kernels[1][row,col])))
            self.kernels.append((ids,z,steps))
        self.active=sorted(active)
        self.passive=sorted(set(range(self.f))-active)
        self.den=[d*(1<<self.scale) for d in self.den]

    def states(self,mask):
        count=len(self.groups)
        allowed=[list(range(self.radii[i])) for i in range(count)]
        for k,i in enumerate(self.passive):
            allowed[i]=[1,2,3] if (mask>>k)&1 else [0]
        ids=np.array([0],dtype=np.int32);mag=np.array([0],dtype=np.int8);z=np.array([0],dtype=np.int8)
        for i,op in enumerate(allowed):
            ops=np.array(op,dtype=np.int32)
            m=np.array([0,2,0,-2] if i<self.f else [1,-1],dtype=np.int8)[ops]
            zeros=np.isin(ops,[0,2]).astype(np.int8) if i<self.f else np.zeros(len(ops),dtype=np.int8)
            ids=(ids[None,:]+(ops[:,None]<<self.offset[i])).ravel()
            mag=(mag[None,:]+m[:,None]).ravel();z=(z[None,:]+zeros[:,None]).ravel()
        keep=(mag==self.n%2)&((ids&((1<<(2*self.f))-1))!=0)
        return ids[keep],z[keep]

    def matrices(self,mask):
        states,zeros=self.states(mask);n=len(states)
        mats=[sparse.csr_matrix((n,n),dtype=np.int64) for _ in range(2)]
        if not n:return states,mats
        # Direct lookup only through the verified finite physical support.
        index=None
        if self.n<=23:
            index=np.full(1<<self.n,-1,dtype=np.int32)
            index[states]=np.arange(n,dtype=np.int32)
        diag=[np.zeros(n,dtype=np.int64) for _ in range(2)]
        for ids,z,steps in self.kernels:
            code=np.zeros(n,dtype=np.int16)
            for i in ids:
                code=code*self.radii[i]+((states>>self.offset[i])&(self.radii[i]-1)).astype(np.int16)
            ind={c:np.flatnonzero(code==c).astype(np.int32) for c in np.unique(code)}
            rr=[];cc=[];v0=[];v1=[]
            for old,new,diff,a,b in steps:
                ii=ind.get(old)
                if ii is None:continue
                rest=zeros[ii]-z[old]
                scale=self.scale+rest-(rest+z[old])//2-(rest+z[new])//2
                assert np.min(scale)>=0 and np.max(scale)<=self.scale+1
                weight=1<<scale.astype(np.int64)
                if diff==0:
                    if a:diag[0][ii]+=a*weight
                    if b:diag[1][ii]+=b*weight
                    continue
                target=states[ii]+diff
                if index is not None:
                    dest=index[target];keep=dest>=0
                else:
                    dest=np.searchsorted(states,target)
                    keep=(dest<n)&(states[np.minimum(dest,n-1)]==target)
                if not np.all(keep):
                    ii=ii[keep];dest=dest[keep];weight=weight[keep]
                if len(ii):
                    rr.append(dest);cc.append(ii);v0.append(a*weight);v1.append(b*weight)
            if rr:
                rr=np.concatenate(rr);cc=np.concatenate(cc)
                for k,vals in enumerate((v0,v1)):
                    part=sparse.coo_matrix((np.concatenate(vals),(rr,cc)),shape=(n,n)).tocsr()
                    part.eliminate_zeros();mats[k]+=part
        for k in range(2):
            mats[k]+=sparse.diags(diag[k],format='csr',dtype=np.int64)
            assert mats[k].dtype==np.int64
            assert (mats[k]-mats[k].T).nnz==0
        return states,mats


def exact_quadratic(m,vec):
    # Blocked Python integer accumulation; sparse multiplication itself is safe
    # whenever the maximum signed row magnitude fits in int64 after scaling.
    maxs=int(np.asarray(abs(m).sum(axis=1)).max(initial=0))
    if maxs*max(abs(int(x)) for x in vec)<2**62:
        mv=m@vec
        return sum(int(a)*int(b) for a,b in zip(mv,vec))
    coo=m.tocoo()
    return sum(int(w)*int(vec[i])*int(vec[j]) for i,j,w in zip(coo.row,coo.col,coo.data))


def probe(a,b,slot,out,maxdim=170000,limit=0):
    info,base,slope=local_setup(a,b,slot);g=F(info['g'])
    cell=LocalPencil(base,slope)
    masks=sorted(range(1<<len(cell.passive)),key=lambda m:(m.bit_count(), m))
    if limit:masks=masks[:limit]
    upper=F(2);tested=0;min_at_target=1e10
    print('cell',a,b,slot,cell.n,cell.f,cell.active,cell.passive,flush=True)
    for mask in masks:
        states,_=cell.states(mask)
        if len(states)<1 or len(states)>maxdim:continue
        states,(m,d)=cell.matrices(mask)
        base_m=m.astype(float)/cell.den[0]; slope_m=d.astype(float)/cell.den[1]
        tested+=1
        for k in range(2):
            target=min(float(upper)+.0004,.63)
            op=base_m+(target-float(g))*slope_m
            if len(states)<=100:
                val,v=eigh(op.toarray(),subset_by_index=[0,0])
            else:
                rng=np.random.default_rng(3521+mask)
                val,v=eigsh(op,k=1,which='SA',tol=1.e-7,v0=rng.standard_normal(len(states)),maxiter=3000)
            if k==0 and target==.63:min_at_target=min(min_at_target,float(val[0]))
            if val[0]>-1e-10:break
            vec=np.rint(v[:,0]/max(abs(v[:,0]))*4096).astype(np.int64)
            aa=F(exact_quadratic(m,vec),cell.den[0])
            dd=F(exact_quadratic(d,vec),cell.den[1])
            if dd>=0:break
            root=g-aa/dd
            if root>=upper:break
            upper=root
            witness=dict(info=info,mask=mask,spins=cell.n,active=cell.active,passive=cell.passive,
                         expected_dimension=len(states),g_upper=str(root),coefficients=vec.tolist())
            with gzip.open(out.with_suffix('.witness.json.gz'),'wt') as f:json.dump(witness,f,separators=(',',':'))
        if tested%16==0:print('tested',tested,'upper',float(upper),flush=True)
    report=dict(info=info,spins=cell.n,full_dimers=cell.f,passive=cell.passive,tested=tested,masks_total=1<<len(cell.passive),
                upper=str(upper) if upper<2 else None,min_at_target=min_at_target)
    out.write_text(json.dumps(report,indent=2)+'\n');print('finished',report,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('a');parser.add_argument('b');parser.add_argument('slot',type=int)
    parser.add_argument('output',type=Path);parser.add_argument('--maxdim',type=int,default=150000);parser.add_argument('--limit',type=int,default=0)
    args=parser.parse_args();probe(args.a,args.b,args.slot,args.output,args.maxdim,args.limit)
