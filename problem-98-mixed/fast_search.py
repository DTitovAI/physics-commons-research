"""Warm-start a larger mixed cell from a verified smaller geometry."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh,ArpackNoConvergence
from mixed_cells import Mixed,shapes,endpoints
from certificate import local_atoms
from gauges import extend


class Pencil:
    def __init__(self,parts):
        n=parts[0].shape[0]
        coordinates=[];values=[];columns=[]
        for j,m in enumerate(parts):
            z=m.tocoo();coordinates.append(z.row.astype(np.int64)*n+z.col)
            values.append(z.data)
            columns.append(np.full(z.nnz,j,dtype=np.int32))
        keys=np.concatenate(coordinates)
        pattern,reverse=np.unique(keys,return_inverse=True)
        row,col=(pattern//n).astype(np.int32),(pattern%n).astype(np.int32)
        indices=np.searchsorted(row,np.arange(n+1)).astype(np.int32)
        self.design=sparse.coo_matrix((np.concatenate(values),(reverse,np.concatenate(columns))),
                                    shape=(len(pattern),len(parts))).tocsr()
        self.design.eliminate_zeros()
        self.template=sparse.csr_matrix((np.zeros(len(pattern)),col,indices),shape=(n,n))
        self.row=row;self.col=col;self.previous=None
    def rays(self,w,rng):
        mat=self.template
        mat.data=self.design@w
        size=mat.shape[0]
        if size<=100:
            vals,vs=eigh(mat.toarray(),subset_by_index=(0,min(2,size-1)),check_finite=False)
        else:
            k=1 if size>1500 else 2
            initial=rng.standard_normal(size)
            if self.previous is not None:
                initial=self.previous+initial*(1e-4/np.sqrt(size))
            try:
                vals,vs=eigsh(mat,k=k,which='SA',tol=3e-8,v0=initial)
            except ArpackNoConvergence:
                vals,vs=eigsh(mat,k=k,which='SA',ncv=50,tol=1e-7,v0=rng.standard_normal(size))
        self.previous=vs[:,0]
        return [(val,-np.asarray((v[self.row]*v[self.col])@self.design).ravel()) for val,v in zip(vals,vs.T)]


def seed_weights(cell,record):
    old_names=record['operators']
    if (cell.points==list(map(tuple,record['points'])) and cell.extra==list(map(tuple,record['extra']))
            and cell.names[:len(old_names)]==old_names):
        return np.r_[record['weights'],np.zeros(len(cell.names)-len(old_names))]
    old=local_atoms(record['points'],record['extra'],record['operators'])
    new=local_atoms(cell.points,cell.extra,cell.names)
    keys=sorted(set().union(*old,*new))
    a=np.array([[float(term.get(k,0)) for term in new] for k in keys])
    b=np.array([sum(float(term.get(k,0))*w for term,w in zip(old,record['weights'])) for k in keys])
    c=np.array(cell.orbits);v=np.where(c=='v',1.,np.where(c=='w',.5,0.))
    a=np.vstack([a,(c=='q').astype(float),(c=='p').astype(float),v]);b=np.r_[b,1.,2*record['lower'],.09]
    # A sparse LP representation avoids spreading gauges over equivalent directions.
    bounds=[(-.10,.10) if t=='gauge' else (0,2) for t in c]
    n=len(c);zz=np.zeros((len(a),n));ones=np.eye(n)
    obj=np.r_[np.zeros(n),np.ones(n)]
    lp=linprog(obj,A_eq=np.column_stack((a,zz)),b_eq=b,
               A_ub=np.vstack([np.c_[ones,-ones],np.c_[-ones,-ones]]),b_ub=np.zeros(2*n),
               bounds=bounds+[(0,None)]*n,method='highs')
    if lp.success:
        return lp.x[:n]
    # A new footprint can turn a former partial dimer into a complete one.
    w=np.zeros(n);w[c=='q']=1/cell.n;w[c=='p']=1/sum(c=='p');w[v>0]=.09/sum(v)
    return w


def optimize(cell,record,steps,log,threshold=None):
    cats=np.array(cell.orbits);n=len(cats)
    q,p=cats=='q',cats=='p'
    v=np.where(cats=='v',1.,np.where(cats=='w',.5,0.))
    obj=-p.astype(float)/2
    eq=np.vstack((q.astype(float),v))
    w=seed_weights(cell,record)
    active=getattr(cell,'active_dimers',{d[2] for d in cell.names if d[0]=='p' and d[3] in (0,1)})
    passive=[i for i in range(cell.n) if i not in active]
    code=sum((cell.qs[i].astype(np.int64)<<j for j,i in enumerate(passive)),np.zeros(cell.dim,dtype=np.int64))
    D=sparse.diags(1/np.sqrt(sum((o.astype(float) for o in cell.qs),np.zeros(cell.dim))),format='csr')
    mats=[(D@m@D).tocsr() for m in cell.parts]
    cell.parts.clear()
    pencils=[]
    for val in np.unique(code):
        ind=np.flatnonzero(code==val)
        pencils.append(Pencil([m[ind,:][:,ind] for m in mats]))
    del mats
    rng=np.random.default_rng(68);cuts=[]
    best=(0.,None);upper=1.
    bounds=[(-.10,.10) if c=='gauge' else (0,2) for c in cats]
    scale=np.where(cats=='gauge',.25,1.)
    for step in range(steps):
        rays=[item for block in pencils for item in block.rays(w,rng)]
        rays.sort(key=lambda pair:pair[0])
        cuts.extend(b for x,b in rays[:min(30,len(rays))])
        shift=max(0.,-rays[0][0])+1e-8;cost=cell.n*shift/.82
        adj=w.copy();adj[q]+=shift
        for j,d in enumerate(cell.names):
            if d[0] in ('v','w'):
                adj[d[1]]+=cost*w[j]
                if d[0]=='v':adj[d[2]]+=cost*w[j]
        adj[v>0]*=1+cost;adj/=1+cost
        if -obj@adj>best[0]:
            best=(-obj@adj,adj.tolist())
        m=np.array(cuts);zero=np.zeros(len(m))
        lp=linprog(obj,A_eq=eq,b_eq=[1,.09],A_ub=m,b_ub=zero,bounds=bounds)
        assert lp.success,lp.message
        upper=-lp.fun
        if step%10==0:
            with log.open('a') as f:print(step,best[0],upper,file=f)
        if threshold is not None and (upper<threshold-0.000015 or best[0]>threshold+0.00004):
            break
        if upper-best[0]<.00018:break
        center=np.array(best[1])
        target=best[0]+min(.018,.63*(upper-best[0]))
        if threshold is not None and best[0]<threshold:
            target=min(target,threshold+.00025)
        aub=np.vstack((np.c_[m,zero],np.c_[np.eye(n),-scale],np.c_[-np.eye(n),-scale]))
        bb=np.r_[zero,center,-center]
        ae=np.c_[np.vstack((eq,-obj)),np.zeros(3)]
        opt=linprog(np.r_[np.zeros(n),1.],A_eq=ae,b_eq=[1,.09,target],A_ub=aub,b_ub=bb,bounds=bounds+[(0,None)])
        w=opt.x[:-1] if opt.success else (w+lp.x)/2
    return dict(points=cell.points,extra=cell.extra,operators=cell.names,weights=best[1],lower=best[0],
                upper=upper,dim=cell.dim,iterations=step+1,sectors=[z.template.shape[0] for z in pencils])


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('names',nargs='+');parser.add_argument('--seed',type=Path,required=True);parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--steps',type=int,default=70);parser.add_argument('--cross',type=int,default=2)
    parser.add_argument('--threshold',type=float)
    args=parser.parse_args();initial=json.loads(args.seed.read_text())
    for name in args.names:
        coords,tips=shapes()[name]; cell=Mixed(coords,tips)
        if args.cross:extend(cell,args.cross)
        suffix='-target' if args.threshold is not None else '-fast'
        res=optimize(cell,initial,args.steps,args.out/(name+suffix+'-progress.txt'),args.threshold)
        (args.out/(name+suffix+'.json')).write_text(json.dumps(res)+'\n')
        print(name,cell.physical,cell.dim,max(res['sectors']),res['lower'],res['upper'],flush=True)
