"""Search mixed-dimensional cells, allowing cut boundary dimers and overlap costs.

Independent of the benchmark checker. All physical-bond coefficients are later
matched after averaging over the exact space group by certificate.py.
"""
import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh,ArpackNoConvergence


def endpoints(c):
    u,v,z = c
    x,y = u+v,v-u
    if (x+z)%2==0:
        return ((x,y,z),(x+1,y+1,z))
    return ((x+1,y,z),(x,y+1,z))


def apices(c):
    u,v,z = c
    x,y=u+v,v-u
    return sorted({(x+i,y+j,z) for i,j in product(range(2),repeat=2)}-set(endpoints(c)))


def shapes():
    sq=[(0,0,0),(1,0,0),(1,1,0),(0,1,0)]
    arm=lambda i: [s for s in apices(sq[i]) if not any(s in endpoints(q) for q in sq)][0]
    up=lambda i: (*sq[i][:2],1)
    tip=lambda i,k=0: endpoints(up(i))[k]
    elbow=sq[:3]
    results={}
    for j,base in [('elbow',elbow),('ring',sq)]:
        for extra in ([tip(0)],[arm(1),tip(0)],[arm(0),tip(0)],[arm(2),tip(0)],
                      [arm(0),arm(1),tip(0)], [arm(0),arm(2),tip(0)], [arm(1),arm(3),tip(0)],
                      [arm(0),arm(1),arm(2),arm(3),tip(0)], [tip(0),tip(2)],[tip(0),tip(1)]):
            name=f'{j}{len(results)}'
            results[name]=(base,extra)
    for j,extra in enumerate([[],[arm(0)],[arm(1)],[arm(2)],[arm(0),arm(2)],
                               [arm(1),arm(3)],[arm(0),arm(1),arm(2),arm(3)]]):
        results[f'complete{j}']=(sq+[up(0)],extra)
    rect=sq+[(2,0,0),(2,1,0)]
    for j,base in enumerate([rect,sq+[(2,0,0)],sq+[(2,0,0),(1,2,0)]]):
        for k,extra in enumerate([[tip(1)], [tip(1),tip(2)], [arm(0),arm(3),tip(1)]]):
            results[f'wide{j}{k}']=(base,extra)
    center=(0,0,0)
    incoming=[(0,-1,0),center,(0,1,0)]
    top=(0,0,1)
    for k,points in enumerate([incoming,incoming+[top],incoming+[(1,0,0)],incoming+[(1,0,0),top]]):
        planar=[s for s in apices(center) if all(s not in endpoints(q) for q in points)]
        for count in range(len(planar)+1):
            for vertical in (0,1):
                tips=planar[:count]
                if top not in points:
                    tips=tips+[endpoints(top)[0]]
                if vertical:
                    tips=tips+[endpoints((0,0,-1))[1]]
                results[f'fork{k}{count}{vertical}']=(points,tips)
    for size,active in enumerate([sq[:2],sq[:3],sq]):
        sources=[]
        for u,v,z in active:
            incoming_axis=1-(u+v+z)%2
            for s in (-1,1):
                c=(u+(s if incoming_axis==0 else 0),v+(s if incoming_axis==1 else 0),z)
                if c not in active and c not in sources:
                    sources.append(c)
        for missing in range(min(3,len(sources))+1):
            points=active+sources[:len(sources)-missing]
            outside=sorted({s for c in active for s in apices(c)}-{s for q in points for s in endpoints(q)})
            for topid in range(min(2,len(active))):
                up=(*active[topid][:2],1)
                for kind in ('s','d'):
                    pp=points+[up] if kind=='d' else points
                    ss=outside if kind=='d' else outside+[endpoints(up)[0]]
                    results[f'paired{size}{missing}{topid}{kind}']=(pp,ss)
                results[f'both{size}{missing}{topid}']=(points+[up,(*up[:2],-1)],outside)
            results[f'prism{size}{missing}']=(points+[(*c[:2],1) for c in active[:2]],outside)
    center=(0,0,0)
    incoming=[(0,-1,0),center,(0,1,0)]
    outgoing=[(-1,0,0),(1,0,0)]
    for full in range(3):
        planar=incoming+outgoing[:full]
        tips=sorted(set(apices(center))-{s for c in planar for s in endpoints(c)})
        for vcount in (1,2):
            results[f'star{full}{vcount}']=(planar+[(0,0,1),(0,0,-1)][:vcount],tips)
    base,tips=results['prism00']
    upper=base[-2:]
    fringe=sorted({s for c in upper for s in apices(c)}-{s for q in upper for s in endpoints(q)})
    for k in range(1,len(fringe)+1):
        for slots in combinations(range(len(fringe)),k):
            results['rooftips'+''.join(map(str,slots))]=(base,tips+[fringe[i] for i in slots])
    for i,c in enumerate(base[:5]):
        for z in (1,-1):
            vert=(*c[:2],z)
            if vert not in base:
                results[f'roof{i}'+('u' if z==1 else 'd')]=(base+[vert],tips)
    for j,c in enumerate(upper):
        for k,q0 in enumerate(fringe):
            zdown=(*c[:2],-1)
            results[f'hybrid{j}{k}']=(base+[zdown],tips+[q0])
        partner=upper[1-j]
        for k,tip in enumerate(endpoints((*partner[:2],-1))):
            results[f'trilayer{j}{k}']=(base+[(*c[:2],-1)],tips+[tip])
    return results


q=np.array([[0,1,0,0],[2**-0.5,0,2**-0.5,0],[-2**-0.5,0,2**-0.5,0],[0,0,0,1.]])
z1=np.diag([.5,-.5])
p1=np.array([[0,1],[0,0.]])
spins={}
for i in (0,1):
    spins[i]=[q.T@(np.kron(m,np.eye(2)) if i==0 else np.kron(np.eye(2),m))@q for m in (z1,p1)]
spins[2]=[a+b for a,b in zip(spins[0],spins[1])]
spins[3]=(z1,p1)


class Mixed:
    def __init__(self,points,extra,overlap=True):
        self.points=list(map(tuple,points))
        self.extra=list(map(tuple,extra))
        self.n=len(points)
        self.sitegroups=[endpoints(c) for c in self.points]+[(s,) for s in self.extra]
        sites=[p for pair in self.sitegroups for p in pair]
        assert len(set(sites))==len(sites)
        self.physical=len(sites)
        self.owner={p:(i,k if len(pair)==2 else 3) for i,pair in enumerate(self.sitegroups) for k,p in enumerate(pair)}
        self.offsets=np.cumsum([0]+[2]*self.n+[1]*len(extra))[:-1]
        states=np.arange(1<<self.physical,dtype=np.int32)
        mag=np.zeros(len(states),dtype=np.int8)
        for i in range(len(self.sitegroups)):
            local=np.array([0,2,0,-2]) if i<self.n else np.array([1,-1])
            mask=3 if i<self.n else 1
            mag+=local[(states>>self.offsets[i])&mask]
        self.states=states[(mag==self.physical%2)&((states&((1<<(2*self.n))-1))!=0)]
        self.lookup=np.full(len(states),-1,dtype=np.int32)
        self.lookup[self.states]=np.arange(len(self.states))
        self.dim=len(self.states)
        self.qs=[((self.states>>self.offsets[i])&3)!=0 for i in range(self.n)]
        self.parts=[]
        self.names=[]
        self.orbits=[]
        for i,c in enumerate(self.points):
            self.add(['q',i],'q',sparse.diags(self.qs[i].astype(float),format='csr'))
        for i,c in enumerate(self.points):
            for apex in apices(c):
                if apex in self.owner:
                    j,k=self.owner[apex]
                    self.add(['p',i,j,k],'p',self.exchange(i,j,2,k))
            for dz in (-1,1):
                other=(*c[:2],c[2]+dz)
                if other in self.points:
                    j=self.points.index(other)
                    if i<j:
                        self.add(['v',i,j,2],'v',self.exchange(i,j,2,2))
                else:
                    for s in endpoints(other):
                        if s in self.extra:
                            j,k=self.owner[s]
                            self.add(['w',i,j,k],'w',self.exchange(i,j,2,k))
        if overlap:
            self.add_overlaps()

    def add(self,desc,orbit,mat):
        self.names.append(desc)
        self.orbits.append(orbit)
        self.parts.append(mat)

    def exchange(self,i,j,a,b):
        za,pa=spins[a]
        zb,pb=spins[b]
        d=zb.shape[0]
        mat=np.kron(za,zb)+(np.kron(pa,pb.T)+np.kron(pa.T,pb))/2
        mat[abs(mat)<1e-10]=0
        maska,maskb=za.shape[0]-1,zb.shape[0]-1
        codes=((self.states>>self.offsets[i])&maska)*d+((self.states>>self.offsets[j])&maskb)
        rows=[]; cols=[]; data=[]
        for old in range(mat.shape[0]):
            src=np.flatnonzero(codes==old)
            for new in np.flatnonzero(mat[:,old]):
                dis=((new//d-old//d)<<self.offsets[i])+((new%d-old%d)<<self.offsets[j])
                dests=self.lookup[self.states[src]+dis]
                assert np.all(dests>=0)
                rows.append(dests);cols.append(src);data.append(np.full(len(src),mat[new,old]))
        return sparse.coo_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),shape=(self.dim,self.dim)).tocsr()

    def add_overlaps(self):
        pairs={}
        for i,j in combinations(range(self.n),2):
            du,dv,dz=map(abs,np.subtract(self.points[i],self.points[j]))
            # Absolute planar axes can only be interchanged if local parity is exchanged.
            oriented=[(du,dv,dz) if sum(self.points[k])%2==0 else (dv,du,dz) for k in (i,j)]
            pairs.setdefault(min(oriented),[]).append((i,j))
        for group in pairs.values():
            if len(group)<2:
                continue
            for observable in ('qq','tt','tt2'):
                matrices=[]
                for i,j in group:
                    if observable=='qq':
                        m=sparse.diags((self.qs[i]&self.qs[j]).astype(float),format='csr')
                    else:
                        m=self.exchange(i,j,2,2)
                        if observable=='tt2':
                            m=m@m
                    matrices.append(m)
                for k in range(1,len(group)):
                    self.add([observable,*group[k],*group[0]],'gauge',matrices[k]-matrices[0])

    def optimize(self,iterations,seed=913,start=None):
        n=len(self.parts)
        categories=np.array(self.orbits)
        weights=np.zeros(n)
        weights[categories=='q']=1/self.n
        weights[categories=='p']=1./sum(categories=='p')
        coeff=np.where(categories=='v',1.,np.where(categories=='w',.5,0.))
        weights[coeff>0]=.09/sum(coeff)
        if start is not None:
            weights=np.array(start)
        objective=-.5*(categories=='p').astype(float)
        equal=np.array([(categories=='q').astype(float),coeff])
        cuts=[]
        rng=np.random.default_rng(seed)
        upper=2.
        best=(0.,None)
        for it in range(iterations):
            op=sum((w*m for w,m in zip(weights,self.parts) if w),sparse.csr_matrix((self.dim,self.dim)))
            if self.dim<=170:
                vals,vecs=eigh(op.toarray(),subset_by_index=(0,min(3,self.dim-1)))
            else:
                try:
                    vals,vecs=eigsh(op,k=4,which='SA',tol=1e-9,v0=rng.standard_normal(self.dim))
                except ArpackNoConvergence:
                    vals,vecs=eigsh(op,k=4,which='SA',ncv=60,tol=1e-8,v0=rng.standard_normal(self.dim))
            g=-float(objective@weights)
            shift=max(0.,-min(vals))+1e-9
            # Mix back the fixed vertical ratio using a pure, manifestly PSD column term.
            cost=self.n*shift/(1-.18)
            adjusted=weights.copy()
            adjusted[categories=='q']+=shift
            for value,desc in zip(weights,self.names):
                if desc[0]=='v':
                    adjusted[desc[1]]+=cost*value
                    adjusted[desc[2]]+=cost*value
                elif desc[0]=='w':
                    adjusted[desc[1]]+=cost*value
            adjusted[coeff>0]*=1+cost
            adjusted/=1+cost
            lo=g/(1+cost)
            if lo>best[0]:
                best=lo,adjusted.tolist()
            for vec in vecs.T:
                cuts.append([-float(vec@(m@vec)) for m in self.parts])
            bounds=[(-.10,.10) if c=='gauge' else (0,2) for c in categories]
            opt=linprog(objective,A_ub=cuts,b_ub=np.zeros(len(cuts)),A_eq=equal,b_eq=[1,.09],bounds=bounds,method='highs')
            assert opt.success,opt.message
            upper=-opt.fun
            if upper-best[0]<.00018:
                break
            mix=.75 if it%5 else .92
            weights=weights*(1-mix)+opt.x*mix
        return dict(points=self.points,extra=self.extra,operators=self.names,weights=best[1],lower=best[0],upper=upper,dim=self.dim,iterations=it+1)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('names',nargs='+')
    p.add_argument('--steps',type=int,default=80)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--plain',action='store_true')
    args=p.parse_args()
    for name in args.names:
        points,extra=shapes()[name]
        cell=Mixed(points,extra,not args.plain)
        result=cell.optimize(args.steps)
        out=args.out/(name+('-plain' if args.plain else '')+'.json')
        out.write_text(json.dumps(result)+'\n')
        print(name,cell.physical,cell.dim,len(cell.parts),round(result['lower'],7),round(result['upper'],7),flush=True)


if __name__=='__main__':
    main()
