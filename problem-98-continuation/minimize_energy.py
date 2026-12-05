"""Search a full-space, volume-uniform energy floor at the specified couplings."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from quadratic import enable
from stabilize import prepare


def search(shape,source,out,steps):
    c,w,blocks=prepare(shape,source,normalize_count=False)
    cat=np.array(c.orbits);q,p=cat=='q',cat=='p'
    v=np.where(cat=='v',1.,np.where(cat=='w',.5,0))
    w[p]*=1.26/sum(w[p])
    eq=np.c_[np.vstack([q,p,v]),np.zeros(3)];rhs=[1.,1.26,.09]
    A=[];center=w.copy();best=-1.;trust=.008
    rng=np.random.default_rng(23998)
    for k in range(steps):
        ray=[min(b.rays(w,rng),key=lambda row:row[0]) for b in blocks]
        val=min(pair[0] for pair in ray)
        A.extend(pair[1] for pair in ray)
        if val>best+1e-9:
            center=w.copy();best=val;trust=min(.018,1.16*trust)
            out.write_text(json.dumps(dict(points=c.points,extra=c.extra,operators=c.names,
                    weights=w.tolist(),lower=.63,g=.63,numerical_floor=best))+'\n')
        else:
            trust=max(.00015,.66*trust)
        if k%4==0:print(k,best,trust,flush=True)
        signs=np.where(cat=='gauge',.38,1.)
        mins=np.maximum(np.where(cat=='gauge',-.13,0.),center-trust*signs)
        maxs=np.minimum(np.where(cat=='gauge',.13,1.5),center+trust*signs)
        result=linprog(np.r_[np.zeros(len(w)),-1.],A_ub=np.c_[np.asarray(A),np.ones(len(A))],
               b_ub=np.zeros(len(A)),A_eq=eq,b_eq=rhs,bounds=list(zip(mins,maxs))+[(None,None)],method='highs')
        assert result.success,result.message
        w=result.x[:-1]
        if len(A)>600:
            z=np.array(A);ix=np.argsort(np.maximum(z@w,z@center))[-420:]
            A=[A[i] for i in sorted(ix)]
    print('best numerical local lower estimate',best,flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('shape');a.add_argument('seed',type=Path)
    a.add_argument('out',type=Path);a.add_argument('--steps',type=int,default=65)
    z=a.parse_args();enable();search(z.shape,json.loads(z.seed.read_text()),z.out,z.steps)
