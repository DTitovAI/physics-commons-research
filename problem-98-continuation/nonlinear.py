"""Smooth sequential quadratic optimization of the separate spin-sector margins."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from stabilize import prepare
from quadratic import enable


def optimize(name, record, steps, radius, out):
    cell, seed, blocks=prepare(name,record)
    orb=np.array(cell.orbits)
    q,p=orb=='q',orb=='p'
    v=np.where(orb=='v',1.,np.where(orb=='w',.5,0.))
    log=out.with_suffix('.log')
    engine=np.random.default_rng(2842)
    last=None
    evaluations=0
    best=0.
    # Normalize increments, exchange, and constraints to magnitudes of order one.
    span=np.where(orb=='gauge',radius*.65,radius)
    def oracle(z):
        nonlocal last,evaluations,best
        if last is not None and np.array_equal(z,last[0]):
            return last[1:]
        w=seed+span*z
        ray=[min(block.rays(w,engine),key=lambda r:r[0]) for block in blocks]
        vals=np.array([v for v,b in ray]); grads=-np.array([b for v,b in ray])
        worst=vals.min()
        shift=max(0.,-worst)+2e-8;cost=cell.n*shift/.82
        adj=w.copy();adj[q]+=shift
        for j,op in enumerate(cell.names):
            if op[0] in ('v','w'):
                adj[op[1]]+=cost*w[j]
                if op[0]=='v':
                    adj[op[2]]+=cost*w[j]
        adj[v>0]*=1+cost
        adj/=1+cost
        g=adj[p].sum()/2
        if g>best and abs(adj[q].sum()-1)<2e-8 and abs(v@adj-.09)<2e-8:
            best=g
            result=dict(points=cell.points,extra=cell.extra,operators=cell.names,weights=adj.tolist(),
                        lower=float(g),evaluations=evaluations)
            out.write_text(json.dumps(result)+'\n')
        if evaluations%8==0:
            print(evaluations,'safe',best,'requested',w[p].sum()/2,'margin',worst,flush=True)
        evaluations+=1
        last=(z.copy(),(vals-2e-7)/radius,grads*span[None,:]/radius)
        return last[1:]
    a=np.vstack((q,v))*span/radius
    eqb=(np.array([1.,.09])-np.vstack((q,v))@seed)/radius
    grad=-(p.astype(float)*span/radius)/2
    lo=np.maximum(-1.,(np.where(orb=='gauge',-.125,0.)-seed)/span)
    hi=np.minimum(1.,(np.where(orb=='gauge', .125,2.)-seed)/span)
    def objective(z):
        return grad@z+1e-5*z@z
    sol=minimize(objective,np.zeros(len(seed)),jac=lambda z:grad+2e-5*z,
                 bounds=list(zip(lo,hi)),constraints=[
                     dict(type='eq',fun=lambda z:a@z-eqb,jac=lambda z:a),
                     dict(type='ineq',fun=lambda z:oracle(z)[0],jac=lambda z:oracle(z)[1])],
                 method='SLSQP',options={'maxiter':steps,'ftol':5e-8,'disp':False})
    print('stopped',sol.message,sol.nit,'calls',evaluations,'best',best,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('name');p.add_argument('seed',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--steps',type=int,default=90);p.add_argument('--radius',type=float,default=.009)
    a=p.parse_args();enable()
    optimize(a.name,json.loads(a.seed.read_text()),a.steps,a.radius,a.out)
