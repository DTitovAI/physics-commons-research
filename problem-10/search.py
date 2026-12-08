"""Search from a locally supplied task input. No graph witnesses are read.
Requires highspy and numpy. Use --fresh to rediscover the LP bounds from scratch.
The solver is used for discovery only. See verify.py for the exact proof.
"""
from fractions import Fraction
from math import lcm
from pathlib import Path
import argparse
import json
import random
import sys

import highspy as hs
import numpy as np

from universe import RAYS, ROOT, FULL, crossing, require, targets, universe, functions

def separate(edges, weights, n, h):
    """Find deficient terminal cuts by augmenting paths. Return both extreme min cuts."""
    live = [(a,b,w) for (a,b),w in zip(edges,weights) if w>1e-8]
    bad = set()
    for mask in range(1,64):
        source, sink = n, n+1
        residual = [{} for _ in range(n+2)]
        for i,j,w in live:
            residual[i][j] = residual[j][i] = w
        for i in range(7):
            t = source if mask>>i&1 else sink
            residual[i][t] = residual[t][i] = 1000
        flow = 0
        while flow+1e-7 < h[mask]:
            prev = {source:None}
            queue = [source]
            for i in queue:
                for j,w in residual[i].items():
                    if w>1e-8 and j not in prev:
                        prev[j] = i
                        queue.append(j)
                if sink in prev:
                    break
            if sink not in prev:
                bad.add(sum(1<<i for i in prev if i<n))
                back = {sink}
                queue = [sink]
                for i in queue:
                    for j in residual[i]:
                        if residual[j][i]>1e-8 and j not in back:
                            back.add(j)
                            queue.append(j)
                bad.add(sum(1<<i for i in range(n) if i not in back))
                break
            f, j = 1000, sink
            while j!=source:
                i = prev[j]
                f = min(f,residual[i][j])
                j = i
            flow += f
            j = sink
            while j!=source:
                i = prev[j]
                residual[i][j] -= f
                residual[j][i] += f
                j = i
    return sorted(bad)

class Model:
    def __init__(self, h, names, edges, upper, eqs):
        self.h, self.names, self.edges = h, names, edges
        self.n = len(edges)
        self.ids = np.arange(self.n,dtype=np.int32)
        self.upper = np.asarray(upper,dtype=float)
        self.rows = []
        self.lp = lp = hs.Highs()
        lp.silent()
        lp.setOptionValue('threads',1)
        lp.setOptionValue('mip_rel_gap',0.)
        lp.addVars(self.n,np.zeros(self.n),self.upper)
        for m in eqs:
            self.cut(m,True)

    def row(self,lo,hi,cols,weights):
        self.lp.addRow(lo,hi,len(cols),np.array(cols,np.int32),np.array(weights,float))

    def cut(self,m,eq):
        cols = crossing(self.edges,m)
        b = self.h[m&FULL]
        self.row(b,b if eq else hs.kHighsInf,cols,np.ones(len(cols)))
        self.rows.append(m)

    def solve(self,cost=None):
        if cost is not None:
            self.lp.changeColsCost(self.n,self.ids,np.asarray(cost,dtype=float))
        for _ in range(400):
            self.lp.run()
            require(self.lp.getModelStatus()==hs.HighsModelStatus.kOptimal, 'discovery LP/MIP')
            sol = self.lp.getSolution()
            v = sol.col_value[:self.n]
            bad = separate(self.edges,v,len(self.names),self.h)
            if not bad:
                return v
            for m in bad:
                self.cut(m,False)
        raise RuntimeError('cut generation did not converge')

    def sparse(self,limit):
        n, idx, lp = self.n,self.ids,self.lp
        rng = random.Random(33)
        for _ in range(55):
            self.solve([rng.uniform(-1,1) for _ in self.edges])
        lp.changeColsCost(n,idx,np.zeros(n))
        lp.addVars(n,np.zeros(n),np.ones(n))
        lp.changeColsIntegrality(n,idx+n,np.ones(n,np.uint8))
        lp.changeColsCost(n,idx+n,np.ones(n))
        for i in idx:
            self.row(-hs.kHighsInf,0,[i,i+n],[1,-self.upper[i]])
        self.row(0,limit,idx+n,np.ones(n))
        for v in range(7,len(self.names)):
            inc = [n+i for i,(s,t) in enumerate(self.edges) if v in (s,t)]
            for k in inc:
                self.row(0,hs.kHighsInf,inc,[-2 if j==k else 1 for j in inc])
        return self.solve()

def discover_caps(h,names,tight,edges):
    lp = Model(h,names,edges,[hs.kHighsInf]*len(edges),tight[:350])
    caps = []
    for i in lp.ids:
        cost = np.zeros(lp.n)
        cost[i] = -1
        v = lp.solve(cost)[i]
        require(abs(v-round(v))<1e-5,'unexpected edge cap')
        caps.append(round(v))
    return caps

def find(h,r,fresh):
    simple = r in (110,168)
    names,tight,edges = universe(h,{110:700,168:580}.get(r,800))
    if simple:
        eq = tight[:452]+[z for z in tight[452:] if not z&FULL]
        lp = Model(h,names,edges,[50.]*len(edges),eq)
        values = lp.solve(np.ones(len(edges)))
    else:
        if r==181:
            # Exploratory upper cap on the weights for this search only.
            caps = [2]*len(edges)
        elif fresh:
            caps = discover_caps(h,names,tight,edges)
        else:
            caps = json.loads((ROOT/'certificates'/f'{r}.json').read_text())['caps']
        upper = [v for v in caps if v]
        edges = [e for e,c in zip(edges,caps) if c]
        lp = Model(h,names,edges,upper,tight[:380])
        values = lp.sparse(22 if r in (145,181) else 35)
    sol = [(names[i],names[j],Fraction(w).limit_denominator(10000))
           for (i,j),w in zip(edges,values) if w>1e-7]
    scale = lcm(*(w.denominator for i,j,w in sol))
    result = [[i,j,int(w*scale)] for i,j,w in sol]
    require(functions(result)==[scale*z for z in h],'exact validation failed')
    print(r, 'edges',len(result),'scale',scale,'checked',file=sys.stderr,flush=True)
    return dict(ray=r,edges=result)

if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('input',type=Path)
    p.add_argument('--fresh',action='store_true')
    p.add_argument('--rays',type=int,nargs='+',default=RAYS)
    args = p.parse_args()
    out = [find(targets(args.input,r),r,args.fresh) for r in args.rays]
    print(json.dumps(dict(graphs=out),indent=1))
