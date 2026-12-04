"""Find a signed-window witness using a linear program and continuous separation.

Floating point is used only to discover coefficients. Test the result with audit.py
or with the original project verifier after rebuilding the integer certificate.
"""
import argparse
from fractions import Fraction
from math import comb
from pathlib import Path
import json

import highspy
import numpy as np
from scipy.sparse import csr_matrix
from scipy.special import eval_genlaguerre


class Basis:
    def __init__(self, order, charge):
        self.order = order
        self.charge_shift = (charge-1)/24
        self.indices = [(m,d-m) for d in range(1,order+1,2) for m in range(d+1)]
        self.m, self.n = np.asarray(self.indices).T

    def factors(self, h, derivative=0):
        # The omitted (4 pi)^derivative is positive and common to each sign constraint.
        h = np.asarray(h).reshape(-1,1)
        orders = np.arange(self.order+1-derivative)
        out = np.zeros((h.size,self.order+1))
        out[:,derivative:] = (-1)**derivative * eval_genlaguerre(
            orders, derivative-.5, 4*np.pi*(h-self.charge_shift))
        return out

    def bulk(self,h,hbar):
        return self.factors(h)[:,self.m] * self.factors(hbar)[:,self.n]

    def vacuum(self):
        q = np.exp(-2*np.pi)
        return np.exp(4*np.pi*self.charge_shift) * (self.bulk(0,0)
                - q*(self.bulk(1,0)+self.bulk(0,1)) + q*q*self.bulk(1,1))[0]

    def chiral(self,spin):
        k = abs(spin)
        q = np.exp(-2*np.pi)
        return self.bulk(k,0)-q*self.bulk(k,1) if spin>0 else self.bulk(0,k)-q*self.bulk(1,k)

    def infinite_spin_rows(self,K):
        at_K = np.array([self.factors(K,r)[0] for r in range(self.order+1)])
        at_zero = np.array([self.factors(0,r)[0] for r in range(self.order+1)])
        current = at_zero[0] - np.exp(-2*np.pi)*self.factors(1)[0]
        rows = []
        for m,n in ((self.m,self.n),(self.n,self.m)):
            left,right = at_K[:,m],at_zero[:,n]
            for j in range(self.order+1):
                rows.append(left[j]*current[n])
                for ell in range(self.order-j+1):
                    rows.append(sum(comb(ell,r)*left[j+r]*right[ell-r] for r in range(ell+1)))
        return np.asarray(rows)

    def infinite_dimension_rows(self,spin,start):
        m,n = (self.m,self.n) if spin>=0 else (self.n,self.m)
        left = np.array([self.factors(abs(spin)+start,r)[0,m] for r in range(self.order+1)])
        right = np.array([self.factors(start,r)[0,n] for r in range(self.order+1)])
        return np.array([sum(comb(j,r)*left[r]*right[j-r] for r in range(j+1))
                         for j in range(self.order+1)])


def mesh(a,b,step):
    return np.linspace(a,b,max(2,int(np.ceil((b-a)/step))+1))


def normalized(matrix, rhs):
    scale = np.max(abs(matrix),axis=1)
    mask = scale>0
    return matrix[mask]/scale[mask,None], np.broadcast_to(rhs,scale.shape)[mask]/scale[mask]


class Interval:
    def __init__(self,basis,spin,a,b,weight):
        self.basis,self.spin,self.a,self.b,self.weight = basis,spin,a,b,weight
        edge = min(b-a,.45)
        near = np.geomspace(min(1e-8,edge/100),min(edge,.12),72)
        self.t = np.unique(np.r_[mesh(a,b,.02),a+near,b-near,mesh(a,a+edge,.0025),mesh(b-edge,b,.006)])
        self.A,self.y = self.at(self.t)

    def at(self,t):
        spin = self.spin
        matrix = self.basis.bulk(max(spin,0)+t, max(-spin,0)+t)
        rhs = -self.weight*np.exp(2*np.pi*(abs(spin)+2*t-2*self.basis.charge_shift)) if self.weight else 0.
        return normalized(matrix,rhs)

    def minima(self,x,limit,max_count=None):
        z = self.A@x-self.y
        j = 1+np.flatnonzero((z[1:-1]<=z[:-2]) & (z[1:-1]<=z[2:]) & (z[1:-1]<1.))
        left,right = self.t[j-1], self.t[j+1]
        if not j.size:
            return None
        for _ in range(20):
            p,q = (2*left+right)/3,(left+2*right)/3
            a,b = self.at(p)
            c,d = self.at(q)
            lower = a@x-b < c@x-d
            left,right = np.where(lower,left,p),np.where(lower,q,right)
        matrix,rhs = self.at((left+right)/2)
        slack = matrix@x-rhs
        use = np.flatnonzero(slack < limit)
        if max_count is not None and len(use)>max_count:
            use = use[np.argsort(slack[use])[:max_count]]
        return (matrix[use],rhs[use]) if len(use) else None


def vector_record(o,x):
    return {'weight':o.sign,'integer_rhs':4 if o.sign==1 else -3,
            'order':o.order,'spin_tail':o.tail,
            'laguerre_numerators':[round(float(v)*10**11) for v in x]}


def quadratic_search(o,base,a,y,edges,vacuum):
    import clarabel
    from scipy.sparse import csc_matrix, eye
    n = len(base)
    scale = np.max(abs(vacuum))
    matrices = [vacuum/scale]
    targets = [o.vacuum/scale]
    used = np.zeros(len(y),dtype=bool)
    x = base.copy()
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.max_iter = 160
    settings.tol_feas = 5e-10
    settings.tol_gap_rel = settings.tol_gap_abs = 5e-9
    for iteration in range(60):
        slack = a@x-y
        new = np.flatnonzero((slack<.72*o.margin) & ~used)
        ids = new[np.argsort(slack[new])[:90]]
        if not iteration:
            ids = np.unique(np.r_[ids,np.arange(0,len(y),max(1,len(y)//300))])
        if len(ids):
            matrices.extend(a[ids])
            targets.extend(y[ids]+o.margin)
            used[ids] = True
        added = len(ids)
        for curve in edges:
            new = curve.minima(x,.72*o.margin,max_count=3)
            if new is not None:
                mat,rhs = new
                matrices.extend(mat)
                targets.extend(rhs+o.margin)
                added += len(rhs)
        print(iteration,'new inequalities',added,flush=True)
        if iteration and added==0:
            return vector_record(o,x)
        mat = np.array(matrices)
        rhs = np.array(targets)-mat@base
        constraint = clarabel.NonnegativeConeT(len(rhs))
        solver = clarabel.DefaultSolver(eye(n,format='csc'),np.zeros(n),csc_matrix(-mat),
                                        -rhs,[constraint],settings)
        answer = solver.solve()
        if str(answer.status) not in ('Solved','AlmostSolved'):
            raise RuntimeError(str(answer.status))
        x = base+np.array(answer.x)
    raise RuntimeError("quadratic separation iteration limit")


def find_witness(o):
    basis = Basis(o.order,float(o.charge_hi))
    n = len(basis.indices)
    base = np.zeros(n)
    if o.seed:
        seed = json.loads(o.seed.read_text())
        record = next(f for f in seed['functionals'] if f['weight']==o.sign)
        vec = np.array(record['laguerre_numerators'],dtype=float)/seed['decimal_denominator']
        base[:min(n,len(vec))] = vec[:n]

    edges = []
    matrices = []
    targets = []

    def fixed(matrix,rhs=0.):
        a,y = normalized(matrix,rhs)
        matrices.append(a)
        targets.append(y)

    fixed(basis.infinite_spin_rows(o.tail))
    for charge in sorted({o.charge_lo,(o.charge_lo+o.charge_hi)/2,o.charge_hi}):
        local = Basis(o.order,float(charge))
        fixed(local.vacuum()[None,:],o.vacuum)
        for spin in range(1-o.tail,o.tail):
            if spin:
                w = o.sign*(int(spin==1)-int(spin==2))
                rhs = -w*np.exp(2*np.pi*(abs(spin)-2*local.charge_shift)) if w else 0.
                fixed(local.chiral(spin),rhs)
    for spin in range(1-o.tail,o.tail):
        low = max(0.,(float(o.gap)-abs(spin))/2)
        cutoff = (float(o.window)-1)/2
        spans = [(low,o.top,0)]
        if spin == 1:
            eps = float((o.charge_hi-o.charge_lo)/24) if o.sign<0 else 0.
            spans = [(low,cutoff+eps,o.sign),(cutoff,o.top,0)]
        for start,end,w in spans:
            curve = Interval(basis,spin,start,end,w)
            a,y = curve.at(mesh(start,end,.13))
            matrices.append(a)
            targets.append(y)
            edges.append(curve)
        fixed(basis.infinite_dimension_rows(spin,o.top))
    a,y = np.vstack(matrices),np.concatenate(targets)
    if o.quadratic:
        return quadratic_search(o,base,a,y,edges,basis.vacuum())
    solver = highspy.Highs()
    for name,value in {'output_flag':False,'threads':1,'small_matrix_value':1e-12,
                       'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9}.items():
        solver.setOptionValue(name,value)
    solver.addVars(n+1,np.r_[np.repeat(-1e4,n),0.],np.repeat(1e4,n+1))
    solver.changeColCost(n,1.)

    def add(matrix,rhs):
        sparse = csr_matrix(matrix)
        solver.addRows(len(rhs),rhs,np.repeat(highspy.kHighsInf,len(rhs)),sparse.nnz,
                       sparse.indptr,sparse.indices,sparse.data)

    def add_sign(matrix,rhs):
        add(np.column_stack((matrix,np.zeros(len(rhs)))),rhs+o.margin-matrix@base)

    eye = np.eye(n)
    add(np.column_stack((np.vstack((eye,-eye)),np.ones(2*n))),np.zeros(2*n))
    used = np.zeros(len(y),dtype=bool)
    x = base.copy()
    for iteration in range(60):
        limit = max(4*o.margin,.0008) if iteration==0 else .8*o.margin
        new = (a@x-y<limit) & ~used
        added = int(sum(new))
        if added:
            add_sign(a[new],y[new])
            used |= new
        for curve in edges:
            cut = curve.minima(x,limit)
            if cut is not None:
                add_sign(*cut)
                added += len(cut[1])
        print(iteration,'new inequalities',added,flush=True)
        if not added and iteration:
            return vector_record(o,x)
        solver.run()
        if solver.getModelStatus()!=highspy.HighsModelStatus.kOptimal:
            raise RuntimeError(solver.modelStatusToString(solver.getModelStatus()))
        x = base+np.array(solver.getSolution().col_value[:n])
    raise RuntimeError("separation iteration limit")


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output',type=Path)
    ap.add_argument('--seed',type=Path)
    ap.add_argument('--quadratic',action='store_true')
    for key,kind,default in [('order',int,37),('tail',int,19),('top',float,14.),('window',Fraction,Fraction(8)),
                             ('sign',int,1),('vacuum',float,3.0006),('margin',float,.00014),
                             ('gap',Fraction,Fraction(2,25)),('charge-lo',Fraction,Fraction(1003,1000)),
                             ('charge-hi',Fraction,Fraction(1003,1000))]:
        ap.add_argument('--'+key,type=kind,default=default)
    args = ap.parse_args()
    if (args.order<1 or args.order%2==0 or args.sign not in (-1,1) or args.window<=3
            or not 1<args.charge_lo<=args.charge_hi or not 0<args.gap<1
            or args.top <= (args.window-1)/2):
        ap.error("invalid derivative, window, charge, cutoff or gap")
    args.output.write_text(json.dumps(find_witness(args),separators=(',',':'))+'\n')
