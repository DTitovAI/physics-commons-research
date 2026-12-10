"""Find a positive variational tower on a periodic blockade ring. The certificate is checked separately."""
from pathlib import Path
import argparse
import json
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.sparse import coo_matrix
from shells import OrbitChain

class Search:
    def __init__(self, chain):
        self.chain = chain
        L = chain.length
        self.cuts = np.cumsum([0]+list(map(len,chain.shells)))
        self.k = np.repeat(np.arange(L+1),np.diff(self.cuts))
        self.root_n = np.sqrt(np.concatenate(chain.sizes))
        irow,icol,data = [],[],[]
        for k in range(L):
            for i,row in enumerate(chain.up[k]):
                for j,count in row.items():
                    src = self.cuts[k]+i
                    dst = self.cuts[k+1]+j
                    irow.append(dst)
                    icol.append(src)
                    data.append(count*self.root_n[src]/self.root_n[dst])
        dim = len(self.k)
        self.B = coo_matrix((data,(irow,icol)),shape=(dim,dim)).tocsr()
        self.T = self.B.T.tocsr()
        raw = np.concatenate([np.array(f,dtype=float) for f in chain.fsa])*self.root_n
        self.f = raw / np.sqrt(self.by_shell(raw*raw))[self.k]

    def by_shell(self,arr):
        return np.bincount(self.k,weights=arr,minlength=self.chain.length+1)

    def variational(self,w,with_gradient=True):
        norms = np.sqrt(self.by_shell(w*w))[self.k]
        p = w/norms
        forward,back = self.B @ p, self.T @ p
        hops = self.by_shell(p*forward)
        next_hops = np.r_[hops[1:],0]
        left = forward - hops[self.k]*p
        right = back - next_hops[self.k]*p
        value = left@left + right@right
        if not with_gradient:
            return value
        grad = 2*(self.T@left + self.B@right - hops[self.k]*left - next_hops[self.k]*right)
        grad = (grad-p*self.by_shell(grad*p)[self.k])/norms
        return value,grad

    def impose_cap(self, p, threshold=0.990000005):
        p = np.maximum(p,1e-16)
        p = p / np.sqrt(self.by_shell(p*p))[self.k]
        overlap = self.by_shell(p*self.f)
        perpendicular = p - self.f*overlap[self.k]
        tangent = np.sqrt(self.by_shell(perpendicular*perpendicular))
        bad = overlap < np.sqrt(threshold)
        if np.any(bad):
            where = bad[self.k]
            p[where] = (np.sqrt(threshold)*self.f[where] +
                        np.sqrt(1-threshold)*perpendicular[where]/tangent[self.k[where]])
        assert np.min(p)>0
        return p

    def integer_spec(self, p):
        rows=[]
        for k,masks in enumerate(self.chain.shells):
            lo,hi=self.cuts[k:k+2]
            weights = p[lo:hi]/self.root_n[lo:hi]
            ints = np.maximum(1,np.rint(weights/weights.max()*10**12)).astype(np.int64)
            for i,mask in enumerate(masks):
                if int(ints[i])!=self.chain.fsa[k][i]:
                    rows.append((mask,int(ints[i])))
        return {"scale":1,"overrides":sorted(rows)}

    def fit(self):
        initial=self.variational(self.f,False)
        result = minimize(self.variational,self.f,jac=True,method="L-BFGS-B",
                          options={"maxiter":2400,"gtol":3e-9,"ftol":3e-15,"maxcor":12})
        p=self.impose_cap(result.x)
        # Projected gradient descent if enforcing the shellwise constraints moved the minimizer.
        cost=self.variational(p,False)
        step=0.001
        for _ in range(6500):
            _,grad=self.variational(p)
            q=self.impose_cap(p-step*grad)
            new=self.variational(q,False)
            if new<cost:
                p,cost=q,new
                step=min(step*1.08,0.09)
            else:
                step*=0.5
                if step<1e-10:
                    break
        print("length",self.chain.length,"baseline",initial/(self.chain.length+1),
              "new",cost/(self.chain.length+1),"min squared overlap",self.by_shell(p*self.f).min()**2,
              "iterations",result.nit,flush=True)
        return p


def dual_parameters(model, spec):
    """Choose rational eigenvalue bounds. verify.py subsequently certifies each choice."""
    weights = model.chain.candidate(spec)
    raw = np.concatenate(weights).astype(float)*model.root_n
    u = raw/np.sqrt(model.by_shell(raw*raw))[model.k]
    prev_image, next_image = model.B@u, model.T@u
    gram_action = model.B@next_image + model.T@prev_image
    parameters = []
    for k in range(2, model.chain.length-1):
        selected = model.k == k
        columns = np.column_stack([v[selected] for v in (u, gram_action, prev_image, next_image, model.f)])
        _, small = np.linalg.qr(columns)
        p, dp, left, right, f = small.T
        G = np.outer(p, dp) + np.outer(dp, p) - 2*(np.outer(left, left)+np.outer(right, right))
        F = np.outer(f, f)

        def minimum(eta):
            return min(0.0, np.linalg.eigvalsh(G-eta*F)[0])

        optimum = minimize_scalar(lambda eta: -(minimum(eta)+0.99*eta),
                                  bounds=(0.0, 500.0), method="bounded")
        eta_milli = round(optimum.x*1000)
        lam = int(np.floor(minimum(eta_milli/1000)*10**8-0.1))
        parameters.append((eta_milli,lam))
    return parameters


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group(required=True)
    options.add_argument("--output", type=Path, help="write the computed integer tower to this path")
    options.add_argument("--dual", type=Path, help="derive lower-bound parameters for this tower")
    args = parser.parse_args()
    model = Search(OrbitChain(24))
    if args.output:
        candidate = model.integer_spec(model.fit())
        args.output.write_text(json.dumps(candidate, separators=(",", ":"))+"\n")
    else:
        print(json.dumps(dual_parameters(model, json.loads(args.dual.read_bytes()))))
