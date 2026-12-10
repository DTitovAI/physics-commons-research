"""Search the full three-outcome local polytope for two-scale qubit measurements."""
import argparse
import itertools
import json
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import linprog


@lru_cache(maxsize=8)
def local_form(m,n):
    # A hidden record fixes one of Alice's 3^m deterministic output strings.
    # Bob's two explicit outputs are + and miss. The third one is the remainder.
    strings=np.asarray(list(itertools.product(range(3),repeat=m)),dtype=np.int8)
    return form_for_strings(strings,n)


def form_for_strings(strings,n):
    m=strings.shape[1]
    count=len(strings)
    masks=np.vstack([np.ones(count)]+[strings[:,x]==a for x in range(m) for a in (0,2)])
    eq=sparse.kron(sparse.eye(1+2*n),sparse.csr_matrix(masks),format="csr")
    eye=sparse.eye(count,format="csr")
    ub=sparse.hstack([-sparse.vstack([eye]*n),
        sparse.kron(sparse.eye(n),sparse.hstack([eye,eye]))],format="csr")
    return eq,ub


def probabilities(q,A,B):
    # The plus ray is (z |0>+|1>)/sqrt(1+|z|^2).
    A,B=np.asarray(A,complex),np.asarray(B,complex)
    u,v=abs(A)**2,abs(B)**2
    state=1+q*q
    pa=(u+q*q)/(state*(1+u))
    pb=(v+q*q)/(state*(1+v))
    den=state*(1+u[:,None])*(1+v)
    joint=abs(q+A[:,None]*B)**2/den
    diagonal=(q*q+u[:,None]*v)/den
    return pa,pb,joint,diagonal


def vector(eta,pa,pb,joint):
    s=1-eta
    a=np.column_stack((eta*pa,np.full_like(pa,s)))
    rows=[np.r_[1,a.ravel()]]
    for y in range(len(pb)):
        yz=np.column_stack((eta*eta*joint[:,y],np.full_like(pa,eta*s*pb[y])))
        ym=np.column_stack((eta*s*pa,np.full_like(pa,s*s)))
        rows.extend([np.r_[eta*pb[y],yz.ravel()],np.r_[s,ym.ravel()]])
    return np.concatenate(rows)


def local_test(q,A,B,eta,diagnostic=False,time_limit=85):
    m,n=len(A),len(B)
    pa,pb,j,diag=probabilities(q,A,B)
    eq,ub=local_form(m,n)
    target=vector(eta,pa,pb,j)
    sep=vector(eta,pa,pb,diag)
    # Relative row scaling keeps the small heralding probabilities visible.
    scale=1/np.maximum(np.maximum(abs(target),abs(sep)),1.e-7)
    scaled=eq.multiply(scale[:,None]).tocsr()
    opts={"primal_feasibility_tolerance":1.e-9,"dual_feasibility_tolerance":1.e-9,
          "time_limit":time_limit}
    if not diagnostic:
        res=linprog(np.zeros(eq.shape[1]),A_ub=ub,b_ub=np.zeros(ub.shape[0]),
                    A_eq=scaled,b_eq=target*scale,bounds=(0,None),method="highs",options=opts)
        if res.success:
            err=float(np.max(np.abs((eq@res.x-target)*scale)))
            uerr=float(max(0.,np.max(ub@res.x),-np.min(res.x)))
            return {"locality":"feasible_numerical","max_scaled_eq_error":err,"ineq_error":uerr}
        if res.status != 2:
            return {"locality":"undetermined","status":res.status,"message":res.message}
    # Maximize quantum coherence from the separable Schmidt-diagonal anchor.
    # A value strictly below one yields a separating functional from the dual.
    direction=target-sep
    augmented=sparse.hstack((scaled,sparse.csr_matrix((-direction*scale)[:,None])),format="csr")
    ub2=sparse.hstack((ub,sparse.csr_matrix((ub.shape[0],1))),format="csr")
    c=np.r_[np.zeros(eq.shape[1]),-1.]
    res=linprog(c,A_ub=ub2,b_ub=np.zeros(ub.shape[0]),A_eq=augmented,b_eq=scale*sep,
                bounds=(0,None),method="highs",options=opts)
    if not res.success:
        return {"locality":"undetermined","status":res.status,"message":res.message}
    visibility=float(res.x[-1])
    if visibility >= 1-2e-8:
        return {"locality":"boundary_or_feasible_numerical","coherence_limit":visibility}
    dual=res.eqlin.marginals*scale
    return {"locality":"candidate","coherence_limit":visibility,"dual":dual.tolist()}


def geometry(q,n,seed,kind):
    rng=np.random.default_rng(seed)
    if kind=="eberhard":
        return np.array([0.,q**.5]),np.array([0.,-q**.5])
    count=(n-2)//2
    def macro():
        if kind=="polygon":
            phase=rng.uniform(0,2*np.pi)
            return np.exp(1j*(phase+2*np.pi*np.arange(count)/count))
        phase=rng.uniform(0,2*np.pi,count)
        if kind=="real":
            phase=rng.integers(0,2,count)*np.pi
        return np.exp(rng.uniform(-.8,.8,count)+1j*phase)
    x=macro()
    y=macro()
    if kind=="polygon":
        y=x.conj()*np.exp(1j*np.pi/count)
    mid=q**.5*np.exp(1j*rng.random()*2*np.pi)
    A=[0,mid,*list(q*y.conj()),*list(x)]
    B=[0,-q/mid,*list(q*x.conj()),*list(y)]
    if n%2:
        # One additional microscopic or intermediate direction on each arm.
        A.append(q**rng.uniform(.55,1.45)*np.exp(2j*np.pi*rng.random()))
        B.append(q**rng.uniform(.55,1.45)*np.exp(2j*np.pi*rng.random()))
    return np.array(A),np.array(B)


def run(n,quick=False,seed_base=8300):
    path=Path(__file__).resolve().parent/f"search-{n}-{seed_base}.jsonl"
    qs=[.035,.11] if quick else [.008,.025,.065,.15]
    if n==2: qs=[.025]
    with path.open("w") as out:
        for j,q in enumerate(qs):
            for k,kind in enumerate(["eberhard"] if n==2 else ["polygon","matched","real"]):
                seed=seed_base+11*j+k
                A,B=geometry(q,n,seed,kind)
                for eta in ([.66,.685] if n==2 else [.66]):
                    tic=time.monotonic()
                    result=local_test(q,A,B,eta,time_limit=100 if n<=6 else 200)
                    row={"m":n,"n":n,"q":q,"eta":eta,"kind":kind,"seed":seed,
                         "seconds":round(time.monotonic()-tic,2),**result}
                    out.write(json.dumps(row)+"\n")
                    out.flush()
                    print(n,q,kind,eta,result["locality"],row["seconds"],flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("settings",type=int)
    parser.add_argument("--quick",action="store_true")
    parser.add_argument("--seed",type=int,default=8300)
    args=parser.parse_args()
    run(args.settings,args.quick,args.seed)
