from itertools import combinations_with_replacement as cwr,permutations,product
from math import prod
import numpy as np
from scipy.optimize import linprog
shells=list(cwr(range(7),3))
orbs=[set((i*l,j*m,k*n) for i,j,k in permutations(s) for l,m,n in product([-1,1],repeat=3)) for s in shells]
cost=np.array(list(map(len,orbs)))
mom=[(0,0,0),(2,0,0),(4,0,0),(2,2,0),(6,0,0),(4,2,0),(2,2,2),(8,0,0),(6,2,0),(4,4,0),(4,2,2)]
A=np.array([[sum(i**l*j**m*k**n for i,j,k in oo) for oo in orbs] for l,m,n in mom],dtype=np.int64)
B=A/cost
mu=np.array([prod(prod(range(1,k,2)) for k in u) for u in mom])
D=np.array(list(map(sum,mom)))//2
def G(T):return mu*T**D
import gzip, json, time
from pathlib import Path
from scipy.sparse import csr_matrix
from functools import lru_cache
SCALE=10**20
def fixed(v):return [round(float(x)*SCALE) for x in v]
@lru_cache(None)
def caps(t):
    m=G(t/1000.)
    raw=B/m[:,None]
    C=raw.max(axis=0)
    work=raw/C
    u=[];vec=[]
    for j,e in enumerate(np.eye(84)):
        r=linprog(-e,A_eq=work,b_eq=np.ones(11),options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        assert r.success
        u.append(-r.fun)
        v=fixed(-r.eqlin.marginals/m)
        # Constant shift repairs any rounding at zeroes.
        v[0]+=max(0,max((-sum(int(a)*x for a,x in zip(col,v)))//int(k)+1 for col,k in zip(A.T,cost)))
        vec.append(v)
    return work*np.array(u),vec

LOW=[0,0,0,0,0,-12,12,0,1,2,-3]
HIGH=[0,13932808704,-4741025184,2746848384,338644656,-63390880,-794999240,-6047226,6759501,-17949785,54109790]
bad=set(map(int,np.where(np.min(np.array([LOW,HIGH])@A,axis=0)<0)[0]))
def build(ts,path):
    if path.exists():return
    start=time.time()
    n=len(ts)
    e=np.zeros((11*n,84*(1+n)))
    ineq=np.zeros((84*n,84*(1+n)))
    for i,t in enumerate(ts):
        e[i*11:i*11+11,84*(i+1):84*(i+2)]=caps(t)[0]
        ineq[i*84:i*84+84,:84]=-np.eye(84)
        ineq[i*84:i*84+84,84*(i+1):84*(i+2)]=np.eye(84)
    from scipy.optimize._highspy._core import _Highs,HighsModelStatus
    model=_Highs()
    model.setOptionValue('output_flag',False)
    for price in np.r_[cost,np.zeros(84*n)]:
        model.addCol(float(price),0.,1.,0,[],[])
    mat=csr_matrix(np.vstack((e,ineq)))
    lo=np.r_[np.ones(len(e)),np.full(len(ineq),-float('inf'))]
    hi=np.r_[np.ones(len(e)),np.zeros(len(ineq))]
    model.addRows(len(lo),lo,hi,mat.nnz,mat.indptr,mat.indices,mat.data)
    leaves=[]
    exceptions=[]
    def branch(yes,no,base):
        if base>150:return None
        if not any(j in yes or (j not in no and base+cost[j]<=150) for j in bad):
            return "endpoints"
        model.run()
        if model.getModelStatus()!=HighsModelStatus.kOptimal:
            model.clearSolver()
            model.run()
        assert model.getModelStatus()==HighsModelStatus.kOptimal
        fun=model.getObjectiveValue()
        result=model.getSolution()
        if not yes+no:print('start',ts,base+fun,flush=True)
        if base+fun>150.0001:
            dual=np.array(result.row_dual[:len(e)]).reshape(n,11)
            rows=[fixed(y/G(t/1000)) for t,y in zip(ts,dual)]
            leaves.append(rows)
            if len(leaves)%1500==0:print(ts[0],len(leaves),'leaves',round(time.time()-start,2),flush=True)
            return -len(leaves)
        z=np.array(result.col_value[:84])
        z[no+yes]=0.
        j=int(np.argmax(z*(1-z)*cost**.25))
        if z[j]<.00001 or z[j]>.99999:
            extra=[int(i) for i in np.flatnonzero(z>.9)]
            if extra: j=max(extra,key=lambda j: (cost[j],j in bad))
            elif any(j not in no and j not in yes and base+cost[j]<=150 for j in range(84)):
                j=next(j for j in range(84) if j not in no and j not in yes and base+cost[j]<=150)
            else:
                print('candidate',ts[0],base,sorted(yes),flush=True)
                exceptions.append(sorted(yes))
                return "candidate"
        basis=model.getBasis()
        model.changeColCost(j,10000.)
        left=branch(yes,no+[j],base)
        model.changeColCost(j,0.)
        model.setBasis(basis)
        right=branch(yes+[j],no,base+int(cost[j]))
        model.changeColCost(j,float(cost[j]))
        return [j,left,right]
    tree=branch([],[],0)
    obj=dict(candidates=exceptions,ts=ts,tree=tree,leaves=leaves,caps=[caps(t)[1] for t in ts])
    path.write_bytes(gzip.compress(json.dumps(obj,separators=(',',':')).encode(),mtime=0))
    print('done',ts,len(leaves),round(time.time()-start,2),flush=True)
def make(endpoints,target):
    for l,r in zip(endpoints,endpoints[1:]):
        h=l*target//1000
        ts=sorted(set([r,h]+[k for k in [850,1050,1320,1710,2170,2740,3430,3900] if k>r+65 and k<h-90]))
        build(ts,Path('box%d-%d.json.gz'%(r,h)))
edges=[697,745,805,870,935,968,990,1005,1020,1040,1075,1105,1124]
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        i=int(sys.argv[1])
        make(edges[i:i+2],3859)
    else:make(edges,3859)
