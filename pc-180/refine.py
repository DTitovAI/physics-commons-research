"""Search a neighborhood of a known connected geometry using a rooted flow."""
import argparse,json,numpy as np
from pathlib import Path
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csr_matrix
from compact_geometry import construct,components
from bridge import patch_fibres


def solve(source,out,sign,radius,seconds,rootindex,avoid_fibres,cap=None):
    groups,graph,M,target=construct()
    cls={t:i for i,g in enumerate(groups) for t in g}
    seed=json.loads((source/'submission/chambers.json').read_text())['chambers']
    orders=[tuple(r[1:] if r[0]==1 else r[-2::-1]) for r in seed]
    initial={cls[t] for t in orders}
    active=initial.copy()
    for _ in range(radius):
        active|=set.union(*(graph[k] for k in active))
    vv=sorted(active);ix={k:i for i,k in enumerate(vv)};n=len(vv)
    edges=[(ix[k],ix[h]) for k in vv for h in graph[k]&active if k<h]
    K=len(edges);cap=cap or len(seed)
    scores=sorted(initial,key=lambda k:(-len(graph[k]&initial),-len(graph[k]),k))
    root=ix[scores[rootindex%len(scores)]]
    rows=[];low=[];high=[]
    def row(d,l,h):
        rows.append(d);low.append(l);high.append(h)
    for j in range(120):
        row({ix[k]:int(M[j,k]) for k in vv if M[j,k]},sign*target[j],sign*target[j])
    row({root:1},1,1)
    frows=[{} for _ in vv]
    for k,(i,j) in enumerate(edges):
        h=n+k
        for z in (i,j):
            row({h:1,z:-cap},-np.inf,0)
            row({h:-1,z:-cap},-np.inf,0)
        frows[i][h]=-1;frows[j][h]=1
    for k in range(n):
        if k!=root:
            frows[k][k]=-1;row(frows[k],0,0)
    if avoid_fibres:
        for p in patch_fibres(groups):
            if p<=active:row({ix[k]:1 for k in p},-np.inf,len(p)-1)
    row({i:len(groups[k]) for i,k in enumerate(vv)},-np.inf,cap)
    rr=[];cc=[];val=[]
    for i,d in enumerate(rows):
        for j,w in d.items():rr.append(i);cc.append(j);val.append(w)
    A=csr_matrix((val,(rr,cc)),shape=(len(rows),n+K))
    obj=np.r_[[len(groups[k]) for k in vv],np.zeros(K)]
    sol=milp(obj,integrality=np.r_[np.ones(n),np.zeros(K)],
             bounds=Bounds(np.r_[np.zeros(n),np.full(K,-cap)],np.r_[np.ones(n),np.full(K,cap)]),
             constraints=LinearConstraint(A,np.array(low),np.array(high)),
             options={'mip_rel_gap':0,'time_limit':seconds})
    print('variables',n,'directed flow pairs',K,'root class',vv[root],'status',sol.message,flush=True)
    if sol.x is None:return
    selected={vv[k] for k,a in enumerate(sol.x[:n]) if a>.5}
    assert len(components(selected,graph))==1
    assert np.array_equal(np.sum(M[:,sorted(selected)],axis=1),sign*target)
    out.mkdir(exist_ok=True,parents=True)
    rows=[list((1,)+t if sign==-1 else ((1,)+t)[::-1]) for k in sorted(selected) for t in groups[k]]
    (out/'submission').mkdir(exist_ok=True)
    (out/'submission/chambers.json').write_text(json.dumps({'chambers':rows},separators=(',',':'))+'\n')
    complete=sum(p<=selected for p in patch_fibres(groups))
    (out/'patch-certificate.json').write_text(json.dumps(dict(sign=sign,active_classes=sorted(selected),
                      chambers=len(rows),whole_insertion_paths=complete),indent=2)+'\n')
    print('verified patch expansion and graph',len(rows),'whole good insertion paths',complete,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--sign',type=int,required=True);p.add_argument('--radius',type=int,default=1)
    p.add_argument('--seconds',type=int,default=70);p.add_argument('--root-index',type=int,default=0)
    p.add_argument('--cap',type=int)
    p.add_argument('--avoid-fibres',action='store_true');a=p.parse_args()
    solve(a.source,a.out,a.sign,a.radius,a.seconds,a.root_index,a.avoid_fibres,a.cap)
