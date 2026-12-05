"""Allocate a local square-completion budget across successive component sizes."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import floor
import argparse, json
from components import G,H,graph_key,graph_energy,unpack
from balance import parent_budgets,rates_from_data


@lru_cache(maxsize=None)
def geometry(n,key):
    g=unpack(n,key)
    edges=[]
    for idx,(i,j) in enumerate(( (i,j) for i in range(n) for j in range(i) )):
        if not g[i][j]:
            continue
        if g[i][j]==2:
            edges.append((idx,None,None,0))
            continue
        source,target=(i,j) if g[i][j]==1 else (j,i)
        sub=[source]
        for v in sub:
            sub.extend(u for u,e in enumerate(g[v]) if e and u!=target and u not in sub)
        p=sum(abs(g[target][u])==1 for u in sub)-1
        restrict=lambda ids:graph_key([[g[v][u] for u in ids] for v in ids])
        edges.append((idx,restrict(sub),restrict(sub+[target]),p))
    return edges


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('input')
    parser.add_argument('output')
    parser.add_argument('--target',type=float,default=.15)
    args=parser.parse_args()
    base=json.load(open(args.input))
    alpha=F(base['alpha'])
    delta=F(1,100)
    rates=rates_from_data(base)
    levels={n:[k for k in rates if len(k)==n*(n-1)//2] for n in range(1,8)}
    budgets={n:parent_budgets(n,alpha) for n in (4,5,6)}
    multipliers={}
    by_graph={}
    last_capacity={}
    last_energy={}
    best=-1e10
    for step in range(65):
        for n in range(4,8):
            for k in levels[n]:
                parts=[]
                inputs=[]
                for idx,small,aug,p in geometry(n,k):
                    if small is None:
                        parts.append((idx,H,F(0)))
                    else:
                        allowance=rates[small]*(1+alpha*p)*multipliers.get(aug,F(1))
                        inputs.append(allowance)
                        parts.append((idx,G/2,-G**2/(4*allowance)))
                if last_capacity.get(k)!=inputs:
                    raw=graph_energy(n,parts)
                    last_capacity[k]=inputs
                    last_energy[k]=raw
                else:
                    raw=last_energy[k]
                if n==7:
                    continue
                d=max(sum(x*multipliers.get(dest,F(1)) for dest,x in c) for c in budgets[n][k])
                rates[k]=F(floor(float((raw-float(delta)-1e-8)/d)*10000),10000)
                if rates[k]<=0:
                    print('lost intermediate',step,n,raw,flush=True)
                    return
        bad={k:last_energy[k] for k in levels[7] if last_energy[k]<0.015}
        mn=min(last_energy[k] for k in levels[7])
        print(step,'insufficient',len(bad),'lowest',round(mn,6),'multipliers',len(multipliers),flush=True)
        if mn>best:
            best=mn
        if not bad:
            result=dict(maximum=7,alpha=str(alpha),
                        rates=[[list(k),str(rates[k])] for n in range(1,7) for k in sorted(levels[n])],
                        multipliers=[[list(k),str(v)] for k,v in sorted(multipliers.items()) if v!=1])
            with open(args.output,'w') as f:
                json.dump(result,f,separators=(',',':'));f.write('\n')
            return
        # Invest some of the predecessor budget in six-site shapes with low
        # reserves. A low reserve at level 6 otherwise impairs many children.
        updates={}
        for u,e in bad.items():
            deficit=.02-e
            updates[u]=max(updates.get(u,0),min(.40,max(.005,deficit/5)))
            for _,small,aug,p in geometry(7,u):
                if small is None or len(small)!=15:
                    continue
                avail=float(rates[small])
                if avail<args.target:
                    boost=min(.35,max(.008,(args.target-avail)/args.target*.4))
                    updates[small]=max(updates.get(small,0),boost)
                    for _,lower,aug2,p2 in geometry(6,small):
                        if lower is not None and len(lower)==10 and rates[lower]<F(1,4):
                            updates[lower]=max(updates.get(lower,0),boost*.35)
        for k,change in updates.items():
            new=float(multipliers.get(k,1))*(1+change)
            multipliers[k]=F(round(new*1000),1000)


if __name__=='__main__':
    main()
