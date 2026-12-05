"""Redistribute six-site square-completion allowances across extensions."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import floor
import json
import numpy as np
from components import G, STEPS, directed_graph, geometric_key, normalized
from components import families, graph_energy, parent_key, pieces, unpack


def parent_budgets(n,alpha):
    shapes={((0,0,0),)}
    for _ in range(n-1):
        larger={normalized(shape+((x+dx,y+dy,z+dz),)) for shape in shapes
                for x,y,z in shape for dx,dy,dz in STEPS if (x+dx,y+dy,z+dz) not in shape}
        shapes={geometric_key(s) for s in larger}
    result=defaultdict(set)
    for shape in shapes:
        sites=set(shape)
        for parity in (0,1):
            key=directed_graph(shape,parity)
            demands=defaultdict(F)
            for x,y,z in shape:
                axis=(x+y+z+parity)%2
                for side in (-1,1):
                    j=(x+(side if axis==0 else 0),y+(side if axis==1 else 0),z)
                    if j in sites:
                        continue
                    a,b,c=j
                    other=sum((a+dx,b+dy,c) in sites for dx,dy,_ in STEPS[:4])-1
                    dest=directed_graph(shape+(j,),parity)
                    demands[dest]+=1+alpha*other
            result[key].add(tuple(sorted(demands.items())))
    return result


def rates_from_data(data):
    return {tuple(k):F(v) for k,v in data['weights']}


def weighted_parts(n,key,rates,alpha,boost,top):
    parts,out=pieces(n,key,rates,alpha)
    if n!=top or key not in boost:
        return parts
    graph=unpack(n,key)
    ordered=[(i,j) for i in range(n) for j in range(i)]
    modified=[]
    for idx,c,s in parts:
        if s:
            i,j=ordered[idx]
            source,target=(i,j) if graph[i][j]==1 else (j,i)
            small,*_=parent_key(n,key,source,target)
            if len(small)==(n-1)*(n-2)//2:
                s/=boost[key]
        modified.append((idx,c,s))
    return modified


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('data')
    parser.add_argument('out')
    args=parser.parse_args()
    data=json.load(open(args.data))
    alpha=F(data['alpha'])
    gap=F(data['gap'])
    top=data['largest']
    rates=rates_from_data(data)
    topkeys=sorted(k for k in rates if len(k)==top*(top-1)//2)
    budgets=parent_budgets(top-1,alpha)
    capacity={k:graph_energy(top-1,pieces(top-1,k,rates,alpha)[0])-float(gap)-1e-7 for k in budgets}
    boosts={}
    previous={}
    last_errors={}
    for step in range(60):
        oldrates=rates.copy()
        changed=set()
        for parent,conditions in budgets.items():
            demand=max(sum(x*boosts.get(k,F(1)) for k,x in condition) for condition in conditions)
            rates[parent]=F(floor(capacity[parent]/float(demand)*10000),10000)
            if rates[parent]!=oldrates[parent]:
                changed.update(k for row in conditions for k,x in row)
        bad={}
        for k in topkeys:
            if step==0 or k in changed or k in last_errors:
                previous[k]=graph_energy(top,weighted_parts(top,k,rates,alpha,boosts,top))
            if previous[k]<float(gap)+0.002:
                bad[k]=previous[k]
        print('round',step,'bad',len(bad),'min',min(previous.values()),'tuned',len(boosts),flush=True)
        if not bad:
            for k in topkeys:
                rates[k]=F(0)
            data['weights']=[[list(k),str(v)] for k,v in rates.items() if len(k)<top*(top-1)//2]
            data['top_boosts']=[[list(k),str(v)] for k,v in sorted(boosts.items())]
            data['terminal_residual_float']=min(previous.values())
            with open(args.out,'w') as f:
                json.dump(data,f,separators=(',',':'))
                f.write('\n')
            break
        last_errors=bad
        for k,e in bad.items():
            current=float(boosts.get(k,F(1)))
            factor=1.02+min(.8,max(0.,(float(gap)-e)/4))
            boosts[k]=F(round(1000*current*factor),1000)
    else:
        print('No feasible weights found in this search.')


if __name__=='__main__':
    main()
