"""Square completion for individual connected triplet components."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import floor, lcm
import argparse
import numpy as np
from triplet_cutoff import STEPS, G, H, normalized, geometric_key, spin_pair_terms, eig_min


def graph_key(graph):
    n=len(graph)
    colors=[0]*n
    while True:
        keys=[(colors[i],tuple(sorted((e,colors[j]) for j,e in enumerate(row) if e)))
              for i,row in enumerate(graph)]
        order={key:k for k,key in enumerate(sorted(set(keys)))}
        new=[order[k] for k in keys]
        if new==colors:
            break
        colors=new
    cells=[[i for i,c in enumerate(colors) if c==t] for t in sorted(set(colors))]
    return min(tuple(graph[v[i]][v[j]] for i in range(n) for j in range(i))
               for parts in product(*(permutations(group) for group in cells))
               for v in [sum(parts,())])


def directed_graph(shape,parity):
    n=len(shape)
    graph=[[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            dx,dy,dz=[abs(a-b) for a,b in zip(shape[i],shape[j])]
            if dx+dy+dz!=1:
                continue
            if dz:
                graph[i][j]=graph[j][i]=2
            else:
                x_source=(sum(shape[i])+parity)%2==0
                graph[i][j]=1 if bool(dx)==x_source else -1
                graph[j][i]=-graph[i][j]
    return graph_key(graph)


def openings(shape,parity):
    sites=set(shape)
    extra_p=extra_v=children=cp=cv=0
    for x,y,z in sites:
        axis=(x+y+z+parity)%2
        existing=sum((x+(s if axis==0 else 0),y+(s if axis==1 else 0),z) in sites
                     for s in (-1,1))
        for side in (-1,1):
            a=x+(side if axis==0 else 0)
            b=y+(side if axis==1 else 0)
            if (a,b,z) in sites:
                continue
            p=sum((a+dx,b+dy,z) in sites for dx,dy,_ in STEPS[:4])-1
            v=int((a,b,z+1) in sites)+int((a,b,z-1) in sites)
            extra_p+=p
            extra_v+=v
            children+=existing
            cp+=existing*p
            cv+=existing*v
    return extra_p,extra_v,children,cp,cv


def families():
    shapes={((0,0,0),)}
    yield {():{(0,0,0,0,0)}}
    while True:
        larger=set()
        for shape in shapes:
            for x,y,z in shape:
                for dx,dy,dz in STEPS:
                    site=(x+dx,y+dy,z+dz)
                    if site not in shape:
                        larger.add(normalized(shape+(site,)))
        shapes={geometric_key(s) for s in larger}
        catalog={}
        for shape in shapes:
            for parity in (0,1):
                key=directed_graph(shape,parity)
                catalog.setdefault(key,set()).add(openings(shape,parity))
        yield catalog


def unpack(n,key):
    graph=[[0]*n for _ in range(n)]
    it=iter(key)
    for i in range(n):
        for j in range(i):
            e=next(it)
            graph[i][j]=e
            graph[j][i]=e if e==2 else -e
    return graph


@lru_cache(maxsize=None)
def parent_key(n,key,source,target):
    g=unpack(n,key)
    vertices=[source]
    for i in vertices:
        for j,e in enumerate(g[i]):
            if e and j!=target and j not in vertices:
                vertices.append(j)
    p=sum(abs(g[target][j])==1 for j in vertices)
    v=sum(g[target][j]==2 for j in vertices)
    c=sum(g[source][j]==1 for j in vertices)
    return graph_key([[g[i][j] for j in vertices] for i in vertices]),p-1,v,c


def pieces(n,key,rate,alpha=F(0),beta=F(0),gamma=F(0)):
    pieces=[]
    pcount=0
    g=unpack(n,key)
    for idx,(i,j) in enumerate(( (i,j) for i in range(n) for j in range(i) )):
        color=g[i][j]
        if color==2:
            pieces.append((idx,H,F(0)))
        elif color:
            pcount+=1
            source,target=(i,j) if color==1 else (j,i)
            smaller,p,v,c=parent_key(n,key,source,target)
            allowance=rate[smaller]*(1+alpha*p+beta*v)*(1+gamma*c)
            # The matrix in spin_pair_terms is twice the antisymmetric projector.
            pieces.append((idx,G/2,-G**2/(4*allowance)))
    return pieces,2*n-pcount


def graph_energy(n,parts):
    if n==1:
        return 1.
    bonds=spin_pair_terms(n)
    a=sum(float(j)*bonds[i][0]+float(s)*bonds[i][1] for i,j,s in parts)
    return n+eig_min(a)


def search(maximum,gap,denom=1000,save=None,alpha=F(0),beta=F(0),gamma=F(0)):
    rates={}
    diagnostics=[]
    from pathlib import Path
    import json
    for n,graphs in enumerate(families(),start=1):
        if n>maximum:
            break
        worst=100.
        smallest=100.
        for key in sorted(graphs):
            parts,out=pieces(n,key,rates,alpha,beta,gamma)
            out+=max(alpha*a+beta*b+gamma*c+alpha*gamma*d+beta*gamma*f for a,b,c,d,f in graphs[key])
            e=graph_energy(n,parts)
            # Keep a rational safety margin before exact verification.
            rates[key]=F(floor((e-float(gap)-1e-8)/float(out)*denom),denom)
            smallest=min(smallest,float(rates[key]))
            worst=min(worst,e)
        diagnostics.append((n,len(graphs),worst,smallest))
        print(n,len(graphs),'lowest residual before outgoing costs',worst,
              'smallest per-edge allowance',smallest,flush=True)
        if smallest<=0 or n==maximum:
            break
    if save:
        data={'gap':str(gap),'alpha':str(alpha),'beta':str(beta),'gamma':str(gamma),'largest':n,'diagnostics':diagnostics,
              'weights':[[list(k),str(v)] for k,v in sorted(rates.items(),key=lambda x:(len(x[0]),x[0]))]}
        Path(save).write_text(json.dumps(data,separators=(',',':'))+'\n')
    return diagnostics


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('maximum',type=int,default=7,nargs='?')
    p.add_argument('--gap',type=F,default=F(1,100))
    p.add_argument('--save')
    p.add_argument('--alpha',type=F,default=F(0))
    p.add_argument('--beta',type=F,default=F(0))
    p.add_argument('--gamma',type=F,default=F(0))
    args=p.parse_args()
    search(args.maximum,args.gap,save=args.save,alpha=args.alpha,beta=args.beta,gamma=args.gamma)
