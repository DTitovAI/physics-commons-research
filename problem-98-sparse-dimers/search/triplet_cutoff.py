"""Bounds on the actual Hamiltonian compressed to at most K triplet dimers.

The certificate compares successive occupation sectors with a square
completion for each directed planar bond. Cluster graph colors distinguish
horizontal and vertical exchange. Disconnected components are combined by
an integer partition recursion.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import floor, lcm
import argparse
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh


G, H = F(63,100), F(9,100)
STEPS = ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))


def normalized(shape):
    low=tuple(map(min,zip(*shape)))
    return tuple(sorted((x-low[0],y-low[1],z-low[2]) for x,y,z in shape))


def geometric_key(shape):
    copies=[]
    for swap in (False,True):
        for i,j,k in product((-1,1),repeat=3):
            points=[(i*(y if swap else x),j*(x if swap else y),k*z) for x,y,z in shape]
            copies.append(normalized(points))
    return min(copies)


def colored_graph(shape):
    n=len(shape)
    graph=[[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            delta=[abs(a-b) for a,b in zip(shape[i],shape[j])]
            if sum(delta)==1:
                graph[i][j]=graph[j][i]=2 if delta[2] else 1
    # Color refinement followed by exhaustive permutations within equal cells.
    colors=[0]*n
    while True:
        keys=[(colors[i],tuple(sorted((e,colors[j]) for j,e in enumerate(row) if e)))
              for i,row in enumerate(graph)]
        order={key:k for k,key in enumerate(sorted(set(keys)))}
        refined=[order[k] for k in keys]
        if refined==colors:
            break
        colors=refined
    cells=[[i for i,c in enumerate(colors) if c==t] for t in sorted(set(colors))]
    best=None
    for parts in product(*(permutations(group) for group in cells)):
        perm=sum(parts,())
        encoding=tuple(graph[perm[i]][perm[j]] for i in range(n) for j in range(i))
        if best is None or encoding<best:
            best=encoding
    return best


def graph_families(maximum):
    shapes={((0,0,0),)}
    families={1:{()}}
    for n in range(2,maximum+1):
        bigger=set()
        for s in shapes:
            sites=set(s)
            for x,y,z in s:
                for dx,dy,dz in STEPS:
                    p=(x+dx,y+dy,z+dz)
                    if p not in sites:
                        bigger.add(normalized(s+(p,)))
        shapes={geometric_key(s) for s in bigger}
        families[n]={colored_graph(s) for s in shapes}
    return families


@lru_cache(maxsize=None)
def spin_pair_terms(n):
    states=[s for s in product((-1,0,1),repeat=n) if sum(s)==0]
    index={s:i for i,s in enumerate(states)}
    size=len(states)
    out=[]
    for i in range(n):
        for j in range(i):
            bond=np.zeros((size,size),dtype=np.int16)
            twice_antisymmetric=np.eye(size,dtype=np.int16)
            for col,s in enumerate(states):
                bond[col,col]=s[i]*s[j]
                dest=list(s)
                dest[i],dest[j]=s[j],s[i]
                twice_antisymmetric[index[tuple(dest)],col]-=1
                for delta in (-1,1):
                    if abs(s[i]+delta)<=1 and abs(s[j]-delta)<=1:
                        dest=list(s)
                        dest[i]+=delta
                        dest[j]-=delta
                        bond[index[tuple(dest)],col]+=1
            out.append((bond,twice_antisymmetric))
    return out


@lru_cache(maxsize=400)
def graph_hamiltonian(n,key):
    dim=len([s for s in product((-1,0,1),repeat=n) if sum(s)==0])
    p=np.zeros((dim,dim),dtype=np.int16)
    v=np.zeros_like(p)
    anti=np.zeros_like(p)
    for color,(bond,twice) in zip(key,spin_pair_terms(n)):
        if color==1:
            p+=bond
            anti+=twice
        elif color==2:
            v+=bond
    return p,v,anti


def eig_min(a):
    if len(a)<85:
        return float(eigh(a,eigvals_only=True,subset_by_index=[0,0])[0])
    v0=np.random.default_rng(913).standard_normal(len(a))
    return float(eigsh(csr_matrix(a),k=1,which='SA',return_eigenvectors=False,v0=v0,tol=1e-11)[0])


def component_bounds(n,families,w):
    # Return conservative trial lower bounds at a thousandth grid for each
    # component. Distinct geometry with the same size and edge count only
    # needs its least value. Exact rechecking is a separate operation.
    costs={}
    for k in range(1,n+1):
        for graph in sorted(families[k]):
            p,v,s=graph_hamiltonian(k,graph)
            a=float(G/2)*p+float(H)*v-float(w/2)*s
            estimate=F(floor(eig_min(a)*1000+1e-7)-1,1000) if k>1 else F(0)
            signature=(k,graph.count(1))
            costs[signature]=min(estimate,costs.get(signature,estimate))
    return costs


def all_configurations(n,costs):
    best=[{} for _ in range(n+1)]
    best[0][0]=F(0)
    for m in range(1,n+1):
        for (k,edges),c in costs.items():
            if k<=m:
                for e,value in best[m-k].items():
                    key=e+edges
                    val=c+value
                    best[m][key]=min(best[m].get(key,val),val)
    return best[n]


def search(maximum):
    families=graph_families(maximum)
    print('colored connected graphs',[(k,len(v)) for k,v in families.items()],flush=True)
    prev=F(1)
    for n in range(1,maximum+1):
        w=G**2/(2*prev)
        costs=component_bounds(n,families,w)
        config=all_configurations(n,costs)
        bound,edge=min(((n+value)/(2*n-e),e) for e,value in config.items())
        gap=min(n+v for v in config.values())
        print(n,'min terminal energy',float(gap),'max lambda',float(bound),
              'critical in-plane edges',edge,flush=True)
        if bound<=0:
            break
        prev=F(floor(bound*1000)-1,1000)
        print('chosen',prev,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('maximum',type=int,default=6,nargs='?')
    search(p.parse_args().maximum)
