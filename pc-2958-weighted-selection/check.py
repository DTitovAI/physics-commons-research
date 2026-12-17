"""Small-torus exhaustive strip and anchor tests. No asymptotic inference."""
from itertools import product

vertices=set(range(16))
east={v:4*(v//4)+(v+1)%4 for v in vertices}
adj={v:{east[v],east[east[east[v]]],(v+4)%16,(v-4)%16} for v in vertices}
U={v for v in vertices if (v//4+v)%2==0}
V=vertices-U

def grow(front,allowed):
    seen=set(front)
    todo=list(front)
    for v in todo:
        for w in adj[v]:
            if w in allowed and w not in seen:
                seen.add(w)
                todo.append(w)
    return seen

def legal(h):
    return all(abs(h[v]-h[w])==1 for v in U for w in adj[v])

def components(h,B):
    A=grow(B,{v for v in vertices if h[v]<=0})
    rem=vertices-A
    C=set()
    while rem:
        c=grow({min(rem)},rem)
        rem-=c
        C.add(frozenset(c))
    return C

def fields(b,B):
    us=sorted(U-B)
    vs=sorted(V)
    for vals in product([z for z in range(1-b,b+1) if z%2==0],repeat=len(us)):
        x=dict.fromkeys(B,0)
        x.update(zip(us,vals))
        space=[[s for s in range(1-b,b+1) if all(abs(x[u]-s)==1 for u in adj[v])] for v in vs]
        for signs in product(*space):
            x.update(zip(vs,signs))
            yield tuple(x[i] for i in range(16))

def run(b,B):
    words=expand=outputs=outside=0
    for h in fields(b,B):
        words+=1
        C=components(h,B)
        for c in C:
            expand+=1
            assert all(adj[v]<=c for v in c&U)
            g=tuple(2-h[v] if v in c else h[v] for v in range(16))
            assert legal(g) and components(g,B)==C
            assert all(2-g[v]==h[v] for v in c)
            outside+=int(min(g)<1-b or max(g)>b)
            free=sorted(v for v in c if east[v] not in c)
            for signs in product((-1,1),repeat=len(free)):
                z=list(g)
                for v in c:z[v]=g[east[v]]-1
                for v,t in zip(free,signs):z[v]=t
                assert legal(z) and min(z)>=1-b and max(z)<=b
                assert C-{c} <= components(z,B)
                outputs+=1
                # Every extra negative component flip is wall-safe.
                flip=grow([v for v in c if z[v]<0 and adj[v]-c],
                          {v for v in c if z[v]<0})
                r=[-t if i in flip else t for i,t in enumerate(z)]
                assert legal(r) and min(r)>=1-b and max(r)<=b
                assert C-{c} <= components(r,B)
    print('strip',1-b,b,'pins',sorted(B),'fields',words,'components',expand,
          'outside at reflection',outside,'shift outputs',outputs)

if __name__=='__main__':
    for b in (2,3,4):
        for B in ({0},{0,2,8,10}):run(b,B)
