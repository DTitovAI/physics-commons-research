from satmap import *
from itertools import combinations
def slots(c):
 l,r=face(c);full=255
 for v in range(2):
    L={j for i in l for j in (i,i^full)}
    R={j for i in r for j in (i,i^full)}
    if v:break
    for x,y in combinations(sorted(L),2):
        if not x&y or (x|y)==255 or x&~y not in R or y&~x not in R:continue
        def rest(terms,i,j):
            o=list(terms)
            for u in (i,j):o.remove(u if u<128 else 255-u)
            return o
        yield x,y,rest(l,x,y),rest(r,y&~x,x&~y)
def data(x,y,l,r):
 b=len(l)
 edges=[]
 for i in range(5<<b):
    for j in range(b+(2 if i<4<<b else 0)):
        if i>>j&1==0:edges.append((i,i^(1<<j)))
    if (i>>b) in (1,2):edges.append((i,(4<<b)+(i%(1<<b))))
 A=labels(7,l); B=labels(7,r)
 special=[]
 for i in range(8):
    p=(x>>i&1)+2*(y>>i&1)
    if p==3:fl=0
    if p==1:fl=2
    if p==2:fl=1
    if p==0:fl=4
    rx=(fl if fl<4 else 0)
    special.append((A[i]+(fl<<b),B[i]+(rx<<(b+1))))
 return edges,special
def search(x,y,l,r,more):
 b=len(l);q=len(r)+2
 M=5<<b
 edges,special=data(x,y,l,r)
 for d in more:
    a,v=special[d]
    special.append((a%(1<<b)+(3<<b),v%(2<<b)+(6<<b)))
 with Solver(name='cadical195') as s:
    for a,v in special:
        for j in range(q):s.add_clause([(q*a+j+1)*(1 if v>>j&1 else -1)])
    for w,(i,z) in enumerate(edges):
        for j in range(q):
            u=i*q+j+1;v=z*q+j+1
            h=(q-1).bit_length()
            for k in range(h):
                t=(M*q+1+w*h+k)*(1 if j>>k&1 else -1)
                s.add_clause([u,-v,t]);s.add_clause([-u,v,t])
    if not s.solve():return
    ys=s.get_model()
    f=[sum((ys[i*q+j]>0)<<j for j in range(q)) for i in range(M)]
    assert all((f[u]^f[v]).bit_count()<=1 for u,v in edges)
    return f
def experiments():
 found=[]
 for index,(_,c,*_) in enumerate(json.load(open('work/win.json')),1):
    print(index)
    for x,y,l,r in slots(dict(c)):
        dif=[i for i in range(8) if (x^y)>>i&1]
        for k in range(0,2):
            for more in combinations(dif,k):
                f=search(x,y,l,r,more)
                if f:
                    print('pass',index,x,y,(x&y).bit_count(),more,flush=True)
                    found.append([index,x,y,l,r,more,f])
                elif not k:break
            if k==0 and not f:break
 Path('work/ext.json').write_text(json.dumps(found))
if __name__=='__main__':experiments()
