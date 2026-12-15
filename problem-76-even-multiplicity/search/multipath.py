from satmap import *
from collections import Counter
def slots(n,c):
 full=(2<<n)-1
 l,r=face(c)
 L={j for i in l for j in (i,i^full)}
 R={j for i in r for j in (i,i^full)}
 for x,y in combinations(sorted(L),2):
    if (x&y).bit_count()!=1 or (x|y)==full or x&~y not in R or y&~x not in R:continue
    for d in range(n+1):
        if (x^y)>>d&1:yield x,y,d
def cores(n,c,ps):
 L,R=face(c)
 full=(2<<n)-1
 for x,y,d in ps:
    for l,a,b in ((L,x,y),(R,y&~x,x&~y)):
        for i in (a,b):
            v=min(i,i^full)
            if v not in l:return
            l.remove(v)
 return L,R
def options(n,c,k=2):
 for ps in combinations(list(slots(n,c)),k):
    if len({i for x,y,d in ps for i in ((x&y).bit_length()-1,d)})<2*k:continue
    cs=cores(n,c,ps)
    if cs:yield (*cs,ps)
def box(n,L,R,ps):
 b=len(L);w=1<<b;k=len(ps)
 M=w*5**k;q=b+1+2*k
 src,dst=labels(n,L),labels(n,R)
 anchors=[]
 for i in range(n+1):
    a=src[i];v=dst[i]
    for j,(x,y,d) in enumerate(ps):
        st=[4,2,1,0][(x>>i&1)+2*(y>>i&1)]
        a+=w*5**j*st
        v+=(st%4)<<(b+1+2*j)
    anchors.append((a,v))
    for j,(x,y,d) in enumerate(ps):
        if i==d:
            anchors.append((a+w*5**j*(3-a//(w*5**j)%5),v | 3<<(b+1+2*j)))
 edges=[]
 for i in range(M):
    for j in range(b):
        if i>>j&1==0:edges.append((i,i^(1<<j)))
    for j in range(k):
        h=w*5**j
        for u,v in [(0,1),(0,2),(1,3),(2,3),(1,4),(2,4)]:
            if i//h%5==u:edges.append((i,i+h*(v-u)))
 with Solver(name='cadical195') as s:
    for a,v in anchors:
        for j in range(q):s.add_clause([(q*a+j+1)*(1 if v>>j&1 else -1)])
    for t,(i,z) in enumerate(edges):
        for j in range(q):
            u=i*q+j+1;v=z*q+j+1
            h=(q-1).bit_length()
            for l in range(h):
                f=(M*q+1+t*h+l)*(1 if j>>l&1 else -1)
                s.add_clause([u,-v,f]);s.add_clause([-u,v,f])
    if not s.solve():return
    ys=s.get_model()
    f=[sum((ys[i*q+j]>0)<<j for j in range(q)) for i in range(M)]
    assert all((f[u]^f[v]).bit_count()<=1 for u,v in edges)
    assert all(f[i]==v for i,v in anchors)
    return f
def seeds(n):
 if n==6:return [family(6)]
 key='trial' if n==8 else 'win'
 return [dict(row[3 if n==8 else 1]) for row in json.load(open('work/'+key+'.json'))]
