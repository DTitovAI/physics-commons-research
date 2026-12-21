"""Exact small-ring tests for PC-3778. Only Python's standard library is needed."""
from fractions import Fraction as Q
from itertools import product, combinations
from functools import lru_cache
from collections import defaultdict

@lru_cache(None)
def words(d,r):
    return list(product(range(d),repeat=r))

@lru_cache(None)
def cnt(w,d):
    return tuple(w.count(j) for j in range(d))

def diff(u,v):
    return tuple(x-y for x,y in zip(u,v))

def le(u,v):
    return all(x<=y for x,y in zip(u,v))

def add(row,j,a=1):
    z=row.get(j,0)+a
    if z:
        row[j]=z
    else:
        row.pop(j,None)

def projected(rows):
    # Negative indices are auxiliary variables. Eliminate them first.
    piv={}
    for v in rows:
        v=dict(v)
        while v:
            t=min(v)
            a=v[t]
            if t not in piv:
                piv[t]={j:Q(s,a) for j,s in v.items()}
                break
            for j,s in piv[t].items():
                add(v,j,-a*s)
    return [piv[t] for t in piv if t>=0]

def direct(d,N,r,k,K,b,x):
    # Solve R=sum B using every full-system matrix entry and every allowed
    # row sum of each B. No telescoping assumption or short-graph equations.
    aux={}
    rows=defaultdict(dict)
    sums=defaultdict(dict)
    def embed(i,u,v,j,sign):
        for outside in words(d,N-len(u)):
            a=u+outside
            c=v+outside
            key=(a[-i:]+a[:-i],c[-i:]+c[:-i])
            add(rows[key],j,sign)
    for (i,u,v),j in x.items():
        embed(i,u,v,j,1)
    for i,u,v in product(range(N),words(d,k),words(d,k)):
        if diff(cnt(u,d),cnt(v,d))!=b:
            continue
        j=-(1+len(aux))
        aux[i,u,v]=j
        embed(i,u,v,j,-1)
        if any(le(cnt(v,d),m) for m in K):
            add(sums[i,u,cnt(v,d)],j)
    return projected(list(rows.values())+list(sums.values()))

def graph(d,N,r,k,K,b,x):
    aux={}
    rows=[]
    M=[tuple(a+t for a,t in zip(m,b)) for m in K]
    M=[u for u in M if min(u)>=0]
    for m,i,p in product(M,range(N),words(d,r-1)):
        c=cnt(p,d)
        if not le(c,m):
            continue
        j=aux[m,i,p]=-(len(aux)+1)
        if any(c[t]<b[t] and k<=N-m[t]+b[t] for t in range(d)):
            rows.append({j:1})
        for n in M:
            if (n,i,p) in aux and n!=m and k<=1+sum(map(min,n,m)):
                rows.append({j:1,aux[n,i,p]:-1})
    for m,i,u in product(M,range(N),words(d,r)):
        if le(cnt(u,d),m):
            row={}
            add(row,aux[m,i,u[:-1]],1)
            add(row,aux[m,(i+1)%N,u[1:]],-1)
            for v in words(d,r):
                if (i,u,v) in x:
                    add(row,x[i,u,v],-1)
            rows.append(row)
    return projected(rows)

def compare(d,N,r,k,K):
    grouped=defaultdict(dict)
    for i,u,v in product(range(N),words(d,r),words(d,r)):
        x=grouped[diff(cnt(u,d),cnt(v,d))]
        x[i,u,v]=len(x)
    total=0
    for b,x in grouped.items():
        A=direct(d,N,r,k,K,b,x)
        B=graph(d,N,r,k,K,b,x)
        assert len(A)==len(B)==len(projected(A+B)),(d,N,r,k,K,b,len(A),len(B))
        total+=len(A)
    print("d,N,r,k",d,N,r,k,"K",K,"charge spaces",len(grouped),"total codimension",total)
    return len(grouped)

def separation(q):
    N=3*(q+2)
    K=[(N-q,q,0),(0,N-q,q),(q,0,N-q)]
    x={(i,w,w):i*9+3*w[0]+w[1] for i in range(N) for w in words(3,2)}
    score=lambda a,b:(0,1,-1)[(b-a)%3]
    vals={j:score(*u) for (i,u,_),j in x.items()}
    for k in (q+1,q+2):
        H=graph(3,N,2,k,K,(0,0,0),x)
        ok=all(sum(vals[j]*a for j,a in row.items())==0 for row in H)
        assert ok==(k==q+2)
    # Integer chain identity for triangles.
    edges={}
    def edge(i,j,c):
        add(edges,(min(i,j),max(i,j)),c if i<j else -c)
    for i in range(1,N-1):
        edge(0,i,1)
        edge(i,i+1,1)
        edge(i+1,0,1)
    for i in range(N):
        edge(i,(i+1)%N,-1)
    assert not edges
    for u,v,w in words(3,3):
        if len({u,v,w})<=2:
            assert score(u,v)+score(v,w)+score(w,u)==0

def buffer_test():
    # The composition (N-1,1) only allows one rare letter.
    # Two disjoint 11 indicators, with one density outside a three-site buffer.
    # Global size two suffices. Verify cancellation on every eligible product.
    d,N,r,k=2,8,2,2
    def check(b,K,terms):
        M=[tuple(u+v for u,v in zip(m,b)) for m in K]
        B=d*(k-1)+1
        def value(w):
            return sum(f(w[i:i+r]) for i,f in terms)
        tests=0
        for z in words(d,B):
            a=max(range(d),key=z.count)
            assert z.count(a)>=k
            for t in range(r+1):
                for T in combinations(range(B,N),t):
                    y=(1-a,)*t
                    if not any(le(cnt(z+y,d),m) for m in M):
                        continue
                    tests+=1
                    acc=0
                    for j in range(t+1):
                        for J in combinations(T,j):
                            w=z+tuple(1-a if u in J else a for u in range(B,N))
                            acc+=(-1)**(t-j)*value(w)
                    assert acc==0
        return tests
    # Include site-dependent telescoping differences for nonzero charges.
    f=lambda u:int(u==(1,1))
    n=check((0,0),[(7,1)],[(0,f),(5,f)])
    h=lambda u:int(u[0]==1)
    g=lambda u:int(u[1]==1)
    n+=check((-1,1),[(8,0)],[(2,g),(3,lambda u:-h(u)),(5,f)])
    assert n>0
    return n

if __name__=='__main__':
    cases=[(2,4,1,1,[(2,2)]),(2,4,1,2,[(4,0),(1,3)]),
           (2,6,2,2,[(2,4),(5,1)]),(2,6,2,3,[(0,6),(6,0)]),
           (2,6,2,3,[(5,1),(1,5)]),(2,6,2,3,[(6,0),(4,2),(2,4),(0,6)]),
           (3,6,2,2,[(5,1,0),(0,5,1),(1,0,5)]),
           (3,6,1,2,[(3,3,0),(0,3,3)])]
    print("Matching full rational equation spaces",sum(compare(*c) for c in cases))
    for q in (1,2,3,7,16):
        separation(q)
    print("Both sides of the interval threshold and triangle identity checked at q=1,2,3,7,16")
    print("Eligible buffer coefficients checked",buffer_test())
def energy_check(d,r,N):
    basis={u:j for j,u in enumerate(words(d,r))}
    def counts(w,cycle=False):
        v={}
        if cycle:
            w=w+w[:r-1]
        for i in range(len(w)-r+1):
            add(v,basis[w[i:i+r]])
        return v
    def subtract(u,v):
        row=u.copy()
        for j,a in v.items():
            add(row,j,-a)
        return row
    base={}
    all_rows=defaultdict(set)
    for w in product(range(d),repeat=N):
        m=cnt(w,d)
        if max(m)<4*r-3:
            continue
        v=counts(w,True)
        y=base.setdefault(m,v)
        all_rows[m].add(tuple(sorted(subtract(v,y).items())))
    for m,y in base.items():
        a=m.index(max(m))
        z=(a,)*(r-1)
        pure=counts((a,)*N,True)
        defects={b:subtract(counts(z+(b,)+z),counts(z+(a,)+z)) for b in range(d)}
        eq=[]
        for w in words(d,2*r-1):
            b=w[r-1]
            if b!=a and le(cnt(w,d),m):
                eq.append(subtract(subtract(counts(w),counts(w[:r-1]+(a,)+w[r:])),defects[b]))
        short=projected(eq)
        full=projected(dict(row) for row in all_rows[m])
        for b,v in defects.items():
            for j,s in v.items():
                add(pure,j,m[b]*s)
        assert len(full)==len(short)==len(projected(full+short+[subtract(pure,y)]))
    print("Energy constraints and assignments d,r,N",d,r,N,"classes",len(base))

def sharp(d,r):
    N=d*(4*r-3)
    basis={w:i for i,w in enumerate(words(d,r))}
    full=[]
    for a,b in product(range(d),repeat=2):
        w=(a,)*(N-1)+(b,)+(a,)*(r-1)
        row={}
        for i in range(N):
            add(row,basis[w[i:i+r]])
        full.append(row)
    target=d if r==1 else d*(d+1)//2 if r==2 else d*d
    assert len(projected(full))==target

if __name__=='__main__':
    for args in ((2,1,5),(2,2,10),(2,3,18),(3,2,8)):
        energy_check(*args)
    for d,r in product(range(2,6),range(1,5)):
        sharp(d,r)
    print("Energy dimension witnesses checked for d=2..5 and r=1..4")
