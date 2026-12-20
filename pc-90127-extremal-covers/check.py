"""Exact finite checks, standard library only. Run with assertions enabled."""
from itertools import permutations, product
from math import comb
from functools import lru_cache

assert __debug__

def connected(p,q):
    S={0}
    while True:
        T=S|{p[i] for i in S}|{q[i] for i in S}
        if T==S: return len(S)==len(p)
        S=T

def relabel(p,r):
    out=[0]*len(p)
    for i in range(len(p)): out[r[i]]=r[p[i]]
    return tuple(out)

@lru_cache(None)
def root_poly(p,q,den1,den2):
    # Tree 0-1-2. Chords 0-2, 0-1. Each pair (a,b) means tanh J=a/b.
    n=3*len(p)
    links=[]
    for i in range(len(p)):
        links.extend([(3*i,3*i+1,1,4),(3*i+1,3*i+2,2,5),
                      (3*i,3*p[i]+2,1,den1),(3*i,3*q[i]+1,1,den2)])
    weight=[0]*(n+1)
    for state in range(1<<n):
        w=1
        for u,v,a,b in links:
            w*=b-a if (state>>u ^ state>>v)&1 else b+a
        weight[bin(state).count('1')]+=w
    assert weight==weight[::-1]
    # F divided by cos(t)^n and positive constants, variable z=tan(t)^2.
    coeff=[]
    for j in range(n//2+1):
        c=0
        for k,w in enumerate(weight):
            c+=w*sum((-1)**(j+i)*comb(k,i)*comb(n-k,2*j-i) for i in range(2*j+1))
        coeff.append(c)
    while coeff[-1]==0: coeff.pop()
    assert coeff[0]>0 and len(coeff)>1
    return coeff

def below(poly,a,b):
    # All zeros positive by Lee-Yang. All coefficients of P(a/b - x)
    # positive iff a/b is strictly below the smallest root.
    d=len(poly)-1
    for j in range(d+1):
        c=sum(comb(i,j)*poly[i]*a**(i-j)*b**(d-i) for i in range(j,d+1))
        if (-1)**j*c<=0: return False
    return True

def bracket(poly):
    den=1<<56
    lo,hi=0,den
    while below(poly,hi,den): hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if below(poly,mid,den): lo=mid
        else: hi=mid
    return lo,hi

def check(m,d1,d2):
    perms=list(permutations(range(m)))
    idm=perms[0]
    pairs=[(p,q) for p,q in product(perms,repeat=2) if connected(p,q)]
    reps={min((relabel(p,r),relabel(q,r)) for r in perms) for p,q in pairs}
    single=[]; other=[]
    for p,q in reps:
        dst=single if idm in (p,q) else other
        dst.append(bracket(root_poly(p,q,d1,d2)))
    assert len(single)==2 and other
    best=max(single)
    assert best[0]>max(other)[1]
    assert best[1]<bracket(root_poly((0,),(0,),d1,d2))[0]
    print("denominators", d1,d2,"m",m,"connected",len(pairs),"orbits",len(reps),
          "max single z times 2^56 in",best,"others upper",max(other)[1])
    return best

def sign_checks():
    # Independent enumeration of matchings at integral extremal weights.
    count=0
    for ends in product(range(1,5),repeat=4):
        if sorted(set(ends))!=list(range(1,max(ends)+1)): continue
        for i in range(1,max(ends)+1):
            for j in range(i+1,max(ends)+2):
                edges=[(0,v) for v in ends]+[(i,j)]
                for weights in product((1,9),repeat=5):
                    W=sum(weights[:4]); R=sum(x for x,v in zip(weights,ends) if v in (i,j))
                    x=50*W+1
                    # Multiply the bracket polynomial by 50^2.
                    actual=x*x-50*x*sum(weights)
                    for u,v in product(range(5),repeat=2):
                        if u<v and set(edges[u]).isdisjoint(edges[v]):
                            actual+=2500*weights[u]*weights[v]
                    assert actual==(x-50*W)*(x-50*weights[-1])-2500*weights[-1]*R<0
                    count+=1
    print("star plus one matching checks",count)

if __name__=="__main__":
    sign_checks()
    for pair in [(800,800),(1000,1000000),(1000000,1000)]:
        bounds=[check(m,*pair) for m in [2,3,4]]
        assert bounds[0][0]>bounds[1][1] and bounds[1][0]>bounds[2][1]
