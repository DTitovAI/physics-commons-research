"""Exact certificate and probability checks, Python 3 standard library."""
from fractions import Fraction as R
from itertools import product

def subsets(s):
    u=s
    while True:
        yield u
        if u==0: break
        u=(u-1)&s
def size(s):return bin(s).count("1")
def table(probs):
    n=len(probs)
    P={}
    law={}
    for s in range(1<<n):
        P[s]=R(1)
        law[s]=R(1)
        for i,p in enumerate(probs):
            if s>>i&1:
                P[s]*=p
                law[s]*=p
            else:law[s]*=1-p
    assert sum(law.values())==1
    return P,law
def inspect(S,k,a,P,law):
    cores={u for s in S for u in subsets(s)}
    W={u:R() for u in cores}
    cap={u:P[u]*a**(k-size(u)) for u in cores}
    w={}
    for s in S:
        w[s]=min(cap[u]-W[u] for u in subsets(s))
        assert w[s]>=0
        for u in subsets(s):W[u]+=w[s]
    sat={u for u in cores if W[u]==cap[u]}
    assert all(sat.intersection(subsets(s)) for s in S)
    beta=(1+R(1,a))**k-1
    H=sum(px for x,px in law.items() if any(s&x==s for s in S))
    assert W[0]<=a**k*(1+beta)*H
    assert sum(P[u] for u in sat)<=H*(a+1)**k*(1+beta)
    for u in sat|{0}:
        terms=[s for s in S if s&u==u and w[s]]
        second=delta=R()
        for s,t in product(terms,repeat=2):
            z=w[s]*w[t]/P[u]**2/P[(s&t)^((s&t)&u)]
            second+=z
            if (s&t)&~u:delta+=z
        m=W[u]/P[u]
        assert delta<=m*a**(k-size(u))*beta
        vals=[(sum(w[s]/P[s] for s in terms if s&x==s),px/P[u]) for x,px in law.items() if x&u==u]
        assert sum(t*y for y,t in vals)==m
        assert sum(t*y*y for y,t in vals)==second
        if u in sat:
            assert m==a**(k-size(u))
            if delta:
                # exp(-z) <= 1/(1+z+z^2/2)
                z=m*m/(8*delta)
                assert sum(t for y,t in vals if 2*y<m)*(1+z+z*z/2)<=1
            else:assert all(y==m for y,t in vals)
    return len(sat)
def run():
    count=num=0
    for vec in [(R(1,2),)*3,(R(1,4),R(1,5),R(2,3))]:
        P,law=table(vec)
        for bits in range(1,256):
            S=[s for s in range(8) if bits>>s&1]
            k=max(1,max(map(size,S)))
            for a in [2,48*k]:
                num+=inspect(S,k,a,P,law)
                count+=1
    print("Certificate systems tested:",count,"Tight cores:",num)
    # Include repeated choices of parallel edges and two orientations of a cycle.
    edges=[(0,1),(0,1),(1,2),(0,2),(1,3),(2,3),(3,4)]
    def reached(x,k):
        seen={0}
        for _ in range(k):
            seen=seen|{v for i,e in enumerate(edges) if x>>i&1 for u,v in (e,e[::-1]) if u in seen}
        return seen&{2,4}
    P,law=table([R(1,3)]*len(edges))
    through=0
    for k in range(1,5):
        S=[s for s in law if reached(s,k) and not any(reached(s^(1<<i),k)
           for i in range(len(edges)) if s>>i&1)]
        inspect(S,k,16*k,P,law)
        for x in law:
            assert any(x&s==s for s in S)==bool(reached(x,k))
            through+=1
    print("Graph configurations at four cutoffs:",through)
    for k,m,p in [(1,5,R(1,2)),(2,3,R(1,3)),(3,2,R(1,4))]:
        # Encode a tree edge by the nonempty word giving its child.
        E=[q for j in range(1,k+1) for q in product(range(m),repeat=j)]
        ix={e:i for i,e in enumerate(E)}
        leaves=[q for q in E if len(q)==k]
        req={q:sum(1<<ix[q[:j]] for j in range(1,k+1)) for q in leaves}
        off={q:sum(1<<ix[q[:j]+(i,)] for j in range(k) for i in range(m) if i!=q[j]) for q in leaves}
        hit=miss=bad=0
        for x in range(1<<len(E)):
            mass=p.numerator**size(x)*(p.denominator-p.numerator)**(len(E)-size(x))
            ends=[q for q in leaves if x&req[q]==req[q]]
            if x&off[leaves[0]]==0:bad+=mass
            if not ends:continue
            hit+=mass
            if all(x&off[q]==0 for q in ends):
                assert len(ends)==1
                miss+=mass
        den=p.denominator**len(E)
        eps=(1-p)**(k*(m-1))
        assert R(bad,den)==eps and R(miss,den)==eps*(m*p)**k
        if k==1:assert R(miss,hit)==R(5,31)
        print("Tree k,m,p =",k,m,p,"epsilon =",eps,"conditional miss =",R(miss,hit))
    print("All tests passed.")
if __name__=="__main__":
    assert __debug__
    run()
