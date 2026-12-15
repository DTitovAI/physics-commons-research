"""Exact small bases for the four-port inequality. Python 3.9+, no imports from the proof."""
from itertools import permutations, product
from collections import Counter
from math import comb

def check(b):
    if not b:
        raise ArithmeticError("four-port comparison failed")

def graphs(k):
    """Enumerate the strict upper triangle of the adjacency matrix by rows."""
    relabel = tuple(permutations(range(k)))
    def row(i,rem,edges):
        if i==k:
            if all(edges<=sorted((min(p[x],p[y]),max(p[x],p[y]))
                                 for x,y in edges) for p in relabel):
                yield edges
            return
        def column(j,left,d,L):
            if j==k:
                if left==0:
                    yield from row(i+1,d,L)
                return
            for a in range(min(left,d[j])+1):
                e=d[:]
                e[j]-=a
                yield from column(j+1,left-a,e,L+[(i,j)]*a)
        yield from column(i+1,rem[i],rem,edges)
    yield from row(0,[4]*k,[])

def turns(k,edges):
    # Half edges at site i are numbered 4*i through 4*i+3.
    counts=[0]*k
    outside=[0]*(4*k)
    for i,j in edges:
        a,b=4*i+counts[i],4*j+counts[j]
        counts[i]+=1
        counts[j]+=1
        outside[a]=b
        outside[b]=a
    check(counts==[4]*k)
    def loops(turn):
        seen=c=0
        for i in range(4*k):
            if seen>>i&1:
                continue
            j=i
            c+=1
            while not (seen>>j&1):
                h=outside[j]
                seen|=1<<j|1<<h
                # XOR 1,2,3 are the three matchings of four ports.
                j=h^turn[h//4]
        return c
    return {t:loops(t) for t in product((1,2,3),repeat=k)}

def verify(k,edges):
    values=turns(k,edges)
    h=Counter(values.values())
    p=max(h)
    q=max(values[b] for a in values if values[a]==p
          for b in product(*[tuple(j for j in (1,2,3) if j!=i) for i in a]))
    # Two submaximal values are bounded by 2*n^(p-1) <= n^p.
    # n^k sum h_j n^j - (n+2)^k (n^p+n^q), translated by n=3+x.
    d=Counter({j+k:z for j,z in h.items()})
    for e in [p,q]:
        for i in range(k+1):
            d[e+i]-=comb(k,i)*2**(k-i)
    coeff=[sum(a*comb(i,j)*3**(i-j) for i,a in d.items() if i>=j)
           for j in range(max(d)+1)]
    check(sum(h.values())==3**k and min(coeff)>=0 and coeff[0]>0)
    return p,q,tuple(sorted(h.items())),coeff[0]

if __name__=="__main__":
    for k,size in [(4,4),(5,7),(6,24)]:
        G=list(graphs(k))
        check(len(G)==size)
        for e in G:
            print(k,"".join(str(i)+str(j) for i,j in e),*verify(k,e))
        print(k,"sites,",len(G),"graphs, all strict for real n>=3")
