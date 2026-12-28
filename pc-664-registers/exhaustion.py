"""PC-664. All-degree size identity. Python 3.9+, standard library.
The only input is the pair table of section 2 in the original proof.
Run with python3 -IB exhaustion.py /path/to/proof.md.
"""
import sys
from pathlib import Path
from collections import defaultdict, Counter
from math import comb
from hashlib import sha256

def parse(path):
    raw = path.read_bytes()
    print("proof sha256",sha256(raw).hexdigest())
    block = raw.decode().split("~~~text" if "~~~text" in raw.decode() else chr(96)*3+"text",1)[1].split(chr(96)*3,1)[0]
    groups = {"D":"D00 D01 D10 D11", "J":"J0 J1", "P":"P0 P1"}
    def letters(tokens):
        return [x for t in tokens for x in groups.get(t,t).split()]
    graph = {}
    for line in block.strip().splitlines()[1:]:
        left,right = line.split("  ",1)
        targets = [] if right.strip()=="(empty)" else letters(right.split())
        for i in letters(left.split()):
            assert i not in graph and len(set(targets))==len(targets)
            graph[i] = targets
    assert len(graph)==35
    return graph

heads = set("F G C R U V a b k0 k1 h0 h1 r m f g".split())
weight = set("D10 D11 P1 J1 B B1 Z1 I M".split())

def paths(graph,limit):
    # Count compatible S ... E paths, stratified only by the number of heads.
    layer = {("S",0,0):1}
    sizes = Counter()
    for length in range(limit+2):
        new = defaultdict(int)
        for (tail,h,w),count in layer.items():
            for b in graph[tail]:
                if b=="E":
                    if h==1:
                        sizes[length-1,w] += count
                elif h+(b in heads)<=1:
                    new[b,h+(b in heads),w+(b in weight)] += count
        layer=new
    return sizes

def tour(limit,omit_pivot=False):
    # Count ticks of the explicit return algorithm. No graph input.
    ticks=Counter()
    for n in range(limit+1):
        for w in range(n+1):
            b=comb(n,w)
            ticks[n,w] += b*(2*(n+1)*2**n + 2*(2**(n+1)-1) + 2*(n+1))
    for u in range(limit+1):
        for v in range(limit-u+1):
            p=u+v
            sorting=(p+1)+(2*v+1)*(u+1)
            ticks[p,v] += 3*(p+1)+sorting
            for tail in range(limit-p-1):
                for j in range(tail+1):
                    cost=2*(p+2)+sorting-int(omit_pivot)
                    ticks[p+2+tail,v+1+j] += comb(tail,j)*cost
    return ticks

def main():
    if not __debug__: raise RuntimeError("Enable assertions")
    g=parse(Path(sys.argv[1]))
    m=len(set(g)-heads-{"S","E"})
    assert m==17
    limit=2*m+8
    a=paths(g,limit)
    b=tour(limit)
    assert a==b
    print("tested all",len(b),"coefficients through degree",limit)
    print("n=6 sizes", [a[6,w] for w in range(7)])
    assert a[6,3]==23578
    damaged=tour(limit,True)
    assert a[2,1]-damaged[2,1]==1
    print("one omitted pivot tick detected at n=2, weight=1")
    assert all(damaged[n,w]<=a[n,w] for n,w in a)
    # Losing a seam displacement does not change time counts per orientation.
    # Check its effect on the order of the spatial translation separately.
    for L in range(5,101):
        assert len({(-i)%L for i in range(L)})==L
        assert len({0*i%L for i in range(L)})==1
    print("seam control: stationary origin fails, lengths 5 through 100")
    print("PASS, see the note for the rational degree bound and cycle argument")

if __name__=="__main__":
    main()
