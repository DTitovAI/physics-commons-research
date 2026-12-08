"""Finite abelian tests for PC-2372. Standard library only, no arithmetic tolerances."""
from itertools import product, combinations
from collections import deque, Counter
from math import prod

def ladder(p,m):
    d=p**m
    colors=[]
    for r in range(1,m+1):
        k=d//(p**r)
        colors.append(('A',k,0) if r%2 else ('B',0,k))
        colors.append(('C',k,k))
    return d,colors

def kernels(d,colors):
    # Each bit corresponds to an element of Z_d x Z_d.
    result=[]
    for _,x,y in colors:
        b=bytearray((d*d+7)//8)
        for a in range(d):
            for c in range(d):
                if (a*x+c*y)%d==0:
                    k=a*d+c
                    b[k//8]|=1<<(k%8)
        result.append(int.from_bytes(b,'little'))
    return result

def solve(d,colors):
    ks=kernels(d,colors)
    n=len(colors)
    full=(1<<n)-1
    top=(1<<(d*d))-1
    def known(h):
        return sum(1<<j for j,k in enumerate(ks) if (h&k)==h)
    assert known(top)==0
    # Enumerate all intersections, not just any particular reveal order.
    spaces={top}
    for k in ks:
        spaces |= {h&k for h in spaces}
    states={known(h):h for h in spaces}
    assert len(states)==len(spaces)
    reached={0:0};pending=deque([0])
    while pending:
        prev=pending.popleft()
        for nxt in states:
            if nxt in reached or prev&nxt!=prev:continue
            send={colors[j][0] for j in range(n) if (nxt^prev)>>j&1}
            if len(send)==1:
                reached[nxt]=reached[prev]+1
                pending.append(nxt)
    return reached.get(full),len(states),len(reached)

def check_ladders():
    for p,M in [(3,5),(5,3),(7,2)]:
        for m in range(1,M+1):
            d,c=ladder(p,m)
            optimum,closed,seen=solve(d,c)
            assert optimum==m+1
            print('p',p,'m',m,'d',d,'closed sets',closed,'reachable',seen,'minimum',optimum)
    # Explicit uniform splits for the constructed schedule. Zero character
    # averages are certified by equal multiplicities on a nontrivial coset.
    for p,m in [(3,1),(3,2),(3,3),(5,2)]:
        d,colors=ladder(p,m)
        blocks=[list(product(range(d),repeat=2))]
        def signature(block):
            ret=[]
            for j,(_,x,y) in enumerate(colors):
                counts=Counter((a*x+b*y)%d for a,b in block)
                assert len(set(counts.values()))==1
                r=next(iter(counts))
                assert set(counts)=={(r+t*d//len(counts))%d for t in range(len(counts))}
                ret.append(r if len(counts)==1 else None)
            return ret
        for step in range(m+1):
            parts=[]
            for block in blocks:
                old=signature(block)
                sub={}
                for a,b in block:
                    tag=(a+b)%d if step==0 else a%(p**step)
                    sub.setdefault(tag,[]).append((a,b))
                assert len(sub)==(d if step==0 else p)
                for child in sub.values():
                    new=signature(child)
                    changes={c[0] for c,x,y in zip(colors,old,new) if x!=y}
                    assert changes==({'C'} if step==0 else {'A'} if step%2 else {'B'})
                    parts.append(child)
            blocks=parts
        assert len(blocks)==d*d and all(len(B)==1 for B in blocks)
        print('Uniform protocol checked for d',d,'leaves',len(blocks))

def blocked():
    c=[('A',2,0),('B',1,1),('C',0,1)]
    assert solve(5,c)[0] is None
    assert all(solve(5,list(x))[0]==2 for x in combinations(c,2))
    # Adding a fourth independent coordinate does not erase the blocked
    # projection. Verify no cancellation in the tensor-product average.
    modes=((2,0,0),(1,1,0),(0,1,0),(0,0,1))
    records=[]
    for sig in product((-1,0,1),repeat=4):
        if sig==(0,0,0,0):continue
        v=tuple(sum(t*r[j] for t,r in zip(sig,modes))%5 for j in range(3))
        assert v!=(0,0,0)
        records.append(v)
    print('Blocked triple, all proper pairs reachable. Nonconstant SEP terms',len(records))
    # A matched first-harmonic triple is also blocked, but its signed
    # relation prevents the same separable averaging certificate.
    assert solve(5,[('A',1,0),('B',1,1),('C',0,1)])[0] is None

def cycle():
    for d in (3,5,9):
        # Graph stabilizers indexed by t. A site is supported when either
        # its shift or the sum of its neighbors is nonzero.
        masks=Counter()
        for t in product(range(d),repeat=5):
            mask=sum(1<<j for j in range(5) if t[j] or (t[j-1]+t[(j+1)%5])%d)
            masks[mask]+=1
        assert all(bin(k).count('1')>=3 for k in masks if k)
        for j in range(5):
            assert masks[sum(1<<((j+s)%5) for s in (-1,0,1))]==d-1
        assert [j for j in range(d) if j*j%d==1]==[1,d-1]
        print('C5, d',d,'support test on',sum(masks.values()),'Pauli stabilizers')

if __name__=='__main__':
    assert __debug__
    check_ladders()
    blocked()
    cycle()
