"""Reproducible finite falsification tests. No asymptotic claim rests on them."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from collections import Counter

class Row:
    def __init__(self, rng):
        self.p=rng.randrange(2)
        self.T={0:0}
        self.lo=self.hi=0
        self.rng=rng
    def gap(self):
        n=0
        while self.rng.randrange(2):
            n+=1
        return n
    def __call__(self,x):
        while x<self.lo:
            self.T[self.lo-1]=self.T[self.lo]-self.gap()
            self.lo-=1
        while x>self.hi:
            self.T[self.hi+1]=self.T[self.hi]+self.gap()
            self.hi+=1
        return self.T[x]
    def contains(self,l,r):
        return (l+r-self.p)%2==0 and self(l)<=r<=self(l+1)

def options(row,r,f,z,s):
    b=f+z-s
    l=r-b
    return [(l,y,b,s) for y in range(row(l),row(l+1)+1) if row.contains(l,y)]

def joins(gen):
    count=neg=tested=late=0
    for _ in range(110):
        k=6
        rows=[Row(gen) for _ in range(k)]
        loads=[gen.randrange(4) for _ in rows]
        a,b=gen.randrange(-4,4),gen.randrange(-4,4)
        g=[]
        r,f=a,b-4
        for row,z in zip(rows,loads):
            op=options(row,r,f,z,1) or options(row,r,f,z,0)
            l,r,f,s=op[0]
            g.append((l,r,f,s))
        # Enumerate all binary competitors at these starts, sharing the rows.
        for r0,f0 in product(range(a,a+12),range(b,b+2)):
            paths=[[]]
            for row,z in zip(rows,loads):
                nxt=[]
                for path in paths:
                    r,f=path[-1][1:3] if path else (r0,f0)
                    for s in (0,1):
                        for step in options(row,r,f,z,s):
                            nxt.append(path+[step])
                paths=nxt
            for path in paths:
                tested+=1
                t=next((i for i in range(k-1) if g[i][0]>=path[i][0]),None)
                if t is None:
                    continue
                late+=int(t>0)
                r,f=a,b-4
                score=0
                for i,(row,z) in enumerate(zip(rows,loads)):
                    l,y,_,_=g[i] if i<t else path[i]
                    assert row.contains(l,y)
                    nf=r-l
                    s=f+z-nf
                    assert s<=1
                    neg+=int(s<0)
                    score+=s
                    r,f=y,nf
                    if i>t:
                        assert (r,f)==path[i][1:3]
                assert score==sum(p[3] for p in path)+(b-4-f0)
                count+=1
    assert tested>count>late>0 and neg>0
    print('binary paths tested, splices, delayed, negative join terms:',tested,count,late,neg)

def stack_trial(gen,m):
    stacks=[[] for _ in range(m+1)]
    def arrow(x,j):
        while len(stacks[x])<=j:
            stacks[x].append(gen.choice((-1,1)))
        return stacks[x][j]
    def send(z,h,x):
        y=x+arrow(x,h[x])
        h[x]+=1
        z[x]-=1
        if 0<y<m:
            z[y]+=1
        return y
    def finish(z,h):
        # Round up to even total counts by taking a single formal instruction
        # at initially odd sites. Then repeatedly raise unstable counts by two.
        z,h=z[:],h[:]
        for x in range(1,m):
            if h[x]%2:
                send(z,h,x)
        while max(z)>=2:
            x=next(x for x in range(1,m) if z[x]>=2)
            send(z,h,x)
            send(z,h,x)
        return z,h
    empty=[0]*(m+1)
    base=empty[:]
    for _ in range(gen.randrange(1,2*m+1)):
        x=gen.randrange(m+1)
        if 0<x<m:
            base[x]+=1
    extras=[gen.randrange(m+1) for _ in range(gen.randrange(1,m+1))]
    all_loads=base[:]
    for x in extras:
        if 0<x<m:
            all_loads[x]+=1
    final,H=finish(all_loads,empty)
    B=empty[:]
    aux=all_loads[:]
    for x in extras:
        while 0<x<m:
            x=send(aux,B,x)
    assert aux==base
    restored,full=finish(base,B)
    assert all(x<=y for x,y in zip(H,full))
    inside=all(x<=y for x,y in zip(B,H))
    if inside:
        assert restored==final and full==H
    # Direct telescope identity, including the absorbing ends.
    R=[sum(a==1 for a in stacks[i][:H[i]]) for i in range(m+1)]
    F=[R[i]+R[i+1]-H[i+1] for i in range(m)]
    E=[R[i]+R[i+1]-Q(H[i]+H[i+1],2) for i in range(m)]
    for x in range(1,m):
        assert F[x]-F[x-1]==all_loads[x]-final[x]
        assert sum(E[:x])-sum(F[:x])==Q(H[x],2)
    return 'covered' if inside else 'outside and different' if restored!=final else 'outside and equal'

def harmonics():
    count=0
    for m in range(2,12):
        for bits in product((-1,1),repeat=m-1):
            a,b=[1,0],[0,1]
            for d in bits:
                a.append(2*d*a[-1]-a[-2])
                b.append(2*d*b[-1]-b[-2])
            h=[i+Q(1-a[-1],b[-1])*j for i,j in zip(a,b)]
            assert h[0]==h[-1]==1 and max(map(abs,h))==1
            if -1 in bits:
                assert abs(sum(h)/(m+1))<=Q(3,5)
            indices=[]
            for i in range(2,m-1):
                if bits[i-1]!=bits[i] and (not indices or i>=indices[-1]+2):
                    indices.append(i)
            for j in range(1,len(indices)//2+1):
                assert max(map(abs,h[indices[j-1]:indices[-j]+1]))<=Q(1,2**j)
            count+=1
    print('signed harmonic systems checked exactly:',count)

if __name__=='__main__':
    assert __debug__
    rng=Random(90608)
    joins(rng)
    results=Counter(stack_trial(rng,m) for m in range(2,12) for _ in range(180))
    assert results['covered'] and results['outside and different']
    print('prefix trials:',sorted(results.items()))
    harmonics()
    print('finite checks passed')
