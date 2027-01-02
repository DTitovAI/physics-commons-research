"""Exact local and finite checks, not a statistical reliability simulation."""
from itertools import combinations, product, permutations
from fractions import Fraction as F
from random import Random
from collections import defaultdict

def packet(d):
    return (d, {})

def read(P, a):
    return P[1].get(a,P[0])

def step(own, ns, fresh):
    # (three labels, multiset, (default, exceptions)). Only the list of records is used.
    h = ((fresh,)+own[0][:2],tuple(sorted(u[0][0] for u in ns)))
    bits=[read(u[2],own[0][2]) for u in ns]
    names=[u[0][1] for u in ns]
    if len(ns)==5:
        return h+(packet(int(sum(bits)>=3)),)
    fallback=h+(packet(min(bits)),)
    if len(set(names))!=6:
        return fallback
    links=[{j for j in range(6) if j!=i and names[i] in ns[j][1]
            and names[j] in ns[i][1]} for i in range(6)]
    if any(len(u)!=2 for u in links):
        return fallback
    a={0}
    for _ in range(5):
        a.update(set().union(*(links[j] for j in a)))
    if len(a)!=6:
        return fallback
    out={}
    for i in range(6):
        same=set().union(*(links[j] for j in links[i]))
        assert len(same)==3
        out[names[i]]=int(sum(bits[j] for j in range(6) if j not in same)>=2)
    d=min(out.values())
    return h+((d,{a:s for a,s in out.items() if s!=d}),)

def test_symmetry():
    count=0
    for k in [5,6]:
        for bs in product([0,1],repeat=k):
            r=[((8+i,i,0),((i-1)%k,(i+1)%k),packet(bs[i])) for i in range(k)]
            for perm in permutations(r):
                y=step(((90,12,35),(),packet(1)),perm,7)[2]
                expected=[int(sum(bs)>=3) if k==5 else int(sum(bs[1-i%2::2])>=2)
                          for i in range(k)]
                assert [read(y,i) for i in range(k)]==expected and y[0]==min(expected)
                count+=1
    # projected tip: fixed physical ray repeats in every direction
    for u in range(6):
        for j in range(5):
            dirs=[(u+j+5*l)%6 for l in range(6)]
            assert sorted(dirs)==list(range(6))
            assert sorted(((x+3)%6)//2 for x in dirs if x%2)==[0,1,2]
    print("local bit patterns with all record permutations",count,"tip ray checks",30)

def mesh(n):
    # cycles a_i=i, b_i=5+i, tips 10 and 11
    faces=[]
    for i in range(5):
        j=(i+1)%5
        faces.extend([(10,i,j),(i,5+i,j),(5+i,5+j,j),(5+i,11,5+j)])
    graph=defaultdict(set)
    for f in faces:
        def site(x,y,z):
            return tuple(sorted((v,w) for v,w in zip(f,(x,y,z)) if w))
        for i in range(n+1):
            for j in range(n+1-i):
                a=(i,j,n-i-j)
                for u,v in permutations(range(3),2):
                    if a[u]:
                        t=list(a)
                        t[u]-=1
                        t[v]+=1
                        graph[site(*a)].add(site(*t))
    assert len(graph)==10*n*n+2
    assert sum(len(S)==5 for S in graph.values())==12
    idx={x:i for i,x in enumerate(sorted(graph))}
    G=[[idx[y] for y in sorted(graph[x])] for x in sorted(graph)]
    links=[]
    for x,ne in enumerate(G):
        assert len(ne) in (5,6)
        cycle=[ne[0]]
        while len(cycle)<len(ne):
            e=set(ne).intersection(G[cycle[-1]])
            assert len(e)==2
            cycle.append(min(e-set(cycle)))
        assert cycle[0] in G[cycle[-1]]
        links.append(cycle)
    return links

def trial(n,d):
    rng=Random(n+12*d)
    G=mesh(n)
    vs=list(range(len(G)))
    near=[{x,*G[x]}.union(*(set(G[y]) for y in G[x])) for x in vs]
    old=[((0,0,0),(),packet(d)) for _ in vs]
    tags={t:[0]*len(vs) for t in (-2,-1,0)}
    faults={}
    count=0
    bad=0
    freshcase=0
    for t in range(1,23):
        # Deliberately atypical small labels. These tests check the deterministic implication.
        tags[t]=[1+(len(vs)+1)*t+v for v in vs]
        if t%4==0:
            i,j=G[0][:2]
            tags[t][i]=tags[t][j]
        faults[t]=set(rng.sample(vs,max(1,len(vs)//250))) if 3<=t<=12 else set()
        new=[]
        for x in vs:
            r=[old[y] for y in G[x]]
            rng.shuffle(r)
            new.append(step(old[x],r,tags[t][x]))
            if x in faults[t]:
                new[x]=((0,0,0),(0,)*5,packet(1-d))
        for x in vs:
            A=near[x]
            if any(A & faults[s] for s in range(max(1,t-3),t+1)) or (
                t>=3 and len({tags[t-2][y] for y in A})!=len(A)):
                bad+=1
                continue
            B=[read(old[y][2],tags[t-3][x]) for y in G[x]]
            exp=[d]*len(B) if t<3 else ([int(sum(B)>=3)]*5 if len(B)==5 else
                 [int(sum(B[1-j%2::2])>=2) for j in range(6)])
            obs=[read(new[x][2],tags[t-2][y]) for y in G[x]]
            assert obs==exp and new[x][2][0]==min(obs)
            count+=1
            if t>=16:
                freshcase+=1
        old=new
    assert freshcase and bad
    return count,bad

def constants():
    b=131072
    assert 148+666<2**10 and F(b,296)-10>=432
    assert 4*48*2<=512 and F(432,24)-9==9
    q=F(1,512)
    assert 2*F(1,2**72)/(1-q)<F(1,16)
    # exp(1/100) < 2^(1/50) by log 2 > 1/2
    assert F(44*512)/(1-q)<2**16
    assert 2**16*1000**2*16 < 2**480
    assert F(1001,1000)**50<2**12  # n^2 2^(-12n/25) decreasing for n>=1000
    assert (10**7+2)*(3**10+1)*16<2**b
    print("probability arithmetic OK")
if __name__=="__main__":
    test_symmetry()
    counts=[trial(n,d) for n in (1,2,3,4,7,10) for d in (0,1)]
    print("good events checked, marked events skipped",*map(sum,zip(*counts)))
    constants()
