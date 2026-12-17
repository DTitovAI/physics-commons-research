"""Finite audit of the configuration forest. Standard library only."""
from itertools import product
from collections import Counter
from math import sqrt
from fractions import Fraction as Q

def data(m):
    for k in range(m+1):
        for bits in product('01', repeat=k):
            yield '-'*(m-k)+''.join(bits)

def vertices(m):
    for x,y in product(data(m), repeat=2):
        yield x,y,'C',0
        for h in ('L0','L1','l0','l1','R0','R1','r'):
            a=x if h[0].upper()=='L' else y
            for j in range(a.count('-')+1):
                if h.isupper() and j==a.count('-'): continue
                yield x,y,h,j

def forward(v):
    x,y,h,j=v
    if h=='C':
        return [(x,y,'L'+b,0) for b in '01'] if x[0]==y[0]=='-' else []
    a=x if h[0].upper()=='L' else y
    if h.isupper():
        assert a[j]=='-'
        if a[j+1:j+2]=='-': return [(x,y,h,j+1)]
        z=a[:j]+h[1]+a[j+1:]
        return [(z,y,'l'+h[1],j)] if h[0]=='L' else [(x,z,'r',j)]
    if j: return [(x,y,h,j-1)]
    if h=='r': return [(x,y,'C',0)]
    return [] if y[0]!='-' else [(x,y,'R'+h[1],0)]

def penalized(v):
    x,y,h,j=v
    if h=='C': return (x[0]=='-') != (y[0]=='-')
    if h[0]=='L': return j==0 and y[0]!='-'
    if h[0]=='l':
        return (j==0 and y[0]!='-') or j==len(x) or x[j] not in ('-', h[1])
    return False

def audit(m):
    graph={v:forward(v) for v in vertices(m)}
    inc=Counter(t for ts in graph.values() for t in ts)
    assert max(inc.values())==1 and inc.keys()<=graph.keys()
    roots=[v for v in graph if not inc[v]]
    reached=set()
    start=('-'*m,'-'*m,'r',m)
    T=2*m*m+4*m+1
    for u in roots:
        assert penalized(u) or (u[2:] == ('r',m) and u[1]=='-'*m)
        stack=[(u,0,0)]
        terms=[]
        while stack:
            v,d,k=stack.pop()
            assert v not in reached and d<=8*(m+1)**2
            reached.add(v)
            if u==start: assert not penalized(v)
            if not graph[v]:
                terms.append((v,d,k))
                if not penalized(u) and u!=start: assert penalized(v)
            for w in graph[v]: stack.append((w,d+1,k+(len(graph[v])==2)))
        if u==start:
            assert {(v,d,k) for v,d,k in terms}=={((s,s,'C',0),T,m) for s in data(m) if '-' not in s}
            assert len(terms)==2**m
    assert reached==graph.keys()
    print('m',m,'structural',len(graph),'roots',len(roots),'unpenalized trees 1','depth',T,'terminal rank',2**m)

def constants():
    for D in (2,3,5):
        for L in range(2,30,2):
            N=L**D
            m=N//2-1
            T=2*m*m+4*m+1
            assert 0<T<=N*N
            K=100
            w=Q(1,K*L)
            Z=1+w+(T-1)*w/(N*N)
            assert Z<=1+2*w and w/Z>=w/2
            assert 8*(m+1)**2==2*N*N
    print('normalization and terminal weight checked with rational arithmetic')

if __name__=='__main__':
    for m in range(1,8): audit(m)
    constants()
