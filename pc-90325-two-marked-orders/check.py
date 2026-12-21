"""Finite controls for the seven-state example. Only Python's standard library."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod

E='02 10 13 25 34 46 50 54 61 62 63 65'.split()
C='0250 0254610 13461 25462 3463 4654'.split()
J='10 50 61 62 63'.split()
def rooted(r):
    for t in product(*[[e for e in E if int(e[0])==v] for v in range(7) if v!=r]):
        pred={int(e[0]):int(e[1]) for e in t}
        visited={r}
        for _ in range(6):
            visited.update([a for a,b in pred.items() if b in visited])
        if len(visited)==7:
            yield frozenset(t)
T=[list(rooted(r)) for r in range(7)]
assert list(map(len,T))==[6,1,8,3,8,5,2]
def signature(f):
    return tuple(sum(e in t for t in f) for e in E)
counts=Counter(signature(f) for f in product(*T))
U=set(f for f in product(*T) if counts[signature(f)]==1)
assert (sum(counts.values()),len(counts),len(U))==(11520,563,59)
print('families 11520, count vectors 563, unique families 59')

def cycle_test():
    cycles=set()
    def visit(path):
        for a,b in E:
            if a!=path[-1]:
                continue
            if b==path[0]:
                cycles.add(path+b)
            elif b>path[0] and b not in path:
                visit(path+b)
    for i in '0123456':
        visit(i)
    assert cycles==set(C)
    groups=defaultdict(lambda:[[] for _ in T])
    for r,ts in enumerate(T):
        for t in ts:
            for assignment in product(*[[i for i,c in enumerate(C) if e in c] for e in t]):
                key=''.join(str(assignment.count(i)) for i in range(6))
                groups[key][r].append(t)
    assert len(groups)==148 and all(len(set(map(len,h)))==1 for h in groups.values())
    print('cycle groups 148 with root-independent masses')
    for k,d,b,expected in [
        ('111210',[-9,-13,-3,-1,3],[10,13,-10,-39,39,26,-39],(6,-2125,-351,19)),
        ('121110',[8,9,5,3,-3],[-9,1,9,61,-20,-21,-21],(11,-4322,-391,21))]:
        assert sum(b)==0
        def g(t):
            return sum(w for e,w in zip(J,d) if e in t)
        y=groups[k]
        m=len(y[0])
        q=sum(w*sum(g(t) for t in row) for w,row in zip(b,y))
        v=min(sum(w*g(t) for w,t in zip(b,f)) for f in U)
        assert (m,q,v,m*v-q)==expected and m*v>q
        print(k,'mass, sum, minimum, gap',expected)

def leaves(node):
    return frozenset(node) if isinstance(node,str) else leaves(node[0])|leaves(node[1])

def order(node,weights,cross,mark):
    """Return exact probabilities of all consistent winner records conditional on mark."""
    S=leaves(node)
    if len(S)==1:
        yield F(1),{S:node}
        return
    left,right=node
    A,B=leaves(left),leaves(right)
    def mass(s):
        return sum((weights[j] for j in s),F(0))
    u,v=mass(A),mass(B)
    if mark in S:
        x,y=mass(A-cross)/u,mass(B-cross)/v
        p=mass(A&cross)/mass(S&cross)
        h,k=u*x/(u+v),v*y/(u+v)
        l,r,z=x*(1-y),y*(1-x),x*y
        f=max(p*l,h+k-z-min(r,k))
        g=h+k-z-f
        assert p*l<=f<=min(l,h) and (1-p)*r<=g<=min(r,k)
    for (c1,D),(c2,G) in product(order(left,weights,cross,mark),order(right,weights,cross,mark)):
        i,j=D[A],G[B]
        if mark not in S:
            a=u/(u+v)
        elif i in cross and j in cross:
            a=F(int(mark in A))
        elif i not in cross and j not in cross:
            a=(h-f)/z
        elif i not in cross:
            a=F(1) if mark in A else (f-p*l)/((1-p)*l)
        else:
            a=F(0) if mark in B else 1-(g-(1-p)*r)/(p*r)
        assert 0<=a<=1
        for w,label in ((a,i),(1-a,j)):
            if w:
                rec=dict(D)
                rec.update(G)
                rec[S]=label
                yield c1*c2*w,rec

def example(w):
    # p,q are the two distributor inputs, v,z,t the three direct inputs.
    p=w['61']*w['10']/(w['10']+w['13'])
    q=w['61']-p
    a=dict(p=p,q=q,v=w['62'],z=w['65'],t=w['63'])
    cross=set('pq')
    block=(('p','v'),'z')
    other=('q','t')
    top=(block,other)
    L=p+a['v']+a['z']
    lower=((('p','r'),'v'),'z')
    h={i:a[i]/L for i in 'pvz'}
    h['r']=w['50']/w['54']
    law=Counter()
    def chosen(label,mark):
        return {'p':['61','10'],'q':['61','13'],'t':['63',mark],
                'v':['62',mark],'z':['65',mark]}[label]
    for m in 'pq':
        A='10' if m=='p' else '13'
        for u,D in order(top,a,cross,m):
            j=D[leaves(block)]
            k=D[leaves(other)]
            for v,G in order(lower,h,set('pvz'),j):
                def access(key):
                    s=G[frozenset(key)]
                    return chosen(j if s=='r' else s,A)+['50' if s=='r' else '54']
                f=[access('pr'),['61','54'],access('prv'),chosen(k,A)+['54'],
                   chosen(D[leaves(top)],A)+['54'],chosen(j,A),[A,'54']]
                family=tuple(frozenset(row+[e for e in ('02','25','34','46') if int(e[0])!=r])
                             for r,row in enumerate(f))
                assert family in U
                law[family]+=a[m]/(p+q)*u*v
    assert sum(law.values())==1
    for r,row in enumerate(T):
        products={t:prod(w[e] for e in t) for t in row}
        for e in E:
            actual=sum(x for f,x in law.items() if e in f[r])
            target=sum(x for t,x in products.items() if e in t)/sum(products.values())
            assert actual==target,(r,e,actual,target)

if __name__=='__main__':
    cycle_test()
    tests=[[1]*12,list(range(1,13)),[7,1,29,3,5,2,1,31,73,17,23,43],
           [7,59,2,3,5,2,101,3,1,7,23,13]]
    for rates in tests:
        example(dict(zip(E,map(F,rates))))
    print('Four rational assignments, all 336 root-arc marginal checks passed')
