"""Separate graph construction and deliberate failure tests."""
from fractions import Fraction as R
from itertools import combinations,product
from collections import Counter,defaultdict
from verify import rows,walks,check
import json
from pathlib import Path

def graph(periods):
    def up(x,i):
        return x[:i]+((x[i]+1)%periods[i],)+x[i+1:]
    def colors(x):
        a,b,c,d = x
        return (b+d+(a+b)*(c+d))%2
    def F(e):
        x,i=e
        return colors(x)==colors(up(x,i))
    def flip(e):
        x,i=e
        return up(up(x,0),2),i
    def color(e):
        return (colors(e[0])+e[1]//2)%2
    g = defaultdict(set)
    freq = Counter()
    for x in product(*(range(p) for p in periods)):
        for i,j in combinations(range(4),2):
            square = [(x,i),(x,j),(up(x,i),j),(up(x,j),i)]
            u,v = [e for e in square if F(e)]
            assert not F(flip(u)) and not F(flip(v))
            assert color(u)!=color(v) and v not in g[u]
            g[u].add(v)
            g[v].add(u)
            freq.update([e for e in square if not F(e)])
    assert len(freq)==len(g)
    assert set(map(len,g.values()))=={6} and set(freq.values())=={6}
    return g

def check_walks(periods):
    g=graph(periods)
    bounds=json.loads(Path(__file__).with_name('walks.json').read_text())
    origin=(0,0,0,0)
    e0=origin,0
    for second in (((0,1,0,0),0),(origin,2)):
        start=e0,second
        assert second in g[e0]
        counts={start:1}
        for l in range(1,17):
            nxt=Counter()
            for (a,b),mult in counts.items():
                for c in g[b]:
                    if c!=a:
                        nxt[b,c]+=mult
            counts=nxt
            assert sum(counts.values())==5**l
            if l%2 or l==2:
                assert counts.get(start,0)==0
                continue
            kind = 0 if second[1]==0 else 2
            d,top=bounds[f'{kind}-{l}']
            assert counts.get(start,0)<=d
            if top is not None:
                assert max(counts.values())<=top
            if periods==(4,4,4,4) and l==8:
                assert counts[start]==(361 if kind==0 else 369)
        print(periods,second[1],counts.get(start,0),max(counts.values()))

def signs():
    # Algebraically independent check via Bernstein coefficients on X in [0,18].
    # q6 >= 1/(6+X/(8+X/(10+X/12))) and q8 >= 1/(8+X/10).
    from math import comb
    # X=18z/(1+z), positivity of all power coefficients is sufficient.
    def all_pos(fn,degree):
        # Recover power coefficients by finite differences and a falling basis
        f=[fn(R(i)) for i in range(degree+1)]
        terms=[R(0)]*(degree+1)
        p=[R(1)]
        for j in range(degree+1):
            for i,a in enumerate(p):
                terms[i]+=a*f[0]
            f=[b-a for a,b in zip(f,f[1:])]
            p=[(a-j*b)/(j+1) for a,b in zip([0]+p,p+[0])]
        assert sum(a*R(35,4)**i for i,a in enumerate(terms))==fn(R(35,4))
        co=[sum(terms[i]*18**i*comb(degree-i,h-i) for i in range(h+1)) for h in range(degree+1)]
        assert all(c>0 for c in co),co
    def means(x):
        z=10+x/12
        p=8*z+x
        q=6*p+x*z
        return 80*p*q+10*x*p*p-13*q*q
    def ratio(x):
        z=8+x/10
        p=6*z+x
        return 81*p*p-100*z*(4*p+x*z)
    all_pos(means,4)
    all_pos(ratio,3)

def petals():
    from math import factorial,comb
    # Ordered partitions with one common edge, all return paths labelled.
    def order(n,m):
        if m==0:
            return int(n==0)
        return sum(comb(n,j)*R(49,48)**(j-1)/factorial(j)*order(n-j,m-1)
                   for j in range(1,n-m+2))
    for k in range(2,6):
        cluster=sum(order(k,m)/m for m in range(1,k+1))
        separate=k**(k-2)*R(3,2)**(k-1)
        if k==2:
            assert cluster>separate
        budget=separate+(R(1,4) if k==2 else 0)
        assert cluster<budget
        print('shared edge',k,cluster,budget)

def adverse():
    s,v,y,t,C=map(R,rows[-1])
    u=6*s*(1+5*R(9,4)*s*v/(y*y))
    # An unrealistically small auxiliary moment is incompatible with Jensen.
    assert u/(16+R(13,10)*u)>R(3,10)
    def fail(args):
        try:
            check(*args)
        except AssertionError:
            return
        raise AssertionError('control was not rejected')
    fail((s,R(3,10),y,t,C))
    fail((s,v,R('0.996'),t,C))
    fail((s,v,y,t,C/2))
    # Dropping the entire differentiated tail can hide a negative base gap.
    a,b=walks(R('0.182'))
    assert 1-3*b/4>0 and 3-4*a-4*b/(1-3*b/4)<0
    # Replace the two-moment estimate by the one-step worst-field estimate.
    V=(6*R(54,100)-R(19,100))*s
    one=R(9,4)*s*(1-V/(12+R(17,16)*(V+4*s)))
    assert one>1
    # At .182 the false bound with only the finite polynomial would still pass.
    t=R('0.182')
    diag=[1,29,369,7908,182289,4239736,102864929]
    finite_b=sum(12*l*d*t**l for l,d in zip(range(4,17,2),diag))
    assert 3-4*a-4*finite_b/(1-3*finite_b/4)>0
    print('one-step factor',float(one),'adverse checks OK')
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    signs()
    petals()
    adverse()
    for periods in [(4,4,4,4),(4,6,4,8),(6,6,6,6)]:
        check_walks(periods)
    print('PASS')
