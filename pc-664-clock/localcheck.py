"""Exhaust small fibres. Uses the ordered-pair table of #12146."""
from itertools import product
from math import comb
import model as m

def head(x):
    i, = (j for j, a in enumerate(x) if a.rstrip('*') in m.heads)
    return i

def pointer(x):
    i = head(x)
    return (i + x[i].endswith('*')) % len(x)

def crossing(x):
    a, b, c = m.rot(x, head(x))[:3]
    return a in ('a', 'b') and (b,c) == ('E','S')

def star(x):
    j = head(x)
    return x[:j] + (x[j]+'*',) + x[j+1:]

def forward(x):
    j = head(x)
    if crossing(x):
        return star(x), 0
    y, = m.edges(tuple(c.rstrip('*') for c in x))
    return y

def backward(x):
    if x[head(x)].endswith('*'):
        return tuple(c.rstrip('*') for c in x), 0
    (v,p), = m.edges(x, True)
    return (star(v) if crossing(v) else v), p

def histories(n,w):
    L = n+3
    raw = [x for x in m.legal(n) if m.weight(x)==w]
    raw += [star(x) for x in raw if crossing(x)]
    allwords = {m.rot(x,i) for x in raw for i in range(L)}
    x = m.entry(n,w)
    start = x
    tour, increments = [], []
    while allwords:
        allwords.remove(x)
        tour.append(x)
        y,p = forward(x)
        assert backward(y)==(x,p)
        increments.append(p)
        x = y
    assert x == start
    assert sum(increments) == L*(comb(n,w)*n*2**(n-1) +
                                  (comb(n-1,w-1) if w else 0)*(2**n-1))
    d = list(map(pointer,tour))
    delta = [(j-i+1)%L-1 for i,j in zip(d[-1:]+d[:-1],d)]
    assert set(delta) <= {-1,0,1}
    assert sum(delta)==L*(L-1)
    return tour, increments, d, delta

def clock(L):
    return product((0,1),repeat=L)

def right_hops(bits):
    for i,x in enumerate(bits):
        j = (i+1)%len(bits)
        if x and not bits[j]:
            y = list(bits)
            y[i], y[j] = 0,1
            yield i,tuple(y)

def positions(d,delta,bits):
    L = len(bits)
    K = sum(bits)
    D,B = d[0],0
    ranks = {}
    u = len(d)-delta.count(1)+(L-1)*K
    for t,(j,a) in enumerate(zip(d,delta)):
        if t:
            D += a
            B += int(a<=0)
        q,r = divmod(D,L)
        assert r==j
        rank = B+q*K+sum(bits[1:r+1])
        valid = (a==0 or (a==1 and bits[j]) or (a==-1 and not bits[d[t-1]]))
        if valid:
            ranks[t]=rank
    assert len(ranks)==u and len({r%u for r in ranks.values()})==u
    return u,ranks

def check(n,w):
    L=n+3
    tour, inc, d, delta = histories(n,w)
    M=len(d)
    count,moved,wrap,dim,naive=0,0,0,0,0
    for eta in clock(L):
        u,ranks = positions(d,delta,eta)
        dim += u
        for i,y in right_hops(eta):
            v,target = positions(d,delta,y)
            assert v==u
            image=set()
            for t,r in ranks.items():
                step = int(d[t]==i)
                s=(t+step)%M
                assert (s-int(d[s-1]==i))%M==t
                assert target[s]+u*(t+step==M)==r+(i==0)
                image.add(s)
                count+=1
                moved+=step
                wrap+=int(t+step==M)
            assert set(target)==image
            # Control with no local compatibility test.
            naive += sum(d[t]==i and d[t-1]!=i for t in range(M))
    assert naive>0 and wrap>0
    print('L,w',L,w,'M',M,'vertices',dim,'edges',count,'updates',moved,
          'wraps',wrap,'unrestricted collisions',naive)
    return dim,count,moved

if __name__=='__main__':
    total=[0]*3
    for n in range(2,5):
        for w in range(n+1):
            total=[a+b for a,b in zip(total,check(n,w))]
    print('Total vertices, right hops, pointer updates:',total)
