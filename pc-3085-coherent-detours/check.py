"""Finite exact controls for routing, spin strings and switch traces."""
from fractions import Fraction as F
from itertools import product

def routing(k,d,caps):
    # t means the forced top at k. Lower rungs are unconstrained.
    n=2*k+2
    graph=[[] for _ in range(n)]
    def edge(a,b):
        graph[a].append(b)
        graph[b].append(a)
    if not d:
        edge(0,n-1)
    else:
        edge(0,1)
        edge(2,n-1)
    for i,c in enumerate(caps):
        if c:
            edge(2*i+1,2*i+2)
        else:
            edge(2*i+1,2*i+3)
            edge(2*i+4,2*i+2)
    prev,cur=-1,0
    length=0
    while cur!=n-1:
        nxt,=[z for z in graph[cur] if z!=prev]
        prev,cur=cur,nxt
        length+=1
        assert length<=n
    assert length==1+2*d*(caps.index(1)+1)
    return length

count=0
for k in range(1,12):
    for flags in product(range(2),repeat=k):
        routing(k,flags[0],flags[1:]+(1,))
        count+=1
print(count,'routes with forced last cap')

for p in [F(1,2),F(1,5),F(1,50),F(1,500)]:
    # G=1+failure*G' in law.
    eg=1/p**2
    eg2=(2-p**2)/p**4
    assert eg==1+(1-p**2)*eg
    assert eg2==1+(1-p**2)*(2*eg+eg2)
    mean=1+2*p*eg
    var=1+4*p*eg+4*p*eg2-mean**2
    assert var==4*(2-p-p**2)/p**3>0
    speed=2/mean
    assert 0<speed==2*p/(2+p)<p
    print('filling',p,'speed',speed,'variance',var)

# Compare a two-channel local string with annihilate-then-create
# in a longer ordered basis, including spectator bits on both sides.
checks=0
for bits in product(range(2),repeat=8):
    for a,b in product(range(2),repeat=2):
        i,j=2+a,4+b
        if not bits[i] or bits[j]:
            continue
        sign=(-1)**(sum(bits[:i])+sum(bits[:j])-1)
        local=(-1)**(sum(bits[i+1:4])+sum(bits[4:j]))
        assert sign==local
        checks+=1
print('active spin hopping tests',checks)

def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def tr(a):
    return a[0][0]+a[1][1]
for s,t in product([-1,1],repeat=2):
    a=[[-1,s],[s,-1]]
    b=[[t-1,0],[0,-t-1]]
    assert tr(mul(mul(a,a),mul(b,b)))==8
    assert tr(mul(mul(a,b),mul(a,b)))==4
print('all four internal sign choices checked')
