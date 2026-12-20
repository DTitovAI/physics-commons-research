"""Exact rational checks for the size potential, grid cuts and adaptive pivot construction."""
from fractions import Fraction as F
from itertools import product,combinations
from collections import defaultdict

def w(i):
    return [0,0,118,472,1026,1652,2406,3096,3818,4556][min(i,9)]+754*max(i-9,0)
for i in range(1,12):
    assert w(i)>=w(i-1)
    if i>=6: assert 2*w(i)>=w(i-1)+w(i-2)+2134
    for j in range(1,12):
        assert w(i+j-1)+w(i-1)+w(j-1)<=2*(w(i)+w(j))
assert w(2)==118
print('potential endpoints',F(w(16)+4*2134,59),F(754,59)+F(2134,59)*F(5,13))

def rank(A,S):
    B={}
    for i in S:
        x=sum(1<<j for j in A[i] if j not in S)
        while x:
            if x.bit_length() in B:x^=B[x.bit_length()]
            else:
                B[x.bit_length()]=x
                break
    return len(B)
pairs=list(combinations(range(4),2))
for mask in range(64):
    A=[set() for _ in range(4)]
    for t,(i,j) in enumerate(pairs):
        if mask>>t&1:A[i].add(j); A[j].add(i)
    assert min(rank(A,S) for S in pairs)<=1
G=[{j for j in range(16) if abs(i//4-j//4)+abs(i%4-j%4)==1} for i in range(16)]
mr=[min(rank(G,S) for S in combinations(range(16),i)) for i in range(1,9)]
assert mr==[1,2,2,3,3,3,4,4]
print('all four-site graphs and 4x4 cuts through size 8:',mr)
# Validate the two-junction counting implication by enumeration of lengths.
for arms in product(range(3),repeat=3):
    if sum(arms)!=3:continue
    for adj in product(range(4),repeat=3):
        if any(b<t for b,t in zip(adj,arms)):continue
        U=[3+b-t for b,t in zip(adj,arms)]
        if max(U)<=5 and U.count(5)<=1:assert sum(3-b for b in adj)>=2

def solve(A,b):
    M=[list(map(F,r))+[F(v)] for r,v in zip(A,b)]
    for i in range(len(b)):
        assert M[i][i]
        M[i]=[v/M[i][i] for v in M[i]]
        for j in range(len(b)):
            if j!=i:M[j]=[v-M[j][i]*u for u,v in zip(M[i],M[j])]
    return [r[-1] for r in M]

C=2*80+2*48*F(9,7)+128+8+72*F(4,5)
def p(k):return 1-F(1,2**k)
fixed=4*C/(p(4)*p(3))**3
assert fixed==F(140056199168,40516875)
print('square',C,'fixed',fixed,float(fixed))
# joint law by expected visits to pre-bridge states, 2*i+j
A=[[F(i==j) for j in range(4)] for i in range(4)]
for i,j in product(range(2),repeat=2):
    A[2*(1-i)+j][2*i+j]-=F(1,2)
    for k in range(2): A[2*(1-i)+k][2*i+j]-=F(1+(j==k),12)
V=solve(A,[1,0,0,0])
D={(5-i,7-k):sum(V[2*i+j]*F(1+(j==k),12) for j in range(2)) for i,k in product(range(2),repeat=2)}
assert sum(D.values())==1 and sum(V)==4
assert sum(v for (x,y),v in D.items() if x==5)==F(4,7)
assert sum(v for (x,y),v in D.items() if y==7)==F(3,5)
print('entry visits',*V)
print('joint law',*(str(t)+'='+str(v) for t,v in D.items()))
def flex(g):
    W=defaultdict(F)
    for ((x,y),a),((u,v),b) in product(D.items(),repeat=2):
        for t in range(1,min(g,min(y,v)-1)+1):
            W[tuple(sorted(((x,y-t),(u,v-t))))]+=a*b*p(min(x,u))/2**t
    R=sum(W.values())
    def P(A,B):
        return p(min(A[0][0],B[0][0]))*p(min(A[0][1],B[0][1]))*p(min(A[1][0],B[1][0]))*p(min(A[1][1],B[1][1]))
    S=sum(a*b*max(P(x,y),P(x,y[::-1])) for (x,a),(y,b) in product(W.items(),repeat=2))/R**2
    ans=4*C/(R*S)
    print('limit',g,'types',len(W),'R',R,'S',S,'mean',ans,float(ans))
    return ans
U=min(flex(g) for g in (3,4,5,6))
print('reduction vs issue 4398 (%)',float(100*(1-U/F(1026722403316075069440,268951197382162549))))

# Independent two-stage balance with the failed arm preparations left explicit.
A=[[F(i==j) for j in range(8)] for i in range(8)]
for i,j in product(range(2),repeat=2):
    u=2*i+j
    A[2*(1-i)+j][u]-=F(1,2)
    A[4+u][u]-=F(1,2)
    A[4+2*i+1-j][4+u]-=F(1,2)
    A[2*(1-i)+j][4+u]-=F(1,4)
v=solve(A,[1]+[0]*7)
assert v[:4]==V and sum(v[4:])==4
assert {(5-i,7-j):v[4+2*i+j]/4 for i,j in product(range(2),repeat=2)}==D
assert (v[5]+v[7])/2==F(4,5)
print('extension-phase visits',*v[4:])

# Graph identities using sets of edges. All surviving leaf counts are included.
def e(a,b):return frozenset([a,b])
def nb(G,x):return {z for p in G if x in p for z in p if z!=x}
def delete(G,*L):return {p for p in G if p.isdisjoint(L)}
def lc(G,x):return G^{e(a,b) for a,b in combinations(nb(G,x),2)}
def fuse(G,a,b):
    return delete(G,a,b)|{e(a,v) for v in (nb(G,a)^nb(G,b))-{a,b}}
def leaves(x,n):return {e(x,(x,i)) for i in range(n)}
for x,y in D:
    rem=leaves('a',x)|leaves('b',x)|leaves('d',y)
    G=rem|{e('a','r'),e('b','r'),e('d','c'),e('c','z')}
    assert delete(G,'r','z')==rem|{e('d','c')}
    G=fuse(G,'r','z')
    for v in 'rcr':G=lc(G,v)
    assert delete(G,'r')==rem|{e(s,t) for s in 'ab' for t in 'cd'}
G_GRID=[{j for j in range(16) if abs(i//4-j//4)+abs(i%4-j%4)==1} for i in range(16)]
base=set()
for a,b,c,d in [(1,4,0,5),(2,7,3,6),(13,8,12,9),(14,11,15,10)]:
    base.update(e(s,t) for s in (a,b) for t in (c,d))
for x,y in [(1,2),(5,6),(13,14),(9,10)]+[(i,i+4) for i in range(4,8)]:
    assert e(x,y) not in base
    H=base|{e(x,'X'),e(y,'Y')}
    assert delete(H,'X','Y')==base
    assert delete(lc(fuse(H,'X','Y'),'X'),'X')==base|{e(x,y)}
    base.add(e(x,y))
assert base=={e(i,j) for i,A in enumerate(G_GRID) for j in A}
print('variable-reserve motifs and final 24 edges OK')
