"""Exhaustive finite checks. Run with python3 check.py. No third-party dependencies."""
from fractions import Fraction as Q
from itertools import product
from collections import deque, defaultdict
from math import comb

xy={'0':(0,0),'b':(0,1),'1':(1,0),'m':(1,1)}
def energy(s):
    x,y=zip(*(xy[a] for a in s))
    return sum(y)+sum(i!=j for i,j in zip(x,x[1:]+(0,)))
def bit(a):return xy[a][0]

def gates(s,control=False):
    return {i for i,a in enumerate(s) if a=='m' or (control and a=='b') or
            (a=='1' and (i==len(s)-1 or (i>0 and not bit(s[i-1]))))}

def moves(s,control=False):
    L=len(s)
    for i,a in enumerate(s):
        pairs=['bm'] if control else ['0b']
        if (not i or bit(s[i-1])) and (i==L-1 or not bit(s[i+1])):pairs.append('01')
        if i==L-1:pairs.append('1m')
        if (i and s[i-1]=='m') or (i<L-1 and s[i+1]=='m'):pairs.extend(['0b' if control else 'bm','1m'])
        for p in pairs:
            if a in p:yield s[:i]+p[1-p.index(a)]+s[i+1:]

def path(s):
    # Canonical forward segment until a gate is open
    if gates(s):return
    for i in range(len(s)):
        if s[i]=='1':continue
        for a in ('0','1') if s[i]=='b' else ('1',):
            t=s[:i]+a+s[i+1:]
            assert t in set(moves(s)) and energy(t)<=1+energy(s)
            yield s,t
            s=t
    assert s=='1'*len(s)

def controller(L):
    words=[''.join(x) for x in product('01bm',repeat=L)]
    s='0'*L
    assert [w for w in words if energy(w)==0]==[s]
    adj={w:set(moves(w)) for w in words}
    for w in words:
        assert all(w in adj[v] for v in adj[w])
        for v in adj[w]:
            assert sum(x!=y for a,b in zip(v,w) for x,y in zip(xy[a],xy[b]))==1
            assert abs(energy(w)-energy(v))<=2
    def reach(full):
        q=deque([s]);seen={s}
        while q:
            a=q.popleft()
            for u in adj[a]-seen:
                if full or not gates(u):seen.add(u);q.append(u)
        return seen
    assert len(reach(True))==len(words)
    closed=reach(False)
    assert closed=={w for w in words if not gates(w)}
    assert closed=={'1'*i+''.join(v) for i in range(L) for v in product('0b',repeat=L-i)}
    assert set().union(*(adj[w] for w in closed))-closed=={'1'*L}
    assert {w for w in closed if '1'*L in adj[w]}=={'1'*(L-1)+'0'}
    assert energy('1'*L)==1 and all(energy(w)==w.count('b')+int(w.startswith('1')) for w in closed)
    assert all(energy(w)>=1 for w in words if gates(w))
    # Same stabilizer Hamiltonian, altered local rules (Section 8).
    original=adj
    adj={w:set(moves(w,True)) for w in words}
    assert len(reach(True))==len(words)
    compact={w for w in words if not gates(w,True)}
    assert compact=={'1'*k+'0'*(L-k) for k in range(L)}
    assert {(w,v) for w in compact for v in adj[w]-compact}=={('1'*(L-1)+'0','1'*L)}
    assert all(w in adj[v] for w in words for v in adj[w])
    assert all(energy(w)>=1 for w in words if gates(w,True))
    adj=original
    x=Q(1,2);z=1+x
    wgt={w:x**energy(w) for w in words}
    mass=sum(wgt[w] for w in closed)
    assert mass==z**L+x*sum(z**k for k in range(1,L))==2*z**L-z
    loads=defaultdict(Q)
    for w in closed:
        for a,b in path(w):
            loads[a,b]+=wgt[w]/wgt[a]
    assert max(loads.values())<=(L+1)*z**L/x
    print('controller', L, 'all',len(words),'locked',len(closed),'exit edge 1','mass',mass,'max forward load',max(loads.values()))

def torus(L):
    # Horizontal = 0, vertical = 1. X steps on a dual line, Z on a primal line.
    def e(b,i,j):return (b,i%L,j%L)
    stars=[];plaquettes=[]
    for i,j in product(range(L),repeat=2):
        stars.append({e(0,i,j),e(0,i-1,j),e(1,i,j),e(1,i,j-1)})
        plaquettes.append({e(0,i,j),e(0,i,j+1),e(1,i,j),e(1,i+1,j)})
    def string(d,t,k):
        return [e(d,i,k) if (t=='Z')==(d==0) else e(d,k,i) for i in range(L)]
    assert all(len(a&b)%2==0 for a in stars for b in plaquettes)
    for d,t in product([0,1],'XZ'):
        cuts=[set(string(b,'X' if t=='Z' else 'Z',0)) for b in [0,1]]
        for k in range(L):
            path=string(d,t,k)
            assert [len(set(path)&s) for s in cuts]==[int(d==b) for b in [0,1]]
            support=set()
            for j,edge in enumerate(path):
                support.add(edge)
                checks=stars if t=='Z' else plaquettes
                assert sum(len(c&support)%2 for c in checks)==(0 if j==L-1 else 2)
    print('torus',L,'translated loops',4*L,'max violated checks 2')

def first_passage(L,control):
    # Exact killed backward equation at u=1/2.
    u=Q(1,2)
    K=['1'*k+''.join(v) for k in range(L) for v in product('0' if control else '0b',repeat=L-k)]
    N=len(K)
    A=[[Q(0)]*(N+1) for _ in K]
    for j,w in enumerate(K):
        A[j][-1]=Q(1)
        for v in moves(w,control):
            rate=min(Q(1),u**(energy(v)-energy(w)))
            A[j][j]+=rate
            if v in K:A[j][K.index(v)]-=rate
            else:assert v=='1'*L
    original=[row[:] for row in A]
    for i in range(N):
        d=A[i][i]
        assert d>0
        A[i]=[x/d for x in A[i]]
        for j in range(N):
            if j!=i and A[j][i]:
                A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    H=[x[-1] for x in A]
    assert all(sum(a*b for a,b in zip(row,H))==1 for row in original)
    # Summing the reversible equations cancels the internal currents.
    mass=sum(u**energy(w) for w in K)
    assert H[K.index('1'*(L-1)+'0')]==mass/u
    if control:assert H[0]==L/u+Q(L*(L-1),2)
    print('exit time',L,'compact' if control else 'decorated','zero start %.6f'%float(H[0]),'boundary',mass/u)

def exponent_test():
    for L in range(3,8):controller(L)
    for L in [3,4,6,9]:torus(L)
    for L in [3,4,5]:
        for compact in [False,True]:first_passage(L,compact)
    # cap for sum of all starting weights folded onto a gate
    for L in range(2,51):
        for u in [Q(1,10),Q(1,2),Q(1)]:
            z=1+u
            assert z**L+u*sum(z**i for i in range(1,L))<=(L+1)*z**L
            assert sum(Q(comb(L,k))*u**k for k in range(L+1))==z**L
    print('counting and one-qubit transition checks passed')

if __name__=='__main__':exponent_test()
