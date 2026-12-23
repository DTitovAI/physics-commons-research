"""Finite inverse examples, exact arithmetic. No extra dependencies."""
from fractions import Fraction as F
from itertools import product
from math import comb


def dot(x,y):return sum(a*b for a,b in zip(x,y))
def transpose(a):return list(zip(*a))
def mul(a,b):return [[dot(x,y) for y in transpose(b)] for x in a]
def mv(a,v):return [dot(x,v) for x in a]
def eye(d):return [[int(i==j) for j in range(d)] for i in range(d)]
def add(V):return [sum(row) for row in zip(*V)]
def rank(A):
    m=[list(map(F,u)) for u in A]
    r=0
    for j in range(len(m[0])):
        t=next((i for i in range(r,len(m)) if m[i][j]),None)
        if t is None:continue
        m[t],m[r]=m[r],m[t]
        m[r]=[x/m[r][j] for x in m[r]]
        for i in range(r+1,len(m)):
            v=m[i][j]
            m[i]=[x-v*y for x,y in zip(m[i],m[r])]
        r+=1
    return r


def copy_algebra():
    # Four orthogonal data strings and three local four-letter records.
    # Vector equality for site r and 0. State normalization is common.
    rows=[]
    for r in (1,2):
        eq={}
        for k in range(4):
            for loc,sign in ((0,-1),(r,1)):
                for a in range(4):
                    word=[k]*4
                    word[loc+1]=a
                    row=eq.setdefault(tuple(word),[0]*48)
                    row[16*loc+4*a+k]+=sign
        rows+=list(eq.values())
    assert rank(rows)==44
    for j in range(4):
        assert not any(mv(rows,[int(i%16==5*j) for i in range(48)]))
    print('common local algebra: 48 unknowns, 44 independent constraints, 4 atoms')


def powers():
    # Discover local axes from all repeated product sectors of a two-block spin family.
    # Uniform traceless one-site terms x X + y Y + z Z. A flip contributes x +/- i y.
    eq=[]
    for k in range(4):
        for block in range(2):
            for comp in range(2):
                eq.append([int(l==3*block+comp) for l in range(6)])
    assert 6-rank(eq)==2
    # N>=2 makes all one-spin excursions distinct. Surviving axes are Z in each block.
    states=list(product([-1,1],repeat=2))
    def evolve(x):return (-x[1],x[0])
    later=[evolve(x) for x in states]
    gram=mul(transpose(states),states)
    assert gram==[[4,0],[0,4]]
    C=[[F(a,4) for a in row] for row in mul(transpose(later),states)]
    assert C==[[0,-1],[1,0]]
    words=[]
    for x in states:
        w=[x]
        for _ in range(7):w.append(evolve(w[-1]))
        assert all(mv(C,a)==list(b) for a,b in zip(w,w[1:]))
        words.append(w)
    print('axes recovered: 2. One step trains the quarter turn, six subsequent steps pass')
    # Terminal phase alternative: all phases give the same individual marginals.
    # Walsh code on one site after preparation of a GHZ state of four labels.
    w=[[(-1)**(a*b+c*d) for a,c in states01] for b,d in states01]
    assert mul(w,transpose(w))==[[4*k for k in row] for row in eye(4)]
    assert all([F(x*x,4) for x in row]==[F(1,4)]*4 for row in w)
    print('decoherent Walsh alternatives: every single-fragment distribution identical')


states01=list(product(range(2),repeat=2))
def trap():
    # V=P+ tensor I + P- tensor NOT. Records are copied after V is undone.
    V=[[F(int(y==t)+(-1)**(x+s)*int(y!=t),2) for s,t in states01] for x,y in states01]
    assert mul(V,V)==eye(4)
    children=[[F(x,2) for x in col] for col in transpose(V)]
    def cut(v,bit,y):
        return [a*int(w[bit]==y) for a,w in zip(v,states01)]
    for y in (0,1):
        joint=add([c for c,w in zip(children,states01) if w[1]==y])
        assert joint==cut(joint,1,y)
        assert dot(joint,joint)==F(1,2)
    d=0
    for x,y in states01:
        child=children[2*x+y]
        parent=add(children[2*x:2*x+2])
        hist=cut(parent,1,y)
        delta=[a-b for a,b in zip(hist,child)]
        d+=dot(delta,delta)
        # Schmidt coefficient matrix for both single-qubit marginal supports.
        assert child[0]*child[3]-child[1]*child[2]!=0
        assert cut(mv(V,parent),0,x)==mv(V,parent)
    for y in (0,1):
        D=[[sum(c[2*x+i]*c[2*x+j] for c,w in zip(children,states01)
                if w[1]==y for x in (0,1)) for j in (0,1)] for i in (0,1)]
        assert D==[[F(1,4),0],[0,F(1,4)]]
    print('false labeling: minimum local child leakage 1/2')
    assert d==1
    print('false two-time labeling: all isolated marginals pass, stacked squared defect',d)


def noisy():
    # 4 histories of interest, alphabet has 5^2 cells per time in the fine design.
    # In the axis example the only uncertain block is an unbiased spin block.
    # Use even N=256, bins of width 1/2. Count both ties as potential failures.
    N=256
    fail=F(2*sum(comb(N,i) for i in range(3*N//8+1)),2**N)
    # 0 and +-1/2 and +-1 centers. Bound all unions by orthogonal label sectors.
    assert fail< F(1,10000)
    for K in (2,4,8):
        miss=4*K*fail
        assert miss<F(1,100)
        print('noisy blocks, times',K,'upper lost mass in millionths',-((-10**6*miss)//1))
    # N=4096: Hoeffding on one unbiased block, e > 8/3
    alpha=2*F(3,8)**128
    K=8
    # (sqrt(K alpha)+sqrt(4 K 25^K alpha))^2 <= 2 K alpha (1+4*25^K)
    delta2=2*K*alpha*(1+4*25**K)
    assert delta2<F(1,10**38) and 4*K*alpha<F(1,10**50)
    print('N=4096, 8 samples: uniform event norm < 1e-19, lost weight < 1e-50')


if __name__=='__main__':
    copy_algebra()
    powers()
    trap()
    noisy()
    print('finite checks passed')
