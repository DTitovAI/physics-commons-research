"""Exact homology checks and separate arithmetic and input checks. Run with -I."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from construction import CSP,one_edge,arithmetic,cloud,read_public_input
from itertools import product
from math import gcd
import numpy as np

def cliques(D,t):
    """Enumerate from distances alone."""
    nxt=[set(j for j in range(i+1,len(D)) if D[i,j]<=t) for i in range(len(D))]
    out={}
    def visit(s,free):
        out.setdefault(len(s)-1,[]).append(s)
        for v in sorted(free):visit(s+(v,),free&nxt[v])
    visit((),set(range(len(D))))
    return out

def rank(K,j,drop=None):
    """Rank over Q of boundary j, optionally with certain rows removed."""
    if j<=0:return 0
    piv={}
    ids={s:i for i,s in enumerate(K.get(j-1,[])) if not drop or s not in drop}
    for s in K.get(j,[]):
        col={}
        for h in range(len(s)):
            r=s[:h]+s[h+1:]
            if r in ids:col[ids[r]]=1-2*(h%2)
        while col:
            last=max(col)
            if last not in piv:
                piv[last]=col
                break
            b=piv[last]
            p,q=b[last],col[last]
            col={i:v for i in col.keys()|b.keys() if (v:=p*col.get(i,0)-q*b.get(i,0))}
            if col:
                g=gcd(*col.values())
                if g>1:col={i:v//g for i,v in col.items()}
    return len(piv)

def check_case(c,sel,tags=()):
    D,r,s,d=one_edge(c,sel,tags)
    assert np.array_equal(D,D.T) and not np.diag(D).any()
    assert (D==s).sum()==2
    A=B=0
    for z in product(*(range(t) for t in c.size)):
        if not c.good(z):continue
        A+=1
        if all(z[i] in values for i,values in sel.items()):B+=1
    X,Y=cliques(D,r),cliques(D,s)
    for K in (X,Y):
        R=[rank(K,j) for j in range(max(K)+2)]
        for j in range(max(K)+1):
            assert len(K[j])-R[j]-R[j+1]==(1 if j==0 else A if j==d else 0)
    # Rank of the projected boundary gives the dimension outside C_d(X).
    image=len(X[d])-rank(X,d)-rank(Y,d+1)+rank(Y,d+1,set(X[d]))
    assert image==A-B,(A,B,image)
    return A,B,image

def topology():
    tests=[]
    for mask in range(16):
        c=CSP()
        c.var();c.var()
        c.allow(0,1,[(a,b) for a,b in product(range(2),repeat=2) if mask>>(2*a+b)&1])
        for values in (set(),{0},{1},{0,1}):
            tests.append(check_case(c,{0:values},[(0,1),(1,0)]))
    for seed in range(12):
        c=CSP()
        for _ in range(3):c.var()
        for i,j in ((0,1),(1,2),(0,2)):
            c.allow(i,j,[(a,b) for a,b in product(range(2),repeat=2)
                         if (2*a+b+(i+1)*seed+j)%5!=0])
        tests.append(check_case(c,{0:{seed%2},2:{1}}))
    assert (1,1,0) in tests and (1,0,1) in tests and (4,2,2) in tests
    print('Exact boundary matrices over Q:',len(tests),'one-edge filtrations, all endpoint and image ranks OK')
    print('Examples (both endpoint ranks, killed, persistent):',(1,1,0),(1,0,1),(4,2,2))

def arithmetic_checks():
    tested=0
    for h,prime in [(6,2),(15,3),(21,3),(35,5),(77,7)]:
        m=h.bit_length()
        C=arithmetic(h)
        # Find the factor witnesses by a small exhaustive scan, with no use of prime.
        pairs=[(a,b) for a in range(2**m) for b in range(2**m)
               if C.good(C.evaluate(a,b))]
        assert pairs==[(prime,h//prime)]
        a,b=pairs[0]
        flags=[]
        for t in range(2**m):
            z=C.evaluate(a,b,t)
            assert C.good(z) and z[C.output]==int(t<a)
            flags.append(z[C.output])
        assert sum(flags)==prime
        number=0
        for j in range(m):
            bit=arithmetic(h,j)
            z=bit.evaluate(a,b)
            assert bit.good(z)
            number+=z[bit.output]<<j
        assert number==prime
        print('circuit checks, h=%d: endpoints %d, predicted rank %d, reconstructed from bits %d'
               %(h,2**m,sum(flags),number))
        tested+=2**(2*m)
    print('Factor input pairs checked:',tested)

def shuffled():
    rng=np.random.default_rng(358)
    for h,j in [(6,None),(15,2)]:
        D,r,s,d=cloud(h,j)
        order=rng.permutation(len(D))
        assert read_public_input(D[np.ix_(order,order)],r,j is not None)==(h,j)
        assert np.count_nonzero(D==s)==2
        assert int(D.max())==r+2 and r==len(D)*10
        print('Permuted explicit metric',len(D),'points, degree',d,'decoded public data',h,j)
if __name__=='__main__':
    assert __debug__
    topology()
    arithmetic_checks()
    shuffled()
    print('No expansion of the high-dimensional arithmetic complexes or quantum hardware run.')
