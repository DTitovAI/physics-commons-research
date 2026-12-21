"""Exact finite stress tests of particular steps, using Python 3."""
from itertools import product, combinations
from fractions import Fraction

def unit(i,j,n=2):
    return tuple(int((a,b)==(i,j)) for a in range(n) for b in range(n))

def mul(a,b,n=2):
    return tuple(sum(a[n*i+k]*b[n*k+j] for k in range(n))
                 for i in range(n) for j in range(n))

def basis(rows):
    p={}
    for v in rows:
        v=list(map(Fraction,v))
        for j,r in sorted(p.items()):
            if v[j]:
                c=v[j]
                v=[x-c*y for x,y in zip(v,r)]
        if any(v):
            j=next(i for i,x in enumerate(v) if x)
            p[j]=tuple(x/v[j] for x in v)
    return tuple(p.values())

def dim(rows):
    return len(basis(rows))

def det(x):
    return x[0]*x[3]-x[1]*x[2]

def minor_test():
    # With a concrete oblique change on both sides the W pencil has
    # discriminant zero, while the two-colour split pencil has two roots.
    I=(1,0,0,1)
    W=(I,unit(1,0))
    Z=(unit(0,0),unit(1,1))
    count=0
    for a,b in product(GL,repeat=2):
        for s in [W,Z]:
            x,y=[mul(a,mul(v,b)) for v in s]
            mixed=det(tuple(i+j for i,j in zip(x,y)))-det(x)-det(y)
            discr=mixed**2-4*det(x)*det(y)
            assert discr==(0 if s==W else (det(a)*det(b))**2)
        count+=1
    print('Independent left and right changes of bases:',count)

def link_test():
    # Test compressed inclusion for coordinate chunks and also
    # the dual-number algebra. V g U means its linear span.
    e=[unit(i,j) for i,j in product(range(2),repeat=2)]
    samples=[s for m in (2,3,4) for s in combinations(e,m)
             if {e[0],e[3]}<=set(s) or {e[1],e[2]}<=set(s)]
    dual=((1,0,0,1),e[2])
    samples.append(dual)
    tally={}
    for U,V in product(samples,repeat=2):
        if len(U)!=len(V): continue
        good=[g for g in GL if dim(mul(v,mul(g,u)) for v,u in product(V,U))==len(U)]
        full=(dim(good)==4)
        if full:
            assert len(U)!=3 and dual not in (U,V)
        if U==V==dual:
            assert dim(good)==3
            assert all(g[1]==0 for g in good)
        key=(len(U),full)
        tally[key]=tally.get(key,0)+1
    assert tally.get((2,True),0)>0 and tally.get((4,True),0)>0
    print('Pairs by (compressed dimension, gap spans all):',sorted(tally.items()))

def lift_test():
    # A two-step bottleneck. An individual product has rank one
    # but no uncompressed row or column may be silently deleted.
    n=3
    L=[unit(i,0,n) for i in range(n)]
    R=[unit(0,i,n) for i in range(n)]
    full=[mul(x,y,n) for x,y in product(L,R)]
    assert dim(full)==9 and dim(mul(y,x,n) for x,y in product(L,R))==1
    assert dim([v[:n] for v in R])==dim([v[::n] for v in L])==n
    # The span from two colours must contain no mixed units.
    # A spectator multiplicity of two must pass identically.
    def inflate(a):
        return tuple(a[(i//2)*4+j//2]*int(i%2==j%2)
                     for i in range(8) for j in range(8))
    labels=(0,0,0,3)
    col=[inflate(unit(i,labels[i],4)) for i in range(4)]
    row=[inflate(unit(labels[i],i,4)) for i in range(4)]
    core=[inflate(unit(i,i,4)) for i in (0,3)]
    got=[mul(x,mul(a,y,8),8) for x,a,y in product(col,core,row)]
    expected=[inflate(unit(i,j,4)) for i,j in product(range(4),repeat=2)
              if labels[i]==labels[j]]
    assert dim(got)==dim(expected)==dim(got+expected)==10
    print('Individual bottleneck rank 1, lifted dimension',dim(full))
    print('Two colours and spectator multiplicity 2, dimension',dim(got))

def zero_test():
    # Adjacent colour filters may annihilate a word. Zero words
    # are excluded when taking the minimum positive through-rank.
    z=[unit(0,0),unit(1,1)]
    D=(1,0,0,1)
    counts=[]
    for r in range(1,10):
        n=0
        for word in product(z,repeat=r):
            a=D
            for b in word: a=mul(b,a)
            n+=int(any(a))
        counts.append(n)
    assert counts==[2]*9
    print('Nonzero colour words for lengths 1 through 9:',counts)

GL=[g for g in product((-1,0,1),repeat=4) if det(g)]
if __name__=='__main__':
    minor_test()
    link_test()
    lift_test()
    zero_test()
