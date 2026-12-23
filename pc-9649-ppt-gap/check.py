"""Finite exact controls for the PPT gap test. Python 3.9+, standard library."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import comb, factorial, prod

def pair(x,y):
    return tuple(sorted(zip(x,y)))

def gamma(f):
    return tuple(sorted((2*(i//2)+j%2,2*(j//2)+i%2) for i,j in f))

def twirl_check(n):
    abc = range(4)
    words = list(product(abc,repeat=n))
    c = Counter(pair(x,y) for x in words for y in words)
    assert len(c)==comb(n+15,15)
    # Hermitian Gaussian integer matrix, from the rank-one vector below.
    v=[1,1j,-2,3j]
    def coeff(f):
        return prod(v[i]*v[j].conjugate() for i,j in f)
    for x,y in product(words,repeat=2):
        f=pair(x,y)
        assert gamma(gamma(f))==f and c[gamma(f)]==c[f]
        assert coeff(gamma(f))==prod(v[2*(i//2)+j%2]*v[2*(j//2)+i%2].conjugate()
                                     for i,j in zip(x,y))
    # Independent evaluations of the Gram pencil, with exact integer-valued
    # real and imaginary parts far below the double exact-integer limit.
    if n<=3:
        tab=defaultdict(complex)
        for x,y,z in product(words,repeat=3):
            tab[pair(x,z),pair(y,z)] += coeff(pair(x,y))
        out=defaultdict(complex)
        for a in combinations_with_replacement(product(abc,repeat=3),n):
            t=factorial(n)//prod(factorial(m) for m in Counter(a).values())
            x,y,z=zip(*a)
            out[pair(x,z),pair(y,z)] += t*coeff(pair(x,y))
        assert out==tab
        for (i,j),a in out.items():
            assert a==out[j,i].conjugate()
    print('n',n,'orbit sums',len(c),'transpose passed', 'Gram counts passed' if n<=3 else 'transpose only')

def negative_sector():
    # On two pairs X=swap has positive restriction to symmetric vectors.
    # Z=I-swap gives Tr(Z^* X Z)<0. Evaluate in the full algebra.
    ws=list(product(range(4),repeat=2))
    sw=lambda x: x[::-1]
    def z(x,y):
        return int(x==y)-int(sw(x)==y)
    assert sum(z(x,y)*z(sw(x),y) for x,y in product(ws,repeat=2))==-24
    print('omitted antisymmetric block control: -24')

def bell(n):
    M=2**n
    u=F(1,8*n)
    x=u/(M*M-1)
    y=(1-u-x)/M
    assert 0<=x<=y
    assert M*M*y+x*M==(1-u)*M
    for sign in [-1,1]:
        assert abs(x+sign*y)==y+sign*x
    beta=(1-u)/M
    t=(1-u)*M
    assert t*beta==(1-u)**2 and 1-2*u<=t*beta<1
    assert (1-u) <= 1 and F(1,2)*u<1
    # Coarse entropy overhead h(2u)+h(u)+u <= 2+u <=3
    assert 4*n*u==F(1,2) and 2+u<=3
    # With J=32 and q=2, the strict comparison first passes at n=6.
    assert ((32<2**n) and (32*t*beta < 2**n)) == (n>=6)

def flags():
    # Local flags distinguish Bell and product. Measure exact binomial
    # tails at sample sizes with an integer-width typical interval.
    for n in (32,64,128):
        tail=sum(F(comb(n,k),2**n) for k in range(n+1) if abs(2*k-n)>n//4)
        if n>32:
            assert tail<prev
        prev=tail
        print('flagged Bell p=1/2, n',n,'tail times 1e6 floored:',(tail*1000000)//1)

def strict():
    v=F(1,2**20)
    A=11*v/10
    assert 0<A<F(9,2) and v<A*(1-A/9)
    assert 18/A<2**25 and 20*v-2*v-A*27/2>3*v
    assert -(1-2*v)/2<0
    print('prior #4221 strict example: gap lower estimate > 3/2^20')

def qutrit_check():
    # Integer matrices a=4A, b=4B and h=2H, with row numbering 00,01,...,22.
    def unit(i,j):return [[int((r,s)==(i,j)) for s in range(9)] for r in range(9)]
    def outer(*pairs):
        v=dict(pairs)
        return [[v.get(i,0)*v.get(j,0) for j in range(9)] for i in range(9)]
    def add(*mat):
        return [[sum(t) for t in zip(*rows)] for rows in zip(*mat)]
    def scale(x,m):return [[x*t for t in r] for r in m]
    def pt(m):
        return [[m[3*(i//3)+j%3][3*(j//3)+i%3] for j in range(9)] for i in range(9)]
    def square(m):
        return [[sum(x*y for x,y in zip(r,c)) for c in zip(*m)] for r in m]
    a=add(scale(2,unit(0,0)),outer((4,1),(8,1)))
    b=add(outer((1,1),(3,-1)),outer((2,1),(6,-1)))
    for m in [a,b]:
        assert square(m)==scale(2,m) and sum(m[i][i] for i in range(9))==4
        for i,j in product(range(3),repeat=2):
            target=(2,1,1)[i]*int(i==j)
            assert sum(m[3*i+v][3*j+v] for v in range(3))==target
            assert sum(m[3*v+i][3*v+j] for v in range(3))==target
    assert pt(a)[5][7]==1 and pt(a)[5][5]==pt(a)[7][7]==0
    proj=add(*(unit(i,i) for i in (1,2,3,6)))
    off=add(unit(0,4),unit(0,8),unit(4,0),unit(8,0))
    assert pt(b)==add(proj,scale(-1,off))
    assert square(off)==add(scale(2,unit(0,0)),outer((4,1),(8,1)))
    h=add(proj,unit(0,0),outer((4,1),(8,1)))
    assert add(h,scale(-1,pt(b)))==outer((0,1),(4,1),(8,1))
    assert add(h,pt(b))==add(scale(2,proj),outer((0,1),(4,-1),(8,-1)))
    assert square(pt(h))==add(*(unit(i,i) for i in range(9)))
    # exact pairs (r,s) mean r+s*sqrt(2)
    def times(x,y):
        a,b=x
        c,d=y
        return (a*c+2*b*d,a*d+b*c)
    g=(1,F(1,2))
    v=(2,-1)  # (1+c)/2 where c=3-2sqrt(2)
    assert times(g,v)==(1,0)
    assert times((-2,2),(0,F(1,2)))==v
    assert 3**2>2*2**2 and 2**2<2*2**2  # 0<c<1
    assert add(proj,off)==pt(add(outer((1,1),(3,1)),outer((2,1),(6,1))))
    print('qutrit pair: identical spectra and both marginals, NPT blocks, support majorant and test norm verified')


if __name__=='__main__':
    assert __debug__
    for n in range(1,5):
        twirl_check(n)
    negative_sector()
    for n in range(1,129):
        bell(n)
    print('128 Bell block checks passed')
    flags()
    strict()
    qutrit_check()
    print('finite checks passed')
