"""Certify a measure for the relaxation. It is not a point configuration."""
from bounds import F, U, out, exp_upper, pi_check, lattice, shells
from itertools import product, combinations_with_replacement
from math import isqrt, factorial
from pathlib import Path
from collections import defaultdict
from functools import lru_cache

Q=28
D=10**17
I=range(Q//2+1)
def fold(v):
    return min(v%Q,(-v)%Q)
def key(v):
    return tuple(sorted(map(fold,v)))
def multiplicity(i):
    return 2 if 0<2*i<Q else 1

def cosines():
    def mach(q,n):
        return sum(F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n))
    p=16*mach(5,16)-4*mach(239,7)
    assert F(16,5**33)+F(4,239**15)<F(1,10**21)
    assert p<4 and F(4**49,factorial(49))<F(1,10**21)
    # Truncate toward zero. The error is less than 2/D in each entry.
    c=[]
    for i in I:
        x=2*p*i/Q
        t=sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(25))
        c.append(int(t*D))
    assert all(abs(v)<=D for v in c)
    return [[c[fold(i*j)] for i in I] for j in I]

def witness():
    u=list(map(int,Path(__file__).with_name('grid.txt').read_text().split()))
    keys=list(combinations_with_replacement(I,3))
    assert len(keys)==len(u) and min(u)>=0
    a=dict(zip(keys,u))
    w={(i,j,k):a[key((i,j,k))]*multiplicity(i)*multiplicity(j)*multiplicity(k)
       for i,j,k in product(I,repeat=3)}
    mass=sum(w.values())
    c=cosines()
    # Apply the three unnormalized cosine sums successively.
    for step in range(3):
        w={(i,j,k):sum(c[i][l]*w[l,j,k] for l in I) for i,j,k in product(I,repeat=3)}
        w={(j,k,i):v for (i,j,k),v in w.items()}
    d=isqrt(Q*D**2)
    # Intervals enclose D^3 times (Q sqrt(Q) Id + unnormalized DFT)u.
    L={}; H={}
    for v in keys:
        L[v]=w[v]+(Q*d*a[v]-6*mass)*D**2
        H[v]=w[v]+(Q*(d+1)*a[v]+6*mass)*D**2
    assert min(L.values())>0
    O=(0,0,0)
    short=sum(L[key(v)] for v in product(range(-6,7),repeat=3)
              if 0<sum(i*i for i in v)<=35)
    assert F(35,Q)**3<2 and short>5*H[O]
    print('positive weights, origin normalized, ordered short mass > 5')
    return {k:out(F(v,L[O]),True) for k,v in H.items()}

def grid_energies(w):
    hist=defaultdict(F)
    for v in product(range(-19,20),repeat=3):
        n=sum(j*j for j in v)
        if n:
            hist[n]+=w[key(v)]
    c=F('3.14159265358')/Q
    assert c>F(1,10)
    start=(24*20**2+2)*exp_upper(F(40))
    assert 2*start<F(2,10**12)
    # A common upper bound for the nonnegative correction at the two ends.
    ans=[]
    for t in (F(0),F(3,4)):
        total=F(2,10**12)
        for n,wt in hist.items():
            x=n*c
            if x>=40:
                total+=wt*exp_upper(F(40))
            else:
                total+=out(wt*exp_upper(x)*(U(F(3,4)-t,x)[1]+U(F(3,4)+t,x)[1])/2,True)
        ans.append(out(total,True))
    return ans

@lru_cache(None)
def exp_lower(x):
    v=sum(x**j/factorial(j) for j in range(81))
    assert x<30
    return out(1/(v+2*x**81/factorial(81)),False)

def lattice_lower(t):
    root=F('1.2599210498')
    assert root**3<2
    ans=F(0)
    for col,(h,c) in enumerate([(t,F('3.14159265360')/root**2),
                                 (-t,F('3.14159265360')/(2*root))]):
        for v in product(range(-4,5),repeat=3):
            if not any(v):
                continue
            if col==0 and sum(v)%2:
                continue
            if col==1 and len({i%2 for i in v})!=1:
                continue
            x=out(c*sum(j*j for j in v),True)
            if x<30:
                ans+=out(exp_lower(x)*U(F(3,4)+h,x)[0]/2,False)
    return ans

def obstruction():
    pi_check()
    u,v=grid_energies(witness())
    print('witness upper endpoints',str(u),str(v))
    assert v>u
    def chord(t):
        return u+(v-u)*(4*t/3)**2
    layers=shells()
    gaps=[]
    # Each t in [0,3/4] lies in a cell starting at j/32.
    for j in range(24):
        l=F(j,32); h=F(j+1,32)
        for sign in (1,-1):
            lo=lattice_lower(sign*l)
            prev=lattice(sign*(l-F(1,32)),layers)
            gaps.extend([lo-chord(l),2*lo-prev-chord(h)])
    print('uniform forced gap lower vs both lattices',str(min(gaps)),flush=True)
    assert min(gaps)>F('0.00286')
    print('PASS finite Fourier obstruction')

if __name__=='__main__':
    assert __debug__
    obstruction()
