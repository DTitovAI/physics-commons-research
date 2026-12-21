"""Finite consistency checks, with no external libraries."""
from collections import defaultdict
from math import sin,cos,pi,sqrt
from itertools import product

def add(out,i,j,x):
    out[i,j]+=x
def sparse(coef):
    return {k:x for k,x in coef.items() if x}
def prod(X,Y):
    rows=defaultdict(list)
    for (j,k),v in Y.items():
        rows[j].append((k,v))
    out=defaultdict(int)
    for (i,j),u in X.items():
        for k,v in rows[j]:add(out,i,k,u*v)
    return sparse(out)
def ad(X,Y):
    t=defaultdict(int,prod(X,Y))
    for (i,j),v in prod(Y,X).items():add(t,i,j,-v)
    return sparse(t)
def bit(x,i):
    return (x>>i)&1 if i>=0 else 0
def pop(x):
    return bin(x).count("1")
def phase(x):
    return (-1)**pop(x&(x>>1))
def lift(X,V):
    # Occupation basis, already conjugated by the two-site phase circuit
    t=defaultdict(int)
    for x in range(1<<V):
        for (i,j),v in X.items():
            if not bit(x,j):continue
            y=x^(1<<j)
            if bit(y,i):continue
            z=y^(1<<i)
            parity=pop(x% (1<<j))+pop(y% (1<<i))
            add(t,z,x,v*((-1)**parity)*phase(x)*phase(z))
    return sparse(t)
def chamber(V):
    C=range(1<<V)
    initial=sum(1<<x for x in range(1,V,2))
    K={(x,x):pop(x^initial) for x in C if x!=initial}
    H={}
    for x in C:
        for j in range(V-1):
            if bit(x,j)!=bit(x,j+1):
                y=x^(3<<j)
                H[y,x]=(-1)**(bit(x,j-1)+bit(x,j+2))
    h={(i,j):1 for i in range(V) for j in range(V) if abs(i-j)==1}
    assert H==lift(h,V)
    assert sum(v*v for (y,x),v in H.items() if x==initial)==V-1
    assert 2*sum(v*v for v in H.values())==(V-1)*(1<<V)
    a={(i,i):(-1)**i for i in range(V)}
    b=dict(K)
    for k in range(V**2+1):
        lifted=defaultdict(int,lift(a,V))
        if k==0:
            for x in C:add(lifted,x,x,V//2)
        assert b==sparse(lifted)
        assert all(pop(x^y)<=2 for x,y in b)
        a=ad(h,a)
        b=ad(H,b)
    print('sites',V,'exact nested commutators through',V**2,'maximum bit changes <= 2')
for V in (2,4,6):
    chamber(V)

# Reduction of exponent vectors modulo the prime cyclotomic polynomial.
# In this case each positive mode uses a disjoint pair of nonzero residues.
# Use their signed indices as exact frequency labels for a fourth moment.
for p in (3,5,7,11,17,31,61):
    m=(p-1)//2
    a={(k*(p+1)//2 * sign)%p for k in range(1,m+1) for sign in (-1,1)}
    assert a==set(range(1,p))
    values=list(range(1,p))
    def label(k):
        return k if k<=m else k-p
    def sine(x,k):
        return sqrt(2/p)*sin(pi*k*x/p)
    for k in values:
        for x in values:
            assert abs(sine(x-1,k)+sine(x+1,k)-2*cos(pi*k/p)*sine(x,k))<1e-12
    # Coefficients of U_xy squared after grouping by total frequency.
    worst=0
    for x in values:
        for y in range(x,min(p,x+3)):
            vec={label(k):sine(x,k)*sine(y,k) for k in values}
            freq=defaultdict(float)
            for i,j in product(vec,repeat=2):
                key=() if i==-j else (min(i,j),max(i,j))
                freq[key]+=vec[i]*vec[j]
            fourth=sum(u*u for u in freq.values())
            assert fourth<=(m+3*m*(m-1))*(4/p)**4+1e-12
            worst=max(worst,fourth)
    print('p',p,'max p^2 times entry fourth moment, distances 0-2',round(p*p*worst,7))
print('Finite consistency checks passed.')
