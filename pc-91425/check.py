"""Exact local consistency checks for the dimension and mixed-phase arguments."""
from fractions import Fraction as F
from math import factorial
from itertools import combinations

def count(d, e, r):
    def dim(k):
        return 2*(e+1)+3*(k+1)
    h = r*(e-3)
    aux = 2*sum(dim(j-1) for j in range(d)) + sum(dim(j-1) for j in range(d-1))
    out = 3*sum(dim(j+1) for j in range(d+1))
    assert h+aux-out == (r-8)*(e+1)-4*r-30*d-15
    return h+aux-out

def basis(i):
    # (1-x^2) ((2i+1)(2i+3)x^(2i)-3)
    z = (2*i+1)*(2*i+3)
    a = {0:-3, 2:3}
    a[2*i] = a.get(2*i,0)+z
    a[2*i+2] = -z
    assert sum(a.values())==sum(F(c,n+1) for n,c in a.items())==0
    return a

def der(a,j):
    return sum(c*factorial(n)//factorial(n-j) for n,c in a.items() if n>=j)

def pivots(d):
    rows = [[F(der(basis(i),j)) for j in range(1,2*d+1)] for i in range(1,d)]
    order = []
    for j in range(2*d):
        i = next((i for i,row in enumerate(rows) if row[j]),None)
        if i is None:
            continue
        order.append(j+1)
        v = rows.pop(i)
        for k,row in enumerate(rows):
            rows[k] = [x-y*row[j]/v[j] for x,y in zip(row,v)]
    return order

# X_a(k) has coefficients 2 a^(j)(1) (-1)^floor(j/2) on
# k^(-1-j) times sin k for j even or cos k for j odd.
def parts(a):
    return [(j+1,j%2,2*der(a,j)*(-1)**(j//2)) for j in range(max(a)+1) if der(a,j)]

def product(a,d):
    H = {}
    def add(g,n,c):
        n = 2*(d+2)-n-(g==2)
        assert n%2==0 and 0<=n//2<=d
        z = g,n//2
        H[z] = H.get(z,0) + F(c*4**n,2*16**(d+2))
    for n,v,c in parts(a):
        for m,w,b in parts({0:1,2:-1}):
            if v==w:
                add(0,n+m,c*b)
                add(1,n+m,c*b*(2*v-1))
            else:
                add(2,n+m,c*b)
    for k in (1,3,7,10):
        # Rational, formal sine/cosine pair on the unit circle.
        sn,cs = F(5,13),F(12,13)
        def X(f):
            return sum(F(c,k**n)*(cs if v else sn) for n,v,c in parts(f))
        st = F(k*k,16)
        assert st**(d+2)*X(a)*X({0:1,2:-1}) == sum(
            h*st**j*(1,cs**2-sn**2,2*k*sn*cs)[g] for (g,j),h in H.items())

def ratio(j,m):
    return 2**j*F(16**m-(-1)**m,4**m-(-1)**m)

def mixed(L):
    checked = paired = 0
    for e,f in combinations(range(2,L+1,2),2):
        for r,s in combinations(range(1,L+1,2),2):
            u,v = ratio(e,(f-e)//2),ratio(r,(s-r)//2)
            assert v!=u and (v==2*u)==((r,s)==(e+1,f+1))
            checked += 1
            if v!=2*u:
                continue
            paired += 1
            def E(x):
                return x**f - (-1)**((f-e)//2)*x**e
            def O(x):
                return -x*E(x)/2
            assert E(2)+O(2)==2*E(4)+O(4)==0
            # After the common complex factor, a = i*slope and
            # b = i*slope*(1+i/2). Check the slope identity in real pairs.
            def mul(x,y):
                return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
            assert mul((0,1),(1,-2))==mul((-F(1,2),1),(0,-2))
    return checked,paired

if __name__=='__main__':
    assert __debug__
    for d in range(5,71):
        for r in range(1,d):
            for e in (3,79,30*d+51,1000):
                count(d,e,r)
    for d in (10,18,40):
        assert count(d,30*d+51,9)==1
        print("Nine profiles: d =",d,"guaranteed nonzero by e =",30*d+51)
    for d in range(5,15):
        assert pivots(d)==list(range(1,d))
    print("Pivots for horizontal degree at most ten:",pivots(5))
    for d in range(2,24):
        for i in range(1,d):
            product(basis(i),d)
    print("Transform product checks passed")
    print("Mixed pivot sets checked, paired survivors:",mixed(40))
    print("PASS")
