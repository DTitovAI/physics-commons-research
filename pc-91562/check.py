"""Exact checks of constants and both obstructions in proof.md. Python 3, standard library."""
from fractions import Fraction as F
from itertools import product

def constants():
    assert 3**12>2**19
    assert F(5,6)**2 < F(19,20)**7
    assert (F(19,20)*216-125)**2 > 22**2*11
    # 19 sqrt(19)+2 < 19 sqrt(20), by squaring once and comparing
    assert (19**2-4)**2>76**2*19
    assert F(19,20)>F(4,5)
    print("exact endpoint and exponent tests passed")

# ring Z[sqrt(2),sqrt(3),omega], omega^2 = -1-omega
# bit 0 toggles sqrt(2), bit 1 sqrt(3), bit 2 omega
def elt(n,i=0):
    return tuple(n if j==i else 0 for j in range(8))
def add(*terms):
    return tuple(map(sum,zip(*terms)))
def scale(c,x):
    return tuple(c*a for a in x)
def mul(u,v):
    r=[0]*8
    for i,a in enumerate(u):
        for j,b in enumerate(v):
            c=a*b*(2 if i&j&1 else 1)*(3 if i&j&2 else 1)
            if i&j&4:
                r[i^j]-=c
                r[(i^j)|4]-=c
            else:
                r[i^j]+=c
    return tuple(r)
def pole():
    w=elt(1,4)
    assert mul(mul(w,w),w)==elt(1)
    # multiply the state by sqrt(12)
    amps={(0,0,0,0):elt(1,2)}
    phases=[w,mul(w,w),elt(1)]
    for i in range(3):
        amps[(0,)+tuple(int(k!=i) for k in range(3))]=elt(1)
        amps[(1,)+tuple(int(k==i) for k in range(3))]=mul(elt(1,1),phases[i])
    for i in range(3):
        def det(t):
            v={}
            for a,j,k in product(range(2),repeat=3):
                def raw(l):
                    bits=[j,k]
                    bits.insert(i,l)
                    return amps.get((a,*bits),elt(0))
                v[a,2*j+k]=add(raw(0),scale(t,raw(1)))
            def Q(a,b):
                return add(*(scale(c,mul(v[a,l],v[b,3-l])) for l,c in enumerate([1,-1,-1,1])))
            return add(mul(Q(0,0),Q(1,1)),scale(-1,mul(Q(0,1),Q(1,0))))
        # A quartic constant on five arguments is constant.
        expected=scale(-8,mul(elt(1,2),mul(phases[i],phases[i])))
        assert all(det(t)==expected for t in range(5))
    # R_i^2 = 4*8*sqrt(3)/144, hence sum of squares > 1
    assert (3*4*8)**2*3>144**2
    print("three conditional quartics, exact coefficients via five values each")

def budget():
    c=F(1,2)
    X=[[F(3,4),0,0,c],[0,c,0,0],[0,0,c,0],[c,0,0,0]]
    assert X[0][0]+X[3][3]==1-F(1,4)
    assert X[0][0]*X[3][3]-X[0][3]**2==-F(1,4)
    b=F(9,4)
    D=F(3,4)
    assert 2-b<=0
    for i in range(2):
        for t in range(5):
            def m(a,h):
                def idx(k,j):
                    return 2*k+j if i==0 else 2*j+k
                return sum(X[idx(k,a)][idx(l,h)]*t**(k+l) for k,l in product(range(2),repeat=2))
            assert m(0,0)*m(1,1)-m(0,1)*m(1,0)==F(3,8)
    assert 4*F(3,2)**3>(b*D**2)**2
    print("both contractions and strict failure of the auxiliary local estimate")

if __name__=="__main__":
    constants()
    pole()
    budget()
