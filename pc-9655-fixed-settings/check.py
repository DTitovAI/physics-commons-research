"""Exact small checks for the all-copy proof. No optimizer or probability tolerance."""
from fractions import Fraction as F
from itertools import product
from math import comb

# The interval obstruction is a Boolean sum of fixed-context terms.
def interval():
    for a,b,x,y in product((0,1),repeat=4):
        u=a*y+b*(1-y)
        l=(a+b-1)*x
        assert l<=a*b<=u and u-l in (0,1)
    # PR box with a xor b = xy, tilted with uniform noise
    for t in (F(1), F(3,4), F(1,2)):
        def joint(a,b,x,y):
            return (1-t)/4+t*int((a^b)==x*y)/2
        def masses(y,z):
            return [joint(1,z,x,y) for x in (0,1)]
        lo=sum(max(F(0),sum(masses(0,z))-F(1,2))for z in (0,1))
        hi=sum(min(masses(1,z))for z in (0,1))
        assert hi-lo==(1-2*t)/2
        print('visibility',t,'upper minus lower',hi-lo)

# Averaging the two CHSH halves at two deterministic histories. Evaluate
# against signed off-diagonal perturbations invisible to same settings.
def orbit():
    O=list(product((-1,1),repeat=4))
    def half(w):
        a,b,c,d=w
        return (2-a*c-a*d-b*c+b*d)//4
    assert set(map(half,O))=={0,1}
    mul=lambda x,y: tuple(a*b for a,b in zip(x,y))
    for x,y in product(O,repeat=2):
        r=sum(half(mul(g,x))*half(mul(g,y))for g in O)
        a,b,c,d=mul(x,y)
        assert r==4+(a+b)*(c+d)
    print('CHSH permutation sum: all 256 entries')

# Independently sum over all selector functions on four words. H is an
# intentionally non-product symmetric matrix, indexed by (word,history).
def selector():
    words=list(product((0,1),repeat=2))
    sign=[(-1)**sum(w)for w in words]
    H=lambda i,j:(i+3)*(j+3)%17-7+int(i==j)
    def value(f):
        return sum(H(i,j)*x*y for i,x in enumerate(f) for j,y in enumerate(f))
    coeffs=[(1,-1),(1,0)]
    signs=[(1,-1),(1,1)]
    v=[tuple(sum(a*g[j] for a,g in zip(row,signs))for j in range(2))for row in coeffs]
    R=2
    def labels(row,s):
        z=[]
        for i,x in enumerate(row):
            z.extend([tuple(int(signs[i][j]*s*x>0)for j in range(2))]*abs(x)*2)
        z.extend([(0,0),(1,1)]*(R-sum(map(abs,row))))
        assert len(z)==2*R
        return z
    result=F(0)
    for row,g in product(coeffs,(-1,1)):
        options=[labels(row,g*t) for t in sign]
        for f in product(*options):
            result+=F(4*value(sum(f,())),len(v)*2*(2*R)**len(words))
    target=F(0)
    for i,j in product(range(8),repeat=2):
        a,x=divmod(i,2)
        b,y=divmod(j,2)
        W=F(sum(row[x]*row[y] for row in v),len(v)*R**2)
        M=F(sum((1 if x==y else 1-abs(row[0]))for row in coeffs),len(v))
        target+=H(i,j)*(1+W*sign[a]*sign[b]+(M-W)*int(a==b))
    assert result==target
    print('selector identity',target)

# Coefficient by coefficient for deliberately unrelated mixed moments.
def domination():
    e=F(1,4)
    delta=F(1,100)
    A,C=1+4*e,1+2*e
    k=1
    while not (A**(-k)+(1+delta)*(C/A)**k<delta): k+=1
    coeff=[]
    for j in range(k+1):
        x=comb(k,j)*A**(k-j)*4**j
        y=comb(k,j)*C**(k-j)*2**j
        assert y <= (C/A)**k*x
        coeff.append(int(j==0)-delta*x+(1+delta)*y)
    assert max(coeff)<0
    print('example amplification k',k,'largest polynomial coefficient',max(coeff))
if __name__=='__main__':
    interval()
    orbit()
    selector()
    domination()

def finite():
    for k in (1,2):
        r=2**(2*k-1)
        h=2*r*r
        H=[[1-2*(bin(i&j).count('1')%2) for j in range(h)] for i in range(h)]
        assert all(sum(x*y for x,y in zip(a,b))==h*(i==j)
                   for i,a in enumerate(H) for j,b in enumerate(H))
        assert h>r*r
        for t in (1,r):
            rows=[(i*3+1)%h for i in range(t)]
            for i,x in enumerate(rows):
                for y in range(h):
                    for a,b in product((-1,1),repeat=2):
                        law=F(0)
                        for s in range(r):
                            law+=F(int(b==a*H[x][y]),2*r) if s==i else F(1,4*r)
                        assert law==F(r+a*b*H[x][y],4*r)
        print('copy cutoff',k,'settings',h,'restricted laws verified')
if __name__=='__main__':
    finite()
