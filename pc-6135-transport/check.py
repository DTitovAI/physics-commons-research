"""Exact checks for the planar comparison. No external packages."""
from fractions import Fraction as F
from itertools import product
from math import cos, sin, log, hypot, pi, exp

def frac(x):
    return x - (x.numerator // x.denominator)

def saw(x):
    return frac(x)-F(1,2) if frac(x) else F(0)

def tri(x,y):
    # Within a unit lattice parallelogram. Exclude the vertex case.
    a,b=frac(x),frac(y)
    assert a or b
    return F(1,2) if a*b==0 or a+b==1 else F(a+b<1)

def integrate(m,n):
    # Direct geometric integration with a nonconstant cutoff f(t)=t.
    knots={F(0),F(1)}
    for k in (m,n,m+n):
        knots.update(F(j,abs(k)) for j in range(1,abs(k)))
    knots=sorted(knots)
    i0=i1=F(0)
    for a,b in zip(knots,knots[1:]):
        t=(a+b)/2
        x,y=t*m,t*n
        c=tri(x,y)
        assert c==F(1,2)-saw(x)-saw(y)+saw(x+y)
        assert c+tri(-x,-y)==1
        i0+=c*(b-a)
        i1+=c*(b-a)*t
    assert i0==F(1,2)
    # Integral of t B(k t) is 1/(12 k) for a nonzero integer k.
    def j(k):return F(1,12*k) if k else F(0)
    assert i1==F(1,4)-j(m)-j(n)+j(m+n)
    return i1

def tensor():
    # Triangular coordinates x=u+v/2 and y=sqrt(3)*v/2.
    xx=yy=xy=P=F(0)
    for u,v in product(range(-20,21),repeat=2):
        r=u*u+u*v+v*v
        if not (0<r<=256):continue
        x,y=F(2*u+v,2),F(v,2)
        w=F((r-29)**2,1+r**3)  # test value of psi'(r^0.5)/r^0.5
        xx+=w*x*x/4
        yy+=w*3*y*y/4
        xy+=w*x*y/4
        P+=w*r
    assert xx==yy==P/8 and xy==0 and xx!=P/4

def continuum():
    number=0
    for n in range(1,7):
        # Finite-cell analogue with a ring convolution and an arbitrary hole.
        for mask in range(1<<n):
            D=[i for i in range(n) if (mask>>i)&1]
            off=set(range(n))-set(D)
            w=[F(2*i-1,3) for i in range(n//2+1)]
            def kernel(i,j):return w[min((i-j)%n,(j-i)%n)]
            I=sum(kernel(0,k) for k in range(n))
            a=F(7,6)
            b=[a+F((-1)**i,i+4) for i in range(n)]
            left=sum(b[i]*b[j]*kernel(i,j) for i,j in product(D,repeat=2))-a*I*sum(b[i] for i in D)
            right=a*I*sum(b[i]-a for i in D)+sum((b[i]-a)*(b[j]-a)*kernel(i,j) for i,j in product(D,repeat=2))
            right-=a*sum((2*b[i]-a)*kernel(i,j) for i in D for j in off)
            assert left==right
            number+=1
    return number

def square():
    # Count points leaving an integer square and verify the exact area formula.
    count=0
    for R in range(1,10):
        for x,y in product(range(-R-2,R+3),repeat=2):
            true=sum(not(0<=i+x<R and 0<=j+y<R) for i,j in product(range(R),repeat=2))
            assert true==R*R-max(R-abs(x),0)*max(R-abs(y),0)
            count+=1
    return count

def tail_test():
    # Diagnostic for positive logarithmic mean, separate from the exact proof.
    def radial(R):
        return log(R/3)+2*(sin(log(R))-sin(log(3)))
    for k in (1,2,10):
        assert abs(radial(3*exp(2*pi*k))-2*pi*k)<1e-11
    for R in (32,64,128,256):
        total=0
        for x in range(0,R+1):
            for y in range(0,R+1):
                r=hypot(x,y)
                if not (3<=r<=R):continue
                total+=(1+(x!=0))*(1+(y!=0))*(x+y)*(1+2*cos(log(r)))/r**3
        print("square-lattice truncation diagnostic, R =",R,"sum minus radial term = %.6f"%(total-8*radial(R)))

if __name__=="__main__":
    count=edges=unequal=0
    for i,j in product(range(-17,18),repeat=2):
        if not (i or j):continue
        count+=1
        edges+=int(not i or not j or not (i+j))
        unequal+=int(integrate(i,j)!=F(1,4))
    assert unequal>0
    print("orientation tests:",count,"whole-edge cases:",edges,"nonzero weighted corrections:",unequal)
    tensor()
    print("pressure tensor factor 1/8 verified")
    print("continuum identity with cutouts:",continuum())
    print("square departure counts:",square())
    print("exact tests passed")
    tail_test()
