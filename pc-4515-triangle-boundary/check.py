"""Exact counterexample and auxiliary algebra. No root solver or downloaded code."""
from fractions import Fraction as F
from itertools import product, permutations
from collections import defaultdict

P = [F(k,48) for k in (16,15,16,1)]
U = [F(1,3)]*3
A = [[1,0,1],[0,0,1],[0,0,0],[1,1,1]]
B = [[1,0,0,1],[1,1,0,1],[0,0,0,1]]
C = [[F(1,256),0,0,1],[0,F(31,225),1,0],[0,1,1,0],[1,0,0,0]]

def model():
    assert sum(P)==sum(U)==1
    dist = defaultdict(F)
    for i,j,k in product(range(4),range(4),range(3)):
        probs = A[j][k], B[k][i], C[i][j]
        assert all(0 <= x <= 1 for x in probs)
        for signs in product([-1,1],repeat=3):
            mass=P[i]*P[j]*U[k]
            for sign,p in zip(signs,probs):
                mass*=p if sign==-1 else (1-p)
            dist[signs]+=mass
    assert sum(dist.values())==1
    for signs,p0 in dist.items():
        assert all(dist[t]==p0 for t in permutations(signs))
        assert 6912*p0 == [706,1759,288,65][signs.count(-1)]
    p,q,r=[sum(v for signs,v in dist.items() if max(signs[:j]) < 0) for j in [1,2,3]]
    m=sum(i*v for (i,j,k),v in dist.items())
    s=sum(i*j*v for (i,j,k),v in dist.items())
    b=sum(i*j*k*v for (i,j,k),v in dist.items())
    assert (m,s,b)==(F(11,36),F(-319,1728),F(-943,1728))
    assert (p,q,r)==(F(25,72),F(353,6912),F(65,6912))
    print("48 hidden triples, all eight output masses, moments",m,s,b)
    return p,q,r,m,s,b

# Evaluate the mathematical tests (C4)-(C7) of da Silva,
# Pozas-Kerstjens and Parisio, arXiv:2503.16654v2.
def c7(x,y,z):
    # Coefficients in 1-z, increasing degree.
    c0 = (x**3*(48-6*x-515*x**2+1101*x**3-882*x**4+256*x**5)
          +x*y*(-48+48*x+280*x**2-467*x**3-71*x**4+504*x**5-256*x**6)
          +y**2*(48-224*x+220*x**2+298*x**3-598*x**4+212*x**5+64*x**6)
          +y**3*(64-200*x+82*x**2+218*x**3-184*x**4)
          +y**4*(26-39*x-7*x**2+30*x**3)+y**5*(1-3*x))
    c1 = -(x**2*(16-128*x+261*x**2-227*x**3+88*x**4)
           +y*(-16+80*x-300*x**3+428*x**4-232*x**5)
           +y**2*(-48+128*x-58*x**2-130*x**3+168*x**4)
           +y**3*(-32+68*x-36*x**2-40*x**3)+y**4*(-3+13*x))
    c2 = -2*(x**2*(30-65*x+43*x**2-18*x**3)
             +y*(-8+4*x+x**2+21*x**3+12*x**4)
             +y**2*(-2+17*x-43*x**2-2*x**3)+y**3*(-1+11*x))
    c3 = 2*(x-y)*(3*x-17*x**2+4*x**3+y+9*x*y)
    c4 = 2+x+9*x*x-2*x**3-3*y-7*x*y
    return sum(a*(1-z)**i for i,a in enumerate([c0,c1,c2,c3,c4,-1-x]))

def direct(m,s,b,exact=True):
    d=(1+s)**2-4*m*m
    assert d>0 and m*s-b>0
    if exact: assert m*s-b==F(30439,62208)
    assert (m*s-b)**2-(1-m)**2*d>0
    if exact: assert (m*s-b)**2-(1-m)**2*d==F(166099,1679616)
    assert m<F(1,3)
    c6=(2*(1+m)*b**3+27*(1-3*m+4*m*m+s-2*m*s)*(1-m+2*m**3+2*s-m*s+s*s)
        +54*m*b*(2-5*m+5*m*m+3*s-4*m*s+s*s)-9*b*b*(1-2*m-6*m*m+s+2*m*s))
    assert c6<0
    if exact: assert c6==F(-352876931,5804752896)<0
    assert m-s-b<F(29,27)
    h7=c7(m,s,b)
    print("C4 negative, C5 ineligible, C6",c6,"C7",h7)
    assert h7<0
    if exact: assert h7==F(-19875700005727,203119913336832)<0

def envelope(p,q,r,m,exact=True):
    a=1-p
    assert m==1-2*p>0 and a*a>p and q<a*p*p and q>0
    h=F(15,43)
    d=2*(r+p*p)-m*a+2*m*h
    t=2*d*h-m*h*h-3*q
    c=a*q-d*h*h
    if exact: assert (d,t,c)==(F(40667,148608),F(2243,4260096),F(1489837,39567771648))
    assert min(d,t,c)>0
    for H in range(4):  # polynomials of degree <=3
        assert (H-h)**2*(m*H+d)+t*H+c == m*H**3+(2*(r+p*p)-m*a)*H**2-3*q*H+a*q
    print("Entire D1 family excluded by positive cubic coefficients",d,t,c)

if __name__=="__main__":
    p,q,r,m,s,b=model()
    direct(m,s,b)
    envelope(p,q,r,m)
    scale=F(999,1000)
    Q=p*p+scale**2*(q-p*p)
    R=p**3+3*p*scale**2*(q-p*p)+scale**3*(r-3*p*q+2*p**3)
    print("Product-law contraction 999/1000, Q and R",Q,R)
    direct(m,1-4*p+4*Q,1-6*p+12*Q-8*R,False)
    envelope(p,Q,R,m,False)

    # Check that the auxiliary sources can change either sign of
    # each pair and of the triple, with no other cross-moments.
    for a,b,c,d in product([-1,1],repeat=4):
        values=[]
        for i,j,k,x,y,z in product([-1,1],repeat=6):
            A0=i+j+x*y
            B0=a*i+k+x*z
            C0=b*j+c*k+d*y*z
            values.append([A0,B0,C0,A0*B0,A0*C0,B0*C0,A0*B0*C0])
        assert list(map(sum,zip(*values)))==[64*v for v in (0,0,0,a,b,c,d)]
    print("16 moment sign choices for independent corrections verified")

    # One-variable version of (9)-(10). For G=X^2+j and d=3 the
    # relation is X^3=-2X/z^2, with a real root at zero.
    def prod(A,B):
        return [[sum(i*j for i,j in zip(row,col)) for col in zip(*B)] for row in A]
    def trace(A):
        return sum(row[i] for i,row in enumerate(A))
    def variations(seq):
        a=[s>0 for s in seq if s]
        return sum(i!=j for i,j in zip(a,a[1:]))
    def signature(A):
        (a,b,c),(d,e,f),(g,h,i)=A
        poly=[1,-trace(A),a*e-b*d+a*i-c*g+e*i-f*h,-a*(e*i-f*h)+b*(d*i-f*g)-c*(d*h-e*g)]
        return variations(poly)-variations([v*(-1)**k for k,v in enumerate(poly)])
    for z,j in product([F(1,5),F(1,100)],[0,1]):
        M=[[0,0,0],[1,0,-2/z**2],[0,1,0]]
        I=[[int(i==k) for k in range(3)] for i in range(3)]
        Mp=[I]
        for _ in range(4):
            Mp.append(prod(Mp[-1],M))
        H=[[(z-j)*I[i][k]-Mp[2][i][k] for k in range(3)] for i in range(3)]
        ans=sum(signature([[trace(prod(Mp[i+k],V)) for k in range(3)] for i in range(3)])
                for V in (H,prod(H,H)))
        assert ans == (2 if j==0 else 0)
    print("Toy trace test agrees for both feasible and infeasible targets")
