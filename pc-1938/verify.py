"""PC-1938. Exact bounds on both torus integrals, three gap bounds, one power floor."""
from fractions import Fraction as F
from math import factorial

def atan_inv_bounds(q):
    # Consecutive partial sums of atan(1/q) bracket the answer.
    a=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(20))
    return a,a+F(1,41*q**41)
def pi_bounds():
    a,b=atan_inv_bounds(5)
    c,d=atan_inv_bounds(239)
    lo,hi=16*a-4*d,16*b-4*c
    assert F(314,100)<lo<hi<F(22,7)
    return lo,hi

def upper_cos(n,B):
    lo,hi=pi_bounds()
    pi0=F(3141592653589793,10**15)
    assert pi0<lo and hi-pi0<F(1,10**15)
    # Taylor at zero to order 26 with a derivative bound on the remaining term.
    err=F(22,7)**27/factorial(27)+F(1,10**15)
    out=[]
    for j in range(n+1):
        x=pi0*j/n
        poly=sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(14))
        val=(poly+err)*B
        out.append(min(B,-(-val.numerator//val.denominator)))
    assert out[0]==B and min(out)>=-B and out[-1]+B<=1
    return out

def integrals(n=128):
    B=10**10
    a=upper_cos(n,B)
    # Symmetry bounds the two-sided error at all nodes.
    assert all(0<=a[j]+a[n-j]<=2 for j in range(n+1))
    s=p=0
    weights=[1]+[2]*(n-1)+[1]
    for j,x in enumerate(a):
        for l,y in enumerate(a):
            two=(9*B-5*x)*(B-y)*5
            for h in range(l+1):
                z=a[h]
                w=(1 if l==h else 2)*weights[j]*weights[l]*weights[h]
                S=x+y+z
                # 5*B**2 times H=6/5*S**2+4/5*sumcos2-3 with scaled cosines
                H=6*S*S+4*(x*x+y*y+z*z)-15*B*B
                # 375*B**2 times 1/25 + (57/125*S - 4/25*H)/3
                s+=w*max(0,15*B**2+57*B*S-4*H)
                p+=w*max(0,54*B**3-two*(B-z))
    tail=F(22,7)**2/(4*n*n)
    upS=F(s,375*B**2*(2*n)**3)+tail+F(6,B)
    upP=F(p,45*B**3*(2*n)**3)+tail
    def ceil9(x):return -((-x*10**9)//1)
    for tag,x in [('face',upS),('corner',upP)]:
        print(tag,'upper bound in billionths',ceil9(x))
    assert upS<F(113,1000)
    assert upP<F(62,100)

def vector_constants():
    from itertools import product
    # Orthogonal rational basis (1,-1,0), (1,1,-2) of the transverse plane.
    w=((1,-1,0),(1,1,-2))
    for signs in product([-1,1],repeat=3):
        diag=[F(5,3)-sum(signs)+2*j for j in signs]
        A,B,C=(sum(diag[j]*w[i][j]*w[l][j] for j in range(3))
               for i,l in [(0,0),(0,1),(1,1)])
        assert A>=0 and C>=0 and A*C>=B*B
    assert F(5,3)/3==F(5,9)
    t=F(2,25);p=F(1384,10000)
    L=(1+F(2,9))+F(12,5)*(1+F(2,15))
    assert L*t*t+F(113,1000)<p
    r=p-F(1,25)
    assert r>L*t*t
    assert (2*t)**2*F(77,25)*(F(1,8)-3*r*r)<r*r
    assert 1-2*t*F(17,5)==F(57,125)
    assert (F(57,125)+F(4,25)*(4+F(24,5)))/3<1
    print('8 transverse Walsh blocks positive semidefinite after subtraction from 5/3')
    print('face diagonal cost',L*t*t,'phase-box radius lower bound',r)

def trial_identities():
    """Compare the face estimates against convolution of vector plane waves.
    Gaussian integers scaled by a common factor give exact complex coefficients.
    In the test represent complex numbers by pairs of rational numbers.
    """
    from itertools import product
    def axis(i,w=1):return tuple(w*int(i==j) for j in range(3))
    def add(u,v,k=1):return tuple(a+k*b for a,b in zip(u,v))
    def dot(u,v):return sum(a*b for a,b in zip(u,v))
    def tr(q,v):return add(v,q,-F(dot(q,v),dot(q,q)))
    def neg(u):return tuple(-x for x in u)
    def times(k,x):return (k*x[0],k*x[1])
    def conj(x):return (x[0],-x[1])
    def sum2(qs):
        a=b=0
        for x,y in qs:a+=x;b+=y
        return a,b
    # Coefficients of a real 3D trigonometric polynomial in shifted coordinates.
    # Small harmonics keep the multiplier between 0 and 1.
    zero=(0,0,0)
    raw={zero:(F(1,2),0)}
    for t,n in enumerate(product(range(-2,3),repeat=3)):
        if n>zero:
            raw[n]=(F(t%7-3,2000),F(t%11-5,2000))
            raw[neg(n)]=conj(raw[n])
    assert sum(abs(a)+abs(b) for k,(a,b) in raw.items() if k!=zero)<F(1,2)
    def G(p):return raw[p]
    def form(u,v):
        return sum2(times(dot(a,b),G(tuple(t//2 for t in add(p,q,-1))))
                    for p,a in u.items() for q,b in v.items())
    N=0
    for i in range(3):
        js=[j for j in range(3) if j!=i]
        coords=list(product(js,[1,-1]))
        def fields(l,s):
            k=axis(i,s)
            z={k:axis(l)}
            w={axis(i,3*s):axis(l)}
            for j,h in product(js,[1,-1]):
                q=add(k,axis(j,2*h))
                w[q]=tr(q,axis(l))
            assert all(dot(q,v)==0 for q,v in [*z.items(),*w.items()])
            assert sum(dot(v,v) for v in w.values())==F(17,5)
            return z,w
        for l,s in coords:
            z,w=fields(l,s)
            p={j:(F(1,5) if j==l else 1) for j in js}
            r=G(axis(i))[0]+2*sum(p[j]*G(axis(j))[0] for j in js)
            h=sum2([G(axis(i,2))]+[times(p[j],G(add(axis(i),axis(j,k)))) for j,k in product(js,[1,-1])])
            for m,t in coords:
                y,v=fields(m,t)
                cross=sum2([form(w,y),form(z,v)])
                # Scalar weights on the two shells are checked separately.
                for length,val in [(9,1),(5,F(12,5))]:
                    assert sum(dot(u,v[q]) for q,u in w.items() if q in v and dot(q,q)==length)==(val if (l,s)==(m,t) else 0)
                expected= (0,0) if l!=m else ((2*r,0) if s==t else times(2,h if s>0 else conj(h)))
                assert cross==expected
                assert form(z,y)==((0,0) if l!=m else G(zero if s==t else axis(i,s)))
                N+=1
    print('Exact complex Fourier matrix entries checked',N)

def gap(c,g):
    # eps_max/eps_min = 1+c. Target simultaneous gap ratio is (2+g)/(2-g).
    R=((2+g)/(2-g))**2
    s=F(31,60)
    def x(f):return (1+c*(F(1384,10000)+F(24,25)*f))/(3*R)-1
    def d(f):return (8-3*x(f))/11
    def residual(f):
        l=F(6,5)*(f-s)
        return c*d(f)*l-x(f)*(d(f)+c*(1-l))
    assert x(s)<0 and x(F(1))>0 and d(F(1))>0
    A=(residual(F(1))+residual(F(-1)))/2-residual(F(0))
    B=(residual(F(1))-residual(F(-1)))/2
    C=residual(F(0))
    assert A>0 and 4*A*C-B*B>0
    assert residual(-B/(2*A))==C-B*B/(4*A)
    print('contrast',1+c,'gap cap',g,'quadratic min',C-B*B/(4*A))
    print('quadratic A B C',A,B,C)
def kerr():
    # Unit frequency and diameter, volume <=1, chi=(1+i)/10, gamma=1+i/10.
    lo,hi=pi_bounds()
    root=F(1732,1000)
    assert root**2<3
    a=1-F(1,10)/root
    b=10*(1/root-F(1,10))
    assert a>0 and b>0
    K2=F(11,6)**2/(4*lo)
    assert a*a>K2*F(13,10)**4
    assert F(2,100)*b<F(32,100)**2
    assert 9*F(101,100)<F(303,100)**2
    power=F(1,20)*(F(98,100)/F(303,100))**4
    assert power>F(1,2000)
    print('Kerr example, incoming power strictly above',power,'> 1/2000')
if __name__=='__main__':
    assert __debug__
    integrals()
    vector_constants()
    trial_identities()
    gap(F(151,50),F(0))
    gap(F(16,5),F(1,50))
    gap(F(4),F(1,10))
    kerr()
