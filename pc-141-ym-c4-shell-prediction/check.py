"""Finite cross-checks for the shell and time laws. Python 3 standard library."""
from math import pi, sin, sqrt, asinh, exp
from fractions import Fraction as Q
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

def inv(word):
    return [-x for x in reversed(word)]

def reduce_word(w):
    stack = []
    for x in w:
        if stack and stack[-1] == -x:
            stack.pop()
        else:
            stack.append(x)
    return stack

def geometry():
    faces = []
    for i,s in ((1,-1),(2,1),(3,-1)):
        a,b = [x for x in (1,2,3) if x != i]
        w = [a,b,-a,-b]
        faces.extend([w if s > 0 else inv(w), [i]+(w if s < 0 else inv(w))+[-i]])
    good = [p for p in permutations(range(6))
            if not reduce_word(sum((faces[i] for i in p), []))]
    assert (0,3,4,1,2,5) in good and len(good)==6
    assert tuple(range(6)) not in good
    for l in (5, 10, 100, 10**5):
        signs = (3,-1,-3,1)
        c = (l,3*l+1,-l-1,-3*l-2)
        assert sum(signs)==0 and sum(s*x for s,x in zip(signs,c))==0
        assert sum(s*(x+Q(1,2))**2 for s,x in zip(signs,c))==0
        assert sum(s*x for s,x in zip(signs,(l,3*l,-l-1,-3*l-1)))!=0
    print("Cube: 6 of 720 orders cancel. Signed reflection offsets and negative controls passed.")

def axial(t, n):
    # Integrate the time frequency analytically, retaining two spatial frequencies.
    # k_i = z_i/t, even in each coordinate.
    dz = min(t*pi,65.0)/n
    terms = [4*sin((j+0.5)*dz/(2*t))**2 for j in range(n)]
    s = 0.0
    for x in terms:
        for y in terms:
            z = x+y
            s += sqrt(z/(z+4))*exp(-2*t*asinh(sqrt(z)/2))
    return s*t*dz**2/pi**2

def time_filter():
    vs = []
    for t in (8,16,32,64):
        w = axial(t,512)
        v = axial(t,1024)
        assert abs(w-v)<0.00002
        vs.append(v)
        print("Lattice Maxwell quadrature t=%d, t^3 K(t) = %.5f"%(t,v))
    assert abs(vs[-1] - 1/(2*pi))<0.0002
    assert abs((vs[-1]/vs[-2])**2 / 64 - 1/64)<0.0001

def scalar_identity():
    # Independent sign check for 2 D Y - D Z on a circle, conditioning on a parameter.
    for b in (1,7,27):
        for a in (-1.3,0.4,1.9):
            lhs = rhs = wrong = total = 0.0
            for i in range(512):
                x = 2*pi*i/512
                z = sqrt(b)*sin(x)
                y = sin(2*x)+a
                from math import cos
                dy = 2*cos(2*x)/sqrt(b)
                dz = cos(x)
                w = exp(b*(cos(x)-1))
                lhs += w*y*y
                rhs += w*((y-z)**2+2*dy-dz)
                wrong += w*((y-z)**2+2*dy)
                total += w
            assert abs(lhs-rhs)<1.e-11*total and abs(lhs-wrong)>0.4*total
    print("Nine circle integrations passed. Omitting the differentiated score failed each time.")

def ball(R):
    # Integer vertices inside |x-(1/2,0,0)| < R. Fold the left half by odd symmetry.
    xs = [(i,j,k) for i in range(1,R+1) for j in range(1-R,R)
          for k in range(1-R,R) if (2*i-1)**2+4*(j*j+k*k)<4*R*R]
    ind = {x:h for h,x in enumerate(xs)}
    nbr,diag = [],[]
    for i,j,k in xs:
        ns=[ind[y] for y in ((i-1,j,k),(i+1,j,k),(i,j-1,k),(i,j+1,k),(i,j,k-1),(i,j,k+1)) if y in ind]
        nbr.append(ns)
        diag.append(len(ns)+2*(i==1))
    def times(v):
        return [d*x-sum(v[j] for j in ns) for d,x,ns in zip(diag,v,nbr)]
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    # Conjugate gradients only propose a trial potential.
    n = len(xs)
    h = ind[(1,0,0)]
    e = [0]*n
    e[h]=1
    v = [0.0]*n
    p=e[:]
    r=e[:]
    norm=1.0
    for _ in range(20*R):
        y=times(p)
        alpha=norm/dot(y,p)
        v=[x+alpha*u for x,u in zip(v,p)]
        r=[x-alpha*u for x,u in zip(r,y)]
        new=dot(r,r)
        if new < 1.e-26:
            break
        p=[x+(new/norm)*u for x,u in zip(r,p)]
        norm=new
    # All final intervals are rational. Each vertex reaches the penalty face
    # along its fixed (j,k) column in at most R-1 steps. Thus H >= R^(-2) I.
    scale=10**15
    a=[round(x*scale) for x in v]
    y=times(a)
    residual=[x*scale-z for x,z in zip(e,y)]
    lo=2*Q(2*a[h]*scale-dot(a,y),scale**2)
    hi=lo+2*Q(R**2*dot(residual,residual),scale**2)
    lo=(lo-Q(1,3))*R**3
    hi=(hi-Q(1,3))*R**3
    assert lo>0 and 0<=hi-lo<Q(1,10**12)
    # Display rounded-out endpoints, no floating point certificate.
    m=10**8
    a0=(lo*m).__floor__()
    a1=(hi*m).__ceil__()
    print("Gaussian ball R=%d, %d vertices, scaled linear prediction variance in [%d,%d]/10^8"%(R,2*n,a0,a1))
    return lo,hi

def constants():
    # Volume-normalized Maxwell covariance in units of 1/pi.
    for a,c in product((1,2,3,7),repeat=2):
        v=Q(2,3)*Q(3,4*max(a,c)**3)
        assert v==min(Q(1,2*a**3),Q(1,2*c**3))
    for N in (2,3):
        d=N*N-1
        v=Q(1,2)
        # E[|Z|^4] = 3d + d(d-1) for a standard real Gaussian.
        coeff=(3*d+d*(d-1)-d*d)*v*v/4
        assert coeff==Q(d,8)
        assert Q(1,2**3)**2==Q(1,64)
        print("SU(%d) coefficient for A in units of 1/pi^2: %s"%(N,coeff))

if __name__=='__main__':
    geometry()
    scalar_identity()
    constants()
    for radius in (3,6,12,18):
        ball(radius)
    time_filter()

