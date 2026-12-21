"""Finite checks for the two timing constructions. Python 3.9+ standard library."""
from fractions import Fraction as F
from math import isqrt, pi, sin, cos
from cmath import exp


def params(n, d, degree, eps):
    h = 0
    while F(256, 4**h) > eps:
        h += 1
    R = 1
    while R*R < 4*d*(4**h):
        R *= 2
    B = 4*n*d*R
    M = 1 << ((B-1).bit_length())
    N = 16*M*B**(degree-1)
    return h, R, B, M, N


def arctan(q, terms=90):
    # terms even, first omitted term positive
    assert terms%2 == 0
    a=sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(terms))
    return a, a+F(1,(2*terms+1)*q**(2*terms+1))


a,b=arctan(5)
c,d=arctan(239)
piL,piU=16*a-4*d,16*b-4*c
assert 3 < piL < piU < F(22,7)


def dyadic_gaps(rad, gaps, M, q, N, h):
    # All examples use nonnegative magnitudes of gaps from the largest root.
    # The targets 0 and 1/2 are invariant under sign reversal modulo one.
    bound=q+2*N
    bits=bound.bit_length()+h+12
    scale=1<<bits
    root=isqrt(rad*scale*scale)
    nums=[]
    for i,j in gaps:
        u=F(i*scale+j*root,scale)
        v=F(i*scale+j*(root+1),scale)
        lo,hi=min(u,v)/(2*M*piU),max(u,v)/(2*M*piL)
        assert lo>0
        num=int(lo*scale)
        assert hi-F(num,scale)<=F(1,4*(1<<h)*bound)
        nums.append(num)
    return scale,nums


def solve(n,rad,gaps,targets,degree,eps,after=0):
    # Exact interval-intersection scan for (4), skipping intervals at
    # which its first row fails. No trigonometric threshold decisions.
    h,R,B,M,N=params(n,len(gaps),degree,eps)
    q=int(after*M)
    den,nums=dyadic_gaps(rad,gaps,M,q,N,h)
    offsets=[z*(den//2) for z in targets]
    tol=3*den//(2*(1<<h))
    assert tol*2*(1<<h)==3*den
    f,offset=nums[0],offsets[0]
    a=((q+1)*f-offset-tol)//den
    zmax=((q+2*N-1)*f-offset+tol)//den
    for z in range(a,zmax+1):
        left=max(q+1,-((tol-offset-z*den)//f))
        right=min(q+2*N-1,(z*den+offset+tol)//f)
        for j in range(left,right+1):
            if all(abs((j*v-t+den//2)%den-den//2)<=tol for v,t in zip(nums,offsets)):
                # Section 5 with pi upper-bounded by 22/7.
                loss=16*F(22,7)**2/(4**h)
                assert loss < eps and j.bit_length()<=(q+2*N).bit_length()
                assert q<j<q+2*N
                # Independent diagnostic via path eigenvectors, with no use of
                # the input list of gap radicals or target shifts.
                angles=[pi*r/(n+1) for r in range(1,n+1)]
                prob=abs(sum(2*sin(x)*sin(n*x)*exp(2j*cos(x)*j/M)/(n+1)
                             for x in angles))**2
                assert prob>float(1-loss)
                print('P'+str(n),'eps',eps,'q',q,'t',F(j,M),'M',M,'N',N,
                      'path probability %.8f'%prob,'probability greater than',1-loss)
                return F(j,M)
    raise AssertionError("time missing")


def grouping():
    # Exact resonance stress test. Non-unit complex coefficients can be
    # grouped by real frequency after translation, before time averaging.
    R=8
    for signs in ((1,0),(1,1)):
        f={}
        for i in range(1,R):
            for j in range(1,R):
                w=i+2*j
                f[w]=f.get(w,0)+sin(pi*i/R)*sin(pi*j/R)*(-1)**(i*signs[0]+j*signs[1])
        q0=sum(x*x for x in f.values())
        h0=sum(q0-(-1)**b*sum(x*f.get(k+s,0) for k,x in f.items())
               for s,b in zip([1,2],signs))
        passed=h0<=2*(1-cos(pi/R))*q0+1e-11
        assert passed==(signs==(1,0))
        print('resonance (1,2) signs',signs,'mean loss estimate',passed)


def combine(a,b):
    x,y=a[0],b[0]
    return x+y, a[1]*b[1], (x*a[2]+y*a[1]*b[2])/(x+y)


def block(z,m):
    ans=(0,1,0)
    a=(1,z,1)
    while m:
        if m%2:
            ans=combine(ans,a)
        m//=2
        if m:
            a=combine(a,a)
    return ans[2]


def split_example():
    # Floating-point diagnostic only. Independently compare the final
    # index with an exact rational enclosure for the real phase.
    eps=F(1,4)
    h,R,B,M,N=params(2,1,1,eps)
    eta=2.0**(-h)
    f=[sin(pi*i/R) for i in range(1,R)]
    a={k:sum(f[i]*f[i+k] for i in range(len(f)-k)) for k in range(R-1)}
    def coeff(k):
        return a.get(abs(k),0.0)
    scores=[]
    for k in range(1-R,R):
        z=exp(-2j*k/M)
        y=coeff(k)-(coeff(k)-(coeff(k+1)+coeff(k-1))/2)/(8*eta*eta)
        scores.append((z,(-1)**k*y))
    def avg(u,x,v,y):
        return sum(c*(z**(N+u-v))*block(z,x)*block(z.conjugate(),y)
                   for z,c in scores).real
    u,x,v,y=0,N,0,N
    assert avg(u,x,v,y)>.4
    while x>1 or y>1:
        if x>=y:
            parts=[(u,x//2,v,y),(u+x//2,x-x//2,v,y)]
        else:
            parts=[(u,x,v,y//2),(u,x,v+y//2,y-y//2)]
        u,x,v,y=max(parts,key=lambda p:avg(*p))
    j=N+u-v
    assert 0<j<2*N and avg(u,x,v,y)>0
    k=int(F(j,M)/piL)
    assert k+F(1,2)-F(1,2**h)<F(j,M)/piU<=F(j,M)/piL<k+F(1,2)+F(1,2**h)
    print('P2 split-window example, final phase enclosed exactly, index valid')


def negative():
    # P8: theta_1-theta_2-theta_4=0 by the cosine addition formula,
    # and theta_(9-j)=-theta_j. Verify the relation symbolically by
    # reducing 2*cos(j*pi/9)=x^j+x^(-j) modulo Phi_18=x^6-x^3+1.
    w=[1,-1,0,-1,1,0,1,-1]
    a=[0]*18
    for j,u in enumerate(w,1):
        a[j]+=u
        a[-j]+=u
    for j in range(17,5,-1):
        a[j-3]+=a[j]
        a[j-6]-=a[j]
    assert not any(a[:6]) and sum(w)==0 and sum(w[1::2])%2==1
    print('P8 endpoint obstruction, negative-sign sum',sum(w[1::2]))


if __name__=='__main__':
    for n,rad,gaps,bits,deg in [
        (2,1,[(2,0)],[1],1),
        (3,2,[(0,1),(0,2)],[1,0],2),
        (4,5,[(1,0),(0,1),(1,1)],[1,0,1],2),
        (5,3,[(-1,1),(0,1),(1,1),(0,2)],[1,0,1,0],2)]:
        t=solve(n,rad,gaps,bits,deg,F(1,16))
        assert solve(n,rad,gaps,bits,deg,F(1,1024),t+1)>t
    grouping()
    split_example()
    negative()


def corner_check():
    """Exact check for opposite corners of P3 square P4 (Cartesian product).
    The gaps from the largest eigenvalue are a sqrt(2)+b+c sqrt(5).
    Path endpoint signs are (-1)^a and (-1)^b since the four pairs (b,c)
    in P4 order are (0,0),(1,0),(0,1),(1,1).
    """
    from fractions import Fraction as F
    from itertools import product
    from math import isqrt

    def arctan_box(d):
        x=F(1,d)
        lo=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(20))
        return lo,lo+x**41/41
    p,q=arctan_box(5)
    r,s=arctan_box(239)
    piL,piH=16*p-4*s,16*q-4*r
    def radical(d):
        v=10**22
        root=isqrt(d*v*v)
        return F(root,v),F(root+1,v)
    u,v=radical(2)
    w,z=radical(5)
    eps=F(1,1024)
    eta=F(1,512)
    R=4096
    assert 256*eta**2<=eps<256*(2*eta)**2
    assert (R//2)**2*eta**2<4*11<=R**2*eta**2
    B=4*12*11*R
    M=1<<(B-1).bit_length()
    t=F(138316813266,M)
    assert 0<t<32*B**3
    ds=[]
    for a,b,c in product(range(3),range(2),range(2)):
        m=14845*a+10497*b+23472*c
        assert m%2==(a+b)%2
        l=t*(a*u+b+c*w)-m*piH
        h=t*(a*v+b+c*z)-m*piL
        assert l<=h
        ds.append(max(-l,h))
    assert max(ds)<3*eta*piL
    delta=F(18,1000)
    assert max(ds)<delta
    lower=(1-delta**2/2)**2
    assert lower>1-eps and lower>F(99967,100000)
    print("P3 x P4, M",M,"t",t,"counter",len(ds))
    print("Max phase error bounded by",delta,"radians, probability >=",lower,"> 0.99967")
    print("Direct integer/rational arithmetic, supplied winding witness, not a runtime test.")


if __name__ == "__main__":
    corner_check()
