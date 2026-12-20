"""Independent disk, layer, shell and inertia diagnostics."""
from math import pi, sqrt, log, asin, hypot
from scipy.integrate import quad
from scipy.special import beta

a=sqrt(3)/2
b=sqrt(a/pi)
P=2*pi*b
def lost(u):
    if u>=2*b:return a
    return 2*b*b*asin(u/(2*b))+.5*u*sqrt(4*b*b-u*u)
def integral(f,x,y):
    return quad(f,x,y,epsabs=2.e-12,epsrel=2.e-12,limit=200)[0]
def kernel(r,s):
    if r>=1:return r**(-s)
    q=s/2
    return 1+q*(1-r*r)*(1+(q+1)/2*(1-r*r)*(1+(q+2)/3*(1-r*r)))
def cut(s,L):
    # Physical radii below one, logarithmic radii until no overlap, exact far tail.
    k=integral(lambda t:t*kernel(t,s)*L*lost(t/L),0,1)
    from math import exp
    k+=integral(lambda z:exp((2-s)*z)*L*lost(exp(z)/L),0,log(2*b*L))
    k+=a*L*(2*b*L)**(2-s)/(s-2)
    return 2*pi*k # P_W(LB) divided by L

# For s<3, integrate the homogeneous kernel by parts first.
for s in (2.125,2.5,2.9):
    c=pi*(2*b)**(4-s)/(s-2)*beta((3-s)/2,1.5)
    # The O(L) remainder is the bounded-core replacement.
    q=s/2
    moments=1/3+q*(1/3-1/5)+q*(q+1)/2*(1/3-2/5+1/7)+q*(q+1)*(q+2)/6*(1/3-3/5+3/7-1/9)
    residual=2*P*(moments-1/(3-s))
    r=[cut(s,L)-c*L**(3-s) for L in (16,64,256,1024)]
    assert abs(r[-1]-residual)<2.e-6
    print('s',s,'homogeneous coefficient',round(c,6),'residual/L',*[round(x,6) for x in r])

for s in (3.,3.5,5.):
    q=[cut(s,2**j) for j in (4,6,8,10,12)]
    slopes=[(v-u)/log(4) for u,v in zip(q,q[1:])]
    print('s',s,'cut/L log-slopes',*[round(x,6) for x in slopes])
    if s==3:
        assert abs(slopes[-1]-2*P)<1.e-5 and abs(slopes[-1]-P)>1
    else:
        limit=2*P*(integral(lambda r:r*r*kernel(r,s),0,1)+1/(s-3))
        assert 0 < q[-1]<limit and q[-1]/limit>.97
print('critical prediction',round(2*P,6))
for r in (1.e-2,1.e-3,1.e-4):
    j=2*pi*integral(lambda t:t*lost(t*r)/r,0,1)
    assert abs(j/P-2/3)<r*r
    print('layer ratio',r,round(j/P,9))
# Check the inertia constant by exchanging equal-area adjacent annuli.
for removed in (.05,.1,.2):
    r0=sqrt(b*b-removed/pi)
    r1=sqrt(b*b+removed/pi)
    I=2*pi*(integral(lambda x:x**3,b,r1)-integral(lambda x:x**3,r0,b))
    assert abs(I-removed**2/pi)<1.e-12
print('annular inertia tests passed')
# Distinct thresholds in the analyst's flat-cut diagnostic.
# Adding all cross terms and removing one gap by a translation are different.
for s in (2.5,3.,3.5):
    v=[]
    for L in (16,32,64,128):
        full=shift=0
        for k in range(L):
            count=(L-k)*(1 if k==0 else 2)
            full+=count*sum(min(m,2*L-m)*hypot(m,k)**(-s) for m in range(1,2*L))
            shift+=count*sum(hypot(m,k)**(-s)-hypot(m+L,k)**(-s) for m in range(1,L+1))
        assert 0<shift<full
        v.append((round(full/L,4),round(shift/L,4)))
    print('s',s,'cross and translation per length',v)

# Truncated inertia stress test for a far satellite disk of area l.
# Distances between components are above M, distances within each are below M.
M=20.
for m in (a/2,a,2*a):
    for fraction in (1.e-9,1.e-6,.01,.2,.5):
        l=m*fraction
        two=((m-l)**3+l**3)/pi+2*M*M*l*(m-l)
        assert two-m**3/pi>=m*(2*M/5)**2*l-3*m*m*l/pi
        assert two>m**3/pi
        # The truncated kernel vanishes across the two components.
        inside=M*M*((m-l)**2+l*l)-((m-l)**3+l**3)/pi
        ball=M*M*m*m-m**3/pi
        assert abs(ball-inside-(two-m**3/pi))<2.e-12
print('truncated inertia with distant satellites passed')
