"""Independent finite-size checks. Requires Python 3.10+ and NumPy."""
from fractions import Fraction as Q
from math import comb, pi, log, cosh
from itertools import product
from collections import Counter
import numpy as np

assert __debug__


def mul(a,b):
    p=[Q(0)]*(len(a)+len(b)-1)
    for j,x in enumerate(a):
        for k,y in enumerate(b):
            p[j+k]+=x*y
    return p


def weight(i,j):
    p=[Q(1)]
    for _ in range(i):
        p=mul(p,[1,-1])
    for _ in range(j):
        p=mul(p,[1,1])
    return p


def arc(p):
    # integral x^(2k-1) asin(x) / pi by parts
    return sum(p[2*k-1]*(1-Q(comb(2*k,k),4**k))/(2*k)
               for k in range(1,1+len(p)//2))


def val(a,x):
    return sum(t*x**j for j,t in enumerate(a))


def velocity(m,r):
    assert m<=r
    w=weight(m-1,r-1)
    if m<r:
        v=weight(r,r-1)
        a,b=arc(w),-arc(v)
        assert a>0 and b>0
        w=[a*y+b*x for y,x in zip(v,w+[0]*(len(v)-len(w)))]
    assert arc(w)==0
    f=[Q(0)]+[v/(i+1) for i,v in enumerate(w)]
    c=2/(val(f,1)-val(f,-1))
    p=[q*c for q in f]
    p[0]+=-1-val(p,-1)
    # coefficients of cos(j k)
    coeff=[Q(0)]*len(p)
    for j,q in enumerate(p):
        for b in range(j+1):
            coeff[abs(2*b-j)]+=q*Q(comb(j,b),2**j)
    assert coeff[0]==0 and sum(coeff)==1 and val(coeff,-1)==-1
    # Flatness at the two extrema. Taylor moments differ by positive scales.
    for sign,k in ((1,m),(-1,r)):
        for j in range(1,k+1):
            v=sum(q*i**(2*j)*sign**i for i,q in enumerate(coeff))
            assert (v==0) if j<k else (sign*(-1)**j*v<0)
    return coeff


for m in range(1,9):
    for r in range(m,9):
        velocity(m,r)
coeff=velocity(1,2)
assert coeff==[0,Q(27,25),-Q(3,100),-Q(2,25),Q(3,100)]
print('36 exact velocity pairs, example',*[str(v) for v in coeff[1:]])


def prop(h,t):
    e,v=np.linalg.eigh(h)
    return (v*np.exp(-1j*t*e)) @ v.conj().T


def make_h(n):
    h=np.zeros((n,n),complex)
    for i in range(n):
        for r,c in enumerate(coeff[1:],1):
            if i+r<n:
                h[i+r,i]=-1j*float(c)/(2*r)
                h[i,i+r]=h[i+r,i].conjugate()
    # Directly assemble in the prefix-spin basis.
    H=np.zeros((2**n,2**n),complex)
    for a in range(2**n):
        z=[(a>>j)&1 for j in range(n)]
        occ=[(z[j]^(z[j-1] if j else 0)) for j in range(n)]
        for i in range(n):
            if not occ[i]:
                continue
            for j in range(n):
                if i==j or occ[j]:
                    continue
                lo,hi=sorted((i,j))
                flip=(1<<hi)-(1<<lo)
                H[a^flip,a]+=h[j,i]*(-1)**sum(occ[lo+1:hi])
    assert np.allclose(H,H.conj().T)
    return h,H


pairs=0
asym=0
for n in [4,5,6,7]:
    h,H=make_h(n)
    assert np.allclose(np.linalg.eigvalsh(H),np.linalg.eigvalsh(H.conj()))
    Z=[1-2*((np.arange(2**n)>>i)&1) for i in range(n)]
    for t in (.12,.87,2.19,5.0):
        full=prop(H,t)
        one=prop(h,t)
        for x,y in [(0,n-2),(1,n-1),(n//2-1,n//2)]:
            W=full.conj().T @ (Z[x][:,None]*full)
            M=W*Z[y][None,:]-Z[y][:,None]*W
            direct=np.vdot(M,M).real/2**n
            K=one[:x+1,y+1:]
            ev=np.linalg.svd(K,compute_uv=False)**2
            predicted=2*(1-np.prod(1-2*ev)**2)
            np.testing.assert_allclose(direct,predicted,atol=4e-12,rtol=0)
            rev=np.linalg.svd(one[y+1:,:x+1],compute_uv=False)**2
            asym=max(asym,abs(direct-2*(1-np.prod(1-2*rev)**2)))
            pairs+=1
assert asym>.01
print('direct spin traces matching determinant',pairs,'with asymmetric propagation')


def omega(k):
    return sum(float(x)*np.sin(j*k)/j for j,x in enumerate(coeff) if j)


def profile(t,sgn,d,c):
    # Infinite-volume integral approximated on a periodic grid.
    n=8*t
    k=(2*pi/n)*np.arange(n)
    u=np.fft.ifft(np.exp(-sgn*1j*t*omega(k)))
    L=(c*t)**(1/d)
    count=int(15*L)+6
    i=np.arange(count)
    b=u[t+1+i[:,None]+i[None,:]]
    ev=np.linalg.svd(b,compute_uv=False)**2
    return 2*(1-np.prod(1-2*ev)**2)


def airy_profile(d):
    # Midpoint quadrature on a horizontal complex contour.
    u=np.arange(330)*.04+.02
    z=np.arange(-7,7,.01)+.65j
    a=(np.exp(1j*(.04*np.arange(1,660)[:,None]*z+z**d/d)).sum(1)*.01/(2*pi))
    assert max(abs(a.imag))<2e-11
    i=np.arange(len(u))
    b=.04*a.real[i[:,None]+i[None,:]]
    ev=np.linalg.eigvalsh(b)**2
    return 2*(1-np.prod(1-2*ev)**2)


for s,d,c in [(1,3,9/25),(-1,5,21/40)]:
    ref=airy_profile(d)
    vals=[profile(t,s,d,c) for t in [128,2048,32768]]
    assert .001<ref<1.9 and abs(vals[-1]-ref)<.011
    assert abs(vals[-1]-ref)<abs(vals[0]-ref)
    print('d',d,'edge signal at t=128,2048,32768 and limiting quadrature',
          *[round(v,5) for v in vals+[ref]])


# Verify both the sign of the contour shift and its normalization.
for sign in (-1,1):
    n=2048
    k=2*pi*np.arange(n)/n
    t=13.
    q=.12
    a=np.fft.ifft(np.exp(-1j*t*sign*omega(k)))
    j=np.arange(-90,91)
    tilt=sum(np.exp(q*j)*abs(a[j])**2)
    rhs=np.mean(np.exp(2*t*sign*omega(k+.5j*q).imag))
    assert abs(tilt-rhs)<2e-12
    assert abs(tilt-np.mean(np.exp(2*t*sign*omega(k-.5j*q).imag)))>1e-4
print('two tilt identities, opposite shift rejected')


# A dynamic programming comparison versus actual wire swaps in each sector.
def hitting(lengths):
    a=Counter({0:1})
    for l in lengths:
        b=Counter()
        for u,v in a.items():
            for j in (l,2*l):
                b[u+j]+=v
        a=b
    return a


def marker(controls,x):
    # Track Pauli X support, including partners. No wraparound before the endpoint.
    support={('A',0)}
    def swap(a,b):
        if (a in support)!=(b in support):
            support.symmetric_difference_update({a,b})
    path=[]
    for t in range(2*x+1):
        path.append(next(k for k,j in support if k in 'ABD'))
        for k,j in tuple(support):
            if k in 'AB':
                support.symmetric_difference_update({('M',j)})
        if ('M',x) in support:
            assert all(('M',j) in support for j in range(x))
            return t
        for j,v in controls.items():
            if v:
                swap(('A',j),('B',j))
        for j in range(x+2):
            for k in 'ABD':
                swap((k,j),(k.lower(),j))
        for j in range(x+2):
            swap(('a',j),('A',j+1))
            swap(('b',j),('D',j))
            swap(('d',j),('B',j+1))
    raise AssertionError(path)


samples=0
for lengths in [[1],[2,2],[1,2,3],[3,1,4,1,5],[1]*8,[2,5,1,2,1,1,3]]:
    pos=np.cumsum([0]+lengths[:-1]).tolist()
    dist=Counter(marker(dict(zip(pos,q)),sum(lengths))
                 for q in product([0,1],repeat=len(pos)))
    assert dist==hitting(lengths)
    for q in (.05,.3):
        x=sum(lengths)
        lhs=sum(n*np.exp(q*(1.5*x-t)) for t,n in dist.items())/sum(dist.values())
        assert abs(lhs-np.prod([cosh(q*l/2) for l in lengths]))<2e-12
    samples+=sum(dist.values())
print('circuit control sectors',samples,'all first-hit distributions exact')
for k in [12,30,80,160]:
    ns=[sum(a**3//l**3 for a in range(l,k+1)) for l in range(1,k+1)]
    x=sum(l*w for l,w in enumerate(ns,1))
    var=sum(l*l*w for l,w in enumerate(ns,1))/4
    assert max(ns)>0 and x>k and var>x/4
    print('stage',k,'Var(T)/(x log x)',round(var/(x*log(x)),6))
print('asymptotic coefficient',round(1/(16*pi**2/6),6))
# Marginal length distribution, integrand summed with a rigorous truncation size bound
# on the missing terms using log(cosh(z)) <= z. Floating-point evaluation below.
zeta=pi*pi/6
v=np.arange(1,1000001,dtype=float)
for q in [1e-2,1e-3,1e-4]:
    z=q*v/2
    center=np.log1p(2*np.sinh(z/2)**2) if q<=1e-3 else np.logaddexp(z,-z)-log(2)
    approx=np.sum(center/v**3)/zeta
    tail=q/(2*zeta*len(v))
    lead=q*q*log(1/q)/(8*zeta)
    # For l<=1/q, z^2/2-z^4/12 <= log cosh(z) <= z^2/2.
    assert abs(approx-lead)+tail<q*q
    print('q',q,'(truncated A - leading term)/q^2',round((approx-lead)/q**2,5),
          'tail/q^2 below',round(tail/q**2,5)+.00001)
print('OK')
