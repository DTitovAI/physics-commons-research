"""Reproducible finite diagnostics, no extrapolation used as a proof."""
import math as m
import numpy as np
pi=m.pi

def positive_logdet(mat):
    vals=np.linalg.eigvalsh(mat)
    assert np.all(np.isfinite(vals)) and vals[0]>0
    result=m.fsum(map(m.log,vals))
    factor=np.linalg.cholesky(mat)
    second=2*m.fsum(map(m.log,np.diag(factor)))
    assert abs(result-second)<1.e-10
    return result

def matrix(d,cut):
    x=np.arange(-cut,d+cut+1)
    a,b=x[:,None],x[None,:]
    def p(u):
        return np.sinc(u/2)/2
    def proj(j):
        return ((a-j)*(b-j)>0)*(p(a-b)-p(a+b-2*j))
    signs=np.where((x//2)%2, -1.,1.)*np.where((x%2==1)&((x<0)|(x>d)),-1.,1.)
    direct=signs[:,None]*(proj(d)-proj(0))*signs[None,:]
    mask=(a%2==0)&(b%2==1)
    k=lambda j:1/(pi*np.maximum(1,abs(a-j)+abs(b-j)))
    q=mask*(np.sign(d-b)*k(0)+np.sign(b)*k(d))
    q=q+q.T+np.diag(((x==0)*1.-(x==d)*1.)/2)
    assert np.max(abs(direct-q))<2e-14
    assert np.max(abs(q[::-1,::-1]-q-np.diag((x==d)*1.-(x==0)*1.)))<1e-14
    logdet=positive_logdet(np.eye(len(x))-q)
    return m.sqrt(d)*m.exp(logdet)

for cut in (32,96):
    print("Finite compression, exterior sites per side",cut)
    for d in (8,10,16,18,32,34,64,66):
        print(d,format(matrix(d,cut),".7f"))

def kernel(z):
    return 1/(2*pi*m.cosh(z/2))
for j in (2,8,64,256):
    for l in (j,3*j,7*j):
        exact=1/(pi*(2*j+2*l-1)*m.sqrt(m.log1p(1/j)*m.log1p(1/l)))
        target=kernel(m.log(j/l))/2
        assert abs(exact/target-1)<2/j
print("Cell normalization checks passed")

def gplus(x):
    # Fourier inversion of 1/(cosh(pi xi)-1)-2/(pi xi)^2
    return -2*abs(x)/(pi*pi*m.expm1(2*abs(x))) if x else -1/(pi*pi)
for T in (8,12,16,24,32):
    j=np.arange(1,1001)
    z=pi*pi*j/T
    logref=2*np.sum(np.log(np.tanh(z)))
    relative=m.exp(logref+T/4)*pi/(2*T)
    assert abs(relative-1)<0.002
    for t,u in ((1.,1.5),(1.,T-1.5),(T-1.,T-1.5)):
        sine=2/T*np.sum(np.sin(pi*j*t/T)*np.sin(pi*j*u/T)*2*np.exp(-z)/(-np.expm1(-z))**2)
        inverse=2/pi**2*(min(t,u)-t*u/T)+sum(
            gplus(t-u+2*b*T)-gplus(t+u+2*b*T) for b in range(-3,4))
        assert abs(sine-inverse)<1.e-11
    print("Reference arm ratio, T",T,format(relative,".9f"))
print("Pole subtraction and cross-end inverse checks passed")
for a,b,c in ((1,1,1), (2,0.5,3), (0.01,8,4)):
    mat=np.array([[a,-b],[0,-c]])
    assert m.isclose(np.linalg.det(mat.T@mat),(a*c)**2,rel_tol=1e-9)
print("Two-mode determinant tests passed")
# An independent large-cutoff diagnostic. On the exterior use exact near
# sites, then a discrete Gauss rule on each dyadic block of index j.
def compressed(d,order,blocks):
    js=list(range(1,33))
    weights=[1.]*32
    l=np.arange(1.,order)
    for i in range(blocks):
        N=float(32*2**i)
        beta=l/2*np.sqrt((N*N-l*l)/(4*l*l-1))
        nodes,vec=np.linalg.eigh(np.diag(beta,1)+np.diag(beta,-1))
        js.extend((3*N+1)/2+nodes)
        weights.extend(N*vec[0,:]**2)
    def sites(parity):
        r=2*np.array(js)-parity
        middle=np.arange(parity,d+1,2)
        return (np.r_[-r,middle,d+r],
                np.sqrt(np.r_[weights,np.ones(len(middle)),weights]))
    x,lx=sites(0)
    y,ly=sites(1)
    def hilbert(z):
        return 1/(pi*(abs(x-z)[:,None]+abs(y-z)[None,:]))
    cross=(hilbert(0)*np.sign(d-y)+hilbert(d)*np.sign(y))*lx[:,None]*ly
    a=np.diag(1-.5*(x==0)+.5*(x==d))-cross@cross.T
    ld=positive_logdet(a)
    return sqrt_d_exp(d,ld)
def sqrt_d_exp(d,ld):
    return m.sqrt(d)*m.exp(ld)

for d in (8,16,64):
    assert abs(matrix(d,128)-compressed(d,9,1))<1.e-10
print("Outer quadrature checked against direct compression")
for d in (16,18,64,66,128,130,256,258,512,514):
    a=compressed(d,6,24)
    b=compressed(d,9,32)
    print("Scaled overlap diagnostic",d,format(a,".8f"),format(b,".8f"))
    assert abs(a-b)<1.e-5
