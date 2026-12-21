"""Small spin tests and large-gap consistency check, Python 3 + NumPy."""
import numpy as np
from math import asinh, sqrt, exp, sinh, cosh, pi, isqrt

def entropy(r):
    s=np.linalg.eigvalsh(r)
    assert min(s)>-1.e-12
    s=s[s>0]
    return -(s*np.log(s)).sum()

def spin(a,w,c,beta):
    N=a+w+c
    H=np.zeros((1<<N,1<<N))
    for x in range(1<<N):
        for j in range(N-1):
            if (x>>j)&3 in (1,2):
                H[x,x^(3<<j)]=1
    s,U=np.linalg.eigh(H)
    p=np.exp(-beta*s)
    rho=(U*(p/p.sum())) @ U.T
    def S(l,r):
        d=1<<(N-l-r)
        red=rho.reshape(1<<l,d,1<<r,1<<l,d,1<<r)
        return entropy(np.einsum('ijkilk->jl',red))
    return S(0,c)+S(a,0)-S(a,c)-S(0,0)

def path(N):
    t=np.arange(1,N+1)*(np.pi/(N+1))
    return 2*np.cos(t),np.sin(np.arange(1,N+1)[:,None]*t)*np.sqrt(2/(N+1))

def direct(a,w,c,beta):
    e,V=path(a+w+c)
    F=(V/(1+np.exp(beta*e))) @ V.T
    def S(l,r):
        s=np.linalg.eigvalsh(F[l:len(e)-r,l:len(e)-r])
        return -(s*np.log(s)+(1-s)*np.log1p(-s)).sum()
    return S(0,c)+S(a,0)-S(a,c)-S(0,0)

def grid(end,n):
    x,g=np.polynomial.legendre.leggauss(n)
    return (x+1)*end/2, g*end/2

def integrated(a,w,c,beta):
    e,V=path(a+w+c)
    total=np.zeros(3)
    for u,wt in zip(*grid(36,130)):
        s=1/np.expm1(u)
        Fu=(V/(1+np.exp(beta*e-u))) @ V.T
        H=(1+s)*np.eye(len(e))-Fu
        W2=np.linalg.solve(H[:a,:a],H[:a,-c:]) @ np.linalg.solve(H[-c:,-c:],H[-c:,:a])
        I=-np.linalg.slogdet(np.eye(a)-W2)[1]*s*(1+s)
        X=(Fu[:a,-c:]**2).sum()
        total+=2*wt*np.array([np.exp(-u)*X,I,np.exp(u)*X])
    return total

def predicted(a,w,c,beta):
    k=asinh(pi/(2*beta))
    q=exp(-k)
    b=sinh(k)/(4*beta**2*cosh(k)**3)
    D=lambda h: sum(q**(2*r)*(1-(-q*q)**(h-r))**2 for r in range(h))
    return 2*sqrt(pi/beta**4/b)*D(a)*D(c)/(1+q*q)**2 *exp(-2*k*(w+2))/sqrt(w+2)

def edge(w,beta,n=480,poles=10):
    # a=c=1. Off-diagonal F via the partial fractions of tanh.
    # Resolving the nearest residues avoids tiny differences of entropies.
    N=w+2
    u,g=grid(24,n)
    s=1/np.expm1(u)
    k=np.arange(1,N+1)*np.pi/(N+1)
    comp=(1/(1+np.exp(u[:,None]-2*beta*np.cos(k)))) @ (2*np.sin(k)**2/(N+1))
    z=(u[:,None]+1j*np.pi*(2*np.arange(poles)+1))/beta
    root=2/(z+np.sqrt(z*z-4))
    assert np.max(abs(root))<1
    off=2/beta*np.real(root**N*(1-root**2)/(1-root**(2*N+2))).sum(axis=1)
    return -2*np.dot(g,s*(1+s)*np.log1p(-(off/(s+comp))**2))

def run():
    for a,w,c,beta in ((1,1,1,.75),(1,2,2,1.6),(2,3,2,2.1),(3,2,1,.9)):
        x=spin(a,w,c,beta)
        y=direct(a,w,c,beta)
        lo,mid,hi=integrated(a,w,c,beta)
        print('a,w,c,beta',a,w,c,beta,'spin %.10g  bracket [%.7g,%.7g]'%(x,lo,hi))
        assert abs(x-y)<2e-12 and abs(x-mid)<2e-11 and lo<x<hi
    for beta in (1.5,3.0):
        for w in (10,11,60,61,160,161,300,301):
            e=edge(w,beta)
            p=predicted(1,w,1,beta)
            assert abs(e/edge(w,beta,600,18)-1)<2.e-6
            if w==10 and beta==3:
                assert abs(direct(1,w,1,beta)/e-1)<1e-6
            if w>=160:
                assert abs(e/p-1)<0.04
            print('ends 1,1  beta %.1f  w %3d  integral/leading %.7f'%(beta,w,e/p))
    for R in (16,48,104):
        for w in (3,6,15,2*R):
            for y in range(R+1):
                wy=isqrt((R+w)**2-y**2)-isqrt(R**2-y**2)
                assert wy>=w and wy>=w+w*y*y/(2*(R+w)**2)-1
                if y*y*w<=R*R: assert wy<=w+2
    print('row checks pass')

if __name__=='__main__':
    run()

def multiedge(a,w,c,beta,n,poles):
    # Same integral, without reflection symmetry of the two end lengths.
    # Use the complementary Fermi matrix on A,A and C,C to avoid cancellation.
    N=a+w+c
    u,g=grid(24,n)
    s=1/np.expm1(u)
    e,V=path(N)
    comp=1/(1+np.exp(u[:,None]-beta*e))
    def diagonal(Q):
        return (Q[None,:,:]*comp[:,None,:]) @ Q.T + s[:,None,None]*np.eye(len(Q))
    L=diagonal(V[:a,:])
    R=diagonal(V[-c:,:])
    z=(u[:,None]+1j*np.pi*(2*np.arange(poles)+1))/beta
    q=2/(z+np.sqrt(z*z-4))
    i=np.arange(1,a+1)
    j=np.arange(N-c+1,N+1)
    left=q[:,:,None]**(a-i)*(1-q[:,:,None]**(2*i))
    right=q[:,:,None]**(j-a-w-1)*(1-q[:,:,None]**(2*(N+1-j)))
    bridge=q**(w+2)/((1-q*q)*(1-q**(2*N+2)))
    cross=(2/beta)*np.real((left*bridge[:,:,None]).transpose(0,2,1) @ right)
    Y=np.linalg.solve(np.linalg.cholesky(L),cross)
    Y=np.linalg.solve(np.linalg.cholesky(R),Y.transpose(0,2,1))
    singular=np.linalg.svd(Y,compute_uv=False)
    return -2*np.dot(g,s*(1+s)*np.log1p(-singular**2).sum(axis=1))

if __name__=='__main__':
    for a,w,c,beta in [(2,12,4,3.),(2,165,5,2.),(9,176,12,2.5),(14,177,10,2.5)]:
        x=multiedge(a,w,c,beta,480,12)
        y=multiedge(a,w,c,beta,600,18)
        assert abs(x/y-1)<2e-6
        ratio=x/predicted(a,w,c,beta)
        print('multi-end',a,w,c,beta,'integral/leading %.7f'%ratio)
        if w==12:
            assert abs(direct(a,w,c,beta)/x-1)<2e-6
        else:
            assert abs(ratio-1)<.05
