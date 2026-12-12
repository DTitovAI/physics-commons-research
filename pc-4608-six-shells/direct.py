"""NumPy checks on synthetic spectra, not simulations of SQG."""
import numpy as np
if not __debug__: raise SystemExit("Enable assertions")
rng=np.random.default_rng(4608)
grid=np.mgrid[-17:18,-17:18].reshape(2,-1).T
k=grid[np.any(grid,axis=1)]
n=(k*k).sum(1)
a=1/np.sqrt(n)
I=np.exp(-n/9)
I/=I.sum()
r=I @ a
q=1/np.sqrt(10)
S=n<=9
assert len(n[S])==28 and abs(r-.47041769451855)<2e-14
p,d=.5-r,r-1/np.sqrt(5)
tau=(p+d)/(p/4+d/5)
beta=p*(tau/4-1)

def test(D,nu):
    assert abs(D.sum()-1)<1e-13 and abs(D @ a-r)<1e-13 and D.min()>=0
    V=D/(.1*S+nu*n)
    eps=nu*n @ V
    total=V[S].sum()
    a0=a[S] @ V[S]/total
    b=(a[S]*(1+10*nu*n[S])) @ V[S]/total
    W=(1+10*nu*n[S]) @ V[S]/total
    shifted=(1+10*nu*tau)*(1-eps)*(a0-r)
    ident=nu*(n-tau*S)*(r-a) @ V
    assert abs(shifted-ident)<2e-14 and shifted>=beta*eps-2e-14
    assert (a0-r)/r<=eps/(1-eps)+1e-13
    assert 1-r/b-1e-12<=eps<=1-(r-q)/(b-W*q)+1e-12
    assert eps<=(b-r)/(b-q)+1e-12
    return eps, shifted-beta*eps
def spectrum():
    # Each pair carries a probability with exactly the required centroid.
    i=rng.choice(np.flatnonzero(a>r),30)
    j=rng.choice(np.flatnonzero(a<r),30)
    w=rng.dirichlet(np.ones(len(i)))
    z=(r-a[j])/(a[i]-a[j])
    v=np.zeros_like(a)
    np.add.at(v,i,w*z)
    np.add.at(v,j,w*(1-z))
    return (v+v[::-1])/2
for nu in np.geomspace(1.e-8,.2,20):
    for _ in range(50):test(spectrum(),nu)
    D=((n==4)*d/4+(n==5)*p/8)/(p+d)
    assert abs(test(D,nu)[1])<1.e-14
print("1000 uneven spectra and 20 equality cases passed")

# Direct integration including the jump on the missing disk.
# The truncated and renormalized input is used consistently on this test grid.
def disk(delta):
    nu=4.e-4
    D=spectrum()
    eps,_=test(D,nu)
    K=k[S]
    y=np.arange(80)*2*np.pi/80
    e=np.stack((np.cos(y),np.sin(y)),axis=1)
    h,w=np.polynomial.legendre.leggauss(20)
    h=(h+1)*delta/2
    z=(h[:,None,None]*e[None,:,:]).reshape(-1,2)
    dw=np.repeat(w*delta/2*h/(2*np.pi*len(e)),len(e))
    c=np.cos(z @ K.T)
    # (I - masked map) on the even subspace, with both signs included.
    masked=c.T @ (dw[:,None]*(c-1))
    coef=np.linalg.solve(np.eye(len(K))-masked,1/(1+10*nu*n[S]))
    assert abs(coef-coef[::-1]).max()<1.e-12
    f=coef @ (c-1).T
    ik=coef @ I[S]-np.dot(f*dw,np.cos(z @ k.T) @ I)
    g=-np.sin(z @ K.T) @ (coef[:,None]*K)
    def flux(x): return 4*np.sin(x @ k.T) @ (((D-I)/n)[:,None]*k)
    smooth=-4*coef @ (D-I)[S]-np.sum(dw[:,None]*g*flux(z))
    jump=delta/(2*np.pi)*np.mean(((np.cos(delta*e @ K.T)-1) @ coef)*np.sum(flux(delta*e)*e,1))
    Z=1-ik+(smooth+jump)/4
    direct=1-coef @ D[S]+np.dot(f*dw,np.cos(z @ k.T) @ D)
    assert abs(Z-direct)<1e-12
    b=136*delta**4/(32*np.pi)
    assert abs(Z-eps)<=eps*b/(1-b)+1e-12 and abs(jump)>1e-8
    print('disk %.3f, relative error %.8f, bound %.8f, jump/4 %.8f' %
           (delta,abs(Z-eps)/eps,b/(1-b),jump/4))
for delta in [.125,.25,.5]:disk(delta)
print('Disk and threshold checks passed')
