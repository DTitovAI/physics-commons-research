"""Direct finite Galerkin comparison using NumPy. Not the certificate for the full guide."""
import numpy as np
from itertools import product
w=1e-6
G=np.sqrt(3.-7*w/32-w**3/6)
def test(M,N):
    modes=[(1,1),(-1,1),(0,2)]
    modes+= [p for p in product(range(-M,M+1),range(1,N+1)) if p not in modes]
    m,j=np.array(modes).T
    # Integrate directly on one side of the node. Avoid subtracting sin(pi)
    # and the detuning from 4 in floating-point arithmetic.
    s,W=np.polynomial.legendre.leggauss(18)
    s=(s+1)*w/2
    U=np.array([(-1)**(n//2)*(np.cos(n*s) if n%2 else np.sin(n*s)) for n in j])
    A=(U*(W*w/8))@U.T
    z=np.abs(m[:,None]-m[None,:])
    V=A*((z==0)+.5*(z==1))
    def calc(k):
        diag=3*m*m+(j*j-4)+(1-m*m)*(w**3/6)-m*m*(7*w/32)+2*m*G*k+k*k
        H=V.copy()
        H[np.diag_indices(len(modes))]+=diag
        T=-np.linalg.solve(H[3:,3:],H[3:,:3])
        S=H[:3,:3]+H[:3,3:]@T
        scale=np.array([1.,1.,1/w])
        B=scale[:,None]*S*scale[None,:]/w
        val,vec=np.linalg.eigh(B)
        r=scale*vec[:,0]
        f=np.r_[r,T@r];f/=np.linalg.norm(f)
        flux=np.dot(m*G+k,f*f)
        return val[0],flux
    for name,root,sign in [('inner',w**1.5/np.sqrt(2.),1),('outer',w/(64*np.sqrt(3.)),-1)]:
        lo=.5*root;hi=1.5*root
        assert sign*calc(lo)[0]<0<sign*calc(hi)[0]
        for _ in range(44):
            k=(lo+hi)/2
            if calc(k)[0]*sign>0:hi=k
            else:lo=k
        k=(lo+hi)/2
        eig,flux=calc(k)
        assert sign*flux>0
        print('basis',len(modes),name,'k %.10g'%k,'current %.8g'%flux)
if __name__=='__main__':
    assert __debug__
    for M,N in [(2,4),(3,8),(4,16)]:
        test(M,N)
