"""Independent small Fourier calculations. NumPy, no external input."""
import math
import numpy as np
from itertools import product
from numpy.linalg import norm
if not __debug__:
    raise SystemExit("Enable assertions")

rho=4+2**0.2
d=rho-1
m0=math.sqrt((2*rho-1)/(rho*(rho-2)))
B=m0*(rho**2-1)/(d*(1+m0**2)**2)
c=m0**2*(1-1/d)/math.sqrt(8*(1+m0**2))
C=d*c*c
gamma=5.
J=2*gamma**2/math.sqrt(C)
umax=2*math.sqrt(C*J*J/gamma**2-gamma**2)/B
p0,q0,s0=(1,0),(0,1),(1,-1)

def basis(k):
    x,y,z=k
    hz=math.hypot(x,y)
    r=norm(k)
    a,b=hz/r,-z/r
    w=math.hypot(rho*a,b)
    er=np.array([x/hz,y/hz,0.]) if hz else np.array([1.,0.,0.])
    ey=np.array([-er[1],er[0],0.])
    T=b*er+np.array([0,0,a])
    ep=np.r_[T+1j*b/w*ey,1j*rho*a/w]/math.sqrt(2)
    if 0<hz<.4 and z:
        ep*=-np.sign(z)*(x+1j*y)/hz
    if not hz:
        ep*=b
    e0=np.r_[rho*a/w*ey,-b/w]
    E=np.array([ep,e0,ep.conj()])
    # Check directly against the projected Boussinesq operator.
    A=np.array([[0,1,0,0],[-1,0,0,0],[0,0,0,rho],[0,0,-rho,0.]])
    AE=E@A.T
    AE[:,:3]-=(AE[:,:3]@k)[:,None]*k[None,:]/r**2
    wv=np.array([w,0,-w])
    assert norm(E@E.conj().T-np.eye(3))<1e-11
    assert norm(AE-1j*wv[:,None]*E)<1e-11
    return E,wv

def mul(X,Y,k):
    return -1j*((X[:3]@k)*Y+(Y[:3]@k)*X)

def parameters():
    k=np.array([1.,0.,0.])
    q=np.array([0.,0.,m0])
    s=k-q
    A,Q,S=[basis(v)[0][0] for v in (k,q,s)]
    abc=1j*np.array([Q.conj()@mul(A,S.conj(),q),S.conj()@mul(A,Q.conj(),s),
                      A.conj()@mul(S,Q,k)])
    assert norm(abc-[c,d*c,rho*c])<2e-14
    print("rho, m*, H1, B, c, C, gamma, J, u*",*(f"{v:.10g}" for v in
           (rho,m0,2*math.pi/m0,B,c,C,gamma,J,umax)))
    print("interaction coefficients from physical advection",abc.real)
    # Ascending integer coefficients obtained by polynomial arithmetic.
    identities=set()
    count=0
    for n,l in product(range(-100,101),repeat=2):
        if n==l==0:continue
        a=np.convolve([l*l,2*n*l,n*n-1],[0,-2*n*n,n*n])
        b=np.convolve([l*l-1,2*n*l,n*n],[-l*l,2*l*l])
        a[:4]+=b
        if not any(a): identities.add((n,l))
        count+=1
    assert identities=={p0,q0,s0,(-1,0),(0,-1),(-1,1)}
    print("identity scan",count,"indices",sorted(identities))

def linear(F,nu,u,M,arc=None):
    # Diagonalize the full projected ladder including the zero branch.
    m=m0+u/F
    a,b,z0=(0.,1/F,1.) if arc is None else arc
    E,w=[],[]
    z=np.arange(-M,M+1)
    N=3*len(z)
    A=np.zeros((N,N),complex)
    g=np.array([0,0,1,1j])*J/(math.sqrt(2)*(gamma+nu))
    if arc is not None:g+=g.conj()*(gamma+nu)/(gamma+nu+2j*rho*F)
    for i,n in enumerate(z):
        k=np.array([n+a,b,m])
        e,v=basis(k)
        E.append(e)
        w.append(v)
        block=slice(3*i,3*i+3)
        A[block,block]=np.diag(-gamma-nu*(k@k)+1j*F*(v-z0-n*rho))
    for i,n in enumerate(z):
        k=np.array([n+a,b,m])
        for j,X in [(i-1,g),(i+1,g.conj())]:
            if 0<=j<len(z):
                for r in range(3):
                    A[3*i:3*i+3,3*j+r]=E[i].conj()@mul(X,E[j][r],k)
    v=np.linalg.eigvals(A)
    return max(v[np.argsort(abs(v))[:2]],key=lambda t:t.real)

def edge(F,nu,sign,M):
    lo,hi=0.,umax*1.3
    assert linear(F,nu,0,M).real>0 and linear(F,nu,hi*sign,M).real<0
    for _ in range(35):
        mid=(lo+hi)/2
        if linear(F,nu,mid*sign,M).real>0:lo=mid
        else:hi=mid
    return sign*(lo+hi)/2

class Profile:
    """Truncate both phase directions, using exact (non-circular) convolution."""
    def __init__(self,F,nu,u,M,arc=None):
        self.F,self.nu,self.u,self.M=F,nu,u,M
        self.m=m0+u/F
        self.mech=arc is not None
        self.a,self.b,self.z0=(0.,1/F,1.) if arc is None else arc
        self.idx=[(n,l) for n,l in product(range(-M,M+1),repeat=2) if n or l]
        I=self.idx.index
        self.xyz=np.array([[n+l*self.a,l*self.b,l*self.m] for n,l in self.idx])
        self.e,self.w=map(np.array,zip(*(basis(k) for k in self.xyz)))
        self.car=[(I(p),0) for p in [p0,q0,s0]]
        self.dst=tuple(zip(*self.car))
        self.neg=(tuple(I((-n,-l)) for n,l in [p0,q0,s0]),[2]*3)
        self.rev=[I((-n,-l)) for n,l in self.idx]
        n,l=np.array(self.idx).T
        self.diag=gamma+nu*np.sum(self.xyz**2,axis=1)[:,None]+1j*F*((n*rho+l*self.z0)[:,None]-self.w)
        self.shift=1j*l[:,None]
        self.i,self.j,self.o=map(np.array,zip(*((a,b,I((n+x,l+y)))
            for a,(n,l) in enumerate(self.idx) for b,(x,y) in enumerate(self.idx)
            if (n+x,l+y) in self.idx)))
    def B(self,X):
        # Multiply in physical component coordinates, not with triad formulas.
        phys=np.einsum('ij,ijk->ik',X,self.e)
        v=np.einsum('ij,ij->i',phys[self.i,:3],self.xyz[self.o])
        nl=np.zeros_like(phys)
        np.add.at(nl,self.o,-1j*v[:,None]*phys[self.j])
        return np.einsum('ijk,ik->ij',self.e.conj(),nl)
    def solve(self):
        D=0. if self.mech else B*self.u/2
        y=(math.sqrt(C*J**2-gamma**2*D**2)-gamma**2)/(rho*C)
        r=math.sqrt(y)
        P=J/(gamma+rho*C*y/(gamma+1j*D))
        S=-1j*d*c*P*r/(gamma+1j*D)
        init=np.array([P.real,P.imag,r,S.real,S.imag,D])
        def residual(z,report=False):
            P,Q,S=z[0]+1j*z[1],z[2],z[3]+1j*z[4]
            L=self.diag+self.shift*z[-1]
            X=np.zeros_like(L)
            for rep in range(24):
                X[self.dst]=P,Q,S
                X[self.neg]=X[self.dst].conj()
                N=self.B(X)
                if self.mech:
                    N[self.dst[0][0],2]+=J
                    N[self.neg[0][0],0]+=J
                Y=N/L
                Y[self.dst]=P,Q,S
                Y[self.neg]=X[self.dst].conj()
                if norm(Y-X)<2.e-13:break
                X=Y
            else:
                raise RuntimeError("complement iteration did not converge")
            R=L*X-N
            R[self.dst[0][0],0]-=J
            R[self.neg[0][0],2]-=J
            if report:
                W=np.einsum('ij,ijk->ik',X,self.e)
                assert norm(W-W[self.rev].conj())<1e-10
                power=2*J*P.real
                if self.mech:
                    power+=2*J*X[self.dst[0][0],2].real
                    N[self.dst[0][0],2]-=J
                    N[self.neg[0][0],0]-=J
                diss=np.sum(L.real*abs(X)**2)
                assert norm(R)<5e-8 and abs(power-diss)<5e-7
                assert abs(np.vdot(X,N).real)<1e-8
                low=norm(self.xyz[:,:2],axis=1)<.5
                lowin=np.vdot(X[low],N[low]).real
                hi=norm(self.xyz,axis=1)>(1+math.sqrt(1+m0**2))/2
                highin=np.vdot(X[hi],N[hi]).real
                assert lowin>0 and highin>0 and Q>0
                X[self.dst]=X[self.neg]=0
                return np.array([Q**2,z[-1],lowin/power,highin/power,norm(X),norm(R)])
            return R[self.dst].copy().view(float)
        z=init
        for _ in range(20):
            f=residual(z)
            if norm(f)<1.e-9:return residual(z,True)
            jac=np.column_stack([(residual(z+h)-residual(z-h))/2e-5 for h in 1e-5*np.eye(6)])
            z-=np.linalg.solve(jac,f)
        raise RuntimeError("Newton step")
if __name__=="__main__":
    parameters()
    print("F, nu, lower shift, upper shift, central linear growth")
    for F,nu in [(5000,.001),(50000,.001),(500000,.0001),(50000,50000**(-1/50))]:
        a,b=(edge(F,nu,sign,4) for sign in (-1,1))
        print("%.0f %.8g %.9g %.9g %.9g"%(F,nu,a,b,linear(F,nu,0,4).real))
        assert a<0<b
        if F==500000:
            assert max(abs(a+umax),abs(b-umax))<.01
    print("F, nu, shift/u*, M, Q^2, sigma, low and high shares, complement norm, residual")
    for F,nu,t in [(5000,.001,0),(5000,.001,.65),(50000,.001,-.5),
                   (500000,.0001,0),(50000,50000**(-1/50),0)]:
        vals=[]
        for M in [2,3,5]:
            v=Profile(F,nu,t*umax,M).solve()
            vals.append(v)
            print("%d %.6f %.2f %d"%(F,nu,t,M),*(f"{a:.8g}" for a in v))
        assert norm(vals[2][:4]-vals[1][:4]) < 5.e-5
        if F==500000:assert abs(v[2]-.5/rho)<5.e-5
    print("Mechanical drive, off-center heights. H/(2pi/m*), |p_L|, growth, low & high shares, residual")
    for j in [40,115,200]:
        H=(j+.45)*2*math.pi/m0
        m=2*math.pi*j/H
        F=200000
        L=F*200
        nu=.001
        # Explore interior points of the resonant arc, not the small-divisor selection.
        z=1+10/j**2
        R=lambda x: math.sqrt((x*x-1)/(rho*rho-x*x))
        r,t=m*R(z),m*R(rho-z)
        a=(1+r*r-t*t)/2
        b=math.sqrt(r*r-a*a)
        arc=round(L*a)/L,round(L*b)/L,z
        u=F*(m-m0)
        assert abs(u)>10*umax
        growth=linear(F,nu,u,5,arc).real
        assert growth>0
        v=Profile(F,nu,u,4,arc).solve()
        v1=Profile(F,nu,u,3,arc).solve()
        assert norm(v[:4]-v1[:4])<1e-4
        print(*(f"{x:.8g}" for x in [j+.45,math.hypot(*arc[:2]),growth,v[2],v[3],v[5]]))
    print("Checks passed. Finite truncations are diagnostics only.")
