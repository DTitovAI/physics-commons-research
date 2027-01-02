"""Independent angular truncation on the two axial spin sectors. NumPy only."""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss, legval, legder

np.seterr(all='raise')

def finite(x):
    if not np.all(np.isfinite(x)):
        raise ArithmeticError("nonfinite contraction")
    return x

def mv(a,v):
    return finite(np.einsum('ij,j->i',a,v,optimize=False))

def inner(v,w):
    return finite(np.einsum('i,i->',v,w,optimize=False))

def build(cut):
    z,w = leggauss(4*cut+20)
    w *= .5
    y = np.sqrt(1-z*z)
    n = 1+cut*2
    A = np.zeros((len(w), n))
    B = np.zeros_like(A)
    F = np.zeros((n,n))
    A[:,0] = 1.
    for l in range(1,cut+1):
        p = np.r_[np.zeros(l), math.sqrt(2*l+1)]
        k = math.sqrt(l*(l+1))
        i,j = 2*l-1,2*l
        A[:,i] = legval(z,p)
        B[:,j] = -y*legval(z,legder(p))/k
        F[i,j]=F[j,i]=k
        F[j,j]=-1.
    # Multiplication by an axisymmetric scalar plus radial Pauli term.
    def matrix(scalar,radial):
        d = w*scalar
        h = w*radial
        def add(a,weight,b):
            return finite(np.einsum('ki,k,kj->ij',a,weight,b,optimize=False))
        return finite(add(A,d+h*z,A)+add(B,d-h*z,B)+add(A,h*y,B)+add(B,h*y,A))
    assert np.linalg.norm(matrix(1.,0.)-np.eye(n))<2.e-12
    assert abs(matrix(0.,1.)[2,0]+math.sqrt(2./3))<2.e-13
    assert np.linalg.norm(mv(F+2*np.eye(n),matrix(0.,1.)[:,0]))<2.e-11
    def solve(H,W):
        # Zero of the Schur scalar, no inversion of W.
        def schur(x):
            M=H-x*W
            v=finite(np.r_[1.,np.linalg.solve(M[1:,1:],-M[1:,0])])
            return inner(M[0],v), v
        lo,hi=-.16,.16
        assert schur(lo)[0]>0>schur(hi)[0]
        for _ in range(61):
            x=(lo+hi)/2
            if schur(x)[0]>0:
                lo=x
            else:
                hi=x
        v=schur(x)[1]
        v/=math.sqrt(inner(v,mv(W,v)))
        assert np.linalg.norm(mv(H-x*W,v))<5.e-13
        return x,mv(A,v),mv(B,v)
    def measure(e,c,ang,kind):
        t=math.tanh(c)
        f=e*(1+z*.5) if kind=='shell' else e+0*z
        # T = T0 + f I + h Gamma.  h=-e*.6*z for the dipole.
        h=0*z if kind=='shell' else -e*.6*z
        eta=ang*e*(.3+z+.2*z*z)
        co,si=np.cosh(eta),np.sinh(eta)
        v=[]
        for sign in [1,-1]:
            H=F+matrix(f,h*sign)
            W=matrix(co+t*si,-sign*(si+t*co))
            v.append(solve(H,W))
        # Second column is the spin reversal of the real negative-sector profile.
        d=inner(w,np.abs(v[0][1]*v[1][1]+v[0][2]*v[1][2]))
        eig=np.array([r[0] for r in v])
        # Lower bound for B/C suffices here. At a pole use the trace.
        z0=np.array([-1.,1.])
        F0=e*(1+z0*.5) if kind=='shell' else e+0*z0
        H0=0*z0 if kind=='shell' else -e*.6*z0
        eta0=ang*e*(.3+z0+.2*z0*z0)
        theta=c+eta0
        ell=max(abs((1-F0)*np.sinh(theta)-H0*np.cosh(theta)))
        logB=.5*(math.pi*ell-math.log(2)+math.log1p(math.exp(-2*math.pi*ell)))
        # When c=0 and ang=0 the purely scalar example has d=1 exactly.
        assert logB-math.log(math.cosh(c))+math.log(d)>-5.e-12
        q=eig/d-eig**2/(2*math.cosh(c)**2)
        finite(q)
        return q.mean(),(q[1]-q[0])*.5, math.sqrt(q.prod())
    def interface(delta):
        # In the limit along the optical chart x -> 0 and
        # y = delta*z / sqrt(1 + delta^2/3).
        y0=delta*z/math.sqrt(1+delta*delta/3)
        pair=[]
        for sign in (1,-1):
            op=F+np.eye(n)+matrix(-y0/2,sign*y0/2)
            vals,vecs=map(finite,np.linalg.eigh(op))
            k=np.argmin(abs(vals-1.))
            m=vecs[:,k]
            pair.append((vals[k],mv(A,m),mv(B,m)))
        d=inner(w,np.abs(pair[0][1]*pair[1][1]+pair[0][2]*pair[1][2]))
        x=min(p[0] for p in pair)
        # 1/d bounds the gain from above. No residual is required.
        return (1-x)/delta,(1-d)/delta**2,(.5-x/d+x*x/2)/delta**2
    return measure,interface

def run():
    print('Axial spin sectors. Angular truncations are numerical checks only.')
    (a,j),(b,k)=build(8),build(14)
    count=0
    drift=0.
    for case in ['shell','dipole']:
        errs=[]
        for e in [.02,.01,.005,.0025,.00125]:
            worst=0.
            for c in [0.,-1.5,1.5,-5.,5.,-35.,35.]:
                for h in [0.,-.75,.8]:
                    v=a(e,c,h,case)
                    u=b(e,c,h,case)
                    drift=max(drift,max(abs(np.subtract(u,v))))
                    E,P,M=u
                    if case=='shell':
                        ext=e-e*e*(1+1/36)/2
                        err=max(abs((ext-Q)/e**2-1/36) for Q in (E,M))
                    else:
                        err=max(abs(E/e-1),abs(P/e-.2))
                    count+=1
                    worst=max(worst,err)
            print('%-8s epsilon %.5f   max scaled error %.6e'%(case,e,worst))
            errs.append(worst)
        assert errs[-1]<.002 and errs[-1]<.12*errs[0]
    print('Compared parameter sets',count)
    assert drift<2.e-12
    print('All matrix-component changes from cutoff 8 to 14 < 2e-12.')
    for c in (0.,35.,-35.):
        e=.00125
        E,P,M=b(e,c,.8,'shell')
        print('c=%g    shell gap / epsilon^2 = %.7f    target %.7f'%
              (c,(e-e*e*(1+1/36)/2-E)/e**2,1/36))
    target=(1/6,1/81,1/648)
    print('Interface test, three scaled coefficients')
    for delta in [.1,.05,.025,.0125,.00625,.003125,.0015625]:
        coeff=k(delta)
        print('delta %.7f   %.9f   %.9f   %.9f'%(delta,*coeff))
        assert max(abs(np.subtract(j(delta),coeff)))<3.e-8
    print('limits            %.9f   %.9f   %.9f'%target)
    assert max(abs(np.subtract(coeff,target)))<.0005
    assert abs(coeff[2]-target[2])<.0001 and coeff[2]>0
    print('PASS')
if __name__=='__main__':run()

