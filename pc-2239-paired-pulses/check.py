"""Internal consistency checks. Run with Python 3 and NumPy, assertions enabled."""
import numpy as np
assert __debug__
L=40
n=2*L
sites=np.arange(-L,L)
p=(sites>=0).astype(float)
P=np.diag(p)
I=np.eye(n)
S=np.eye(n,k=-1)
z=-2j
dt=.21

def pulse(h):
    # F=(exp(i z t) exp(-i H t)-1)/(-i t) by a direct matrix series
    H=h+z*I
    assert np.linalg.eigvalsh((H.conj().T-H)/(2j)).min()>.2
    T=I.astype(complex)
    U=T.copy()
    for k in range(1,29):
        T=T @ H*(-1j*dt/k)
        U+=T
    return (np.exp(1j*z*dt)*U-I)/(-1j*dt)

def readout(F,M,w):
    band=np.arange(L-w,L+w)
    Y=F[band,:]
    D=p[band,None]*Y-Y*p[None,:]
    Sigma=Y @ M @ Y.conj().T
    C=D @ M @ Y.conj().T
    assert np.linalg.eigvalsh(Sigma).min()>.01
    ratio=np.linalg.solve(Sigma.T,C.T).T
    return np.trace(ratio),ratio,np.trace(C)

def correlated():
    return I+.47*np.fliplr(I)+.11*np.diag(np.cos(sites))

def shifts():
    # At the origin of the shifted spectrum the open propagation filter is singular.
    for r in [-3,-1,1,2]:
        h=np.eye(n,k=-r)
        F=pulse(h)
        assert np.linalg.matrix_rank(F)<n
        for M in [I,correlated()]:
            y,_,_=readout(F,M,14)
            assert abs(y-r)<1.e-7,(r,y)
    print("PASS: both orientations and multi-site shifts with a singular open-chain filter")

def disorder():
    h=S @ np.diag((1+.15*np.sin(sites))*np.exp(.37j*sites))
    h=h+.22*np.diag(np.cos(1.71*sites))+.05j*S.T
    # On the infinite chain a lower bound for the point gap is .85-.22-.05=.58.
    assert dt*1.42<np.log(1.5)
    F=pulse(h)
    for M in [I,correlated()]:
        y,_,_=readout(F,M,14)
        assert abs(y-1)<1.e-7,y
    # Loss of calibration of unnormalized currents under a drive rescaling
    a,_,u=readout(F,I,12)
    b,_,v=readout(F,1.7*I,12)
    assert abs(a-b)<1.e-10 and abs(u-v)>.1
    print("PASS: finite-time readout on a disordered nonnormal chain and invariance to drive covariance")

def halves():
    F=pulse(S)
    w=9
    a,D,_=readout(F,I,w)
    R=F[L-w:L+w,:]
    right=R @ P @ R.conj().T
    total=R @ R.conj().T
    assert abs(w-np.trace(np.linalg.solve(total,right))-a)<1.e-11
    # Unitary mixing across two ports on one side of the cut sends weight
    # out of the first observed port, preserving the total.
    U=I.copy()
    U[L:L+2,L:L+2]=np.array([[.6,-.8],[.8,.6]])
    b,D2,_=readout(pulse(U @ S @ U.T),I,w)
    assert abs(b-a)<1.e-10
    assert abs(D[w,w]-D2[w,w])>.5
    # Driving only one side without an adequate covariance invalidates the inverse.
    assert np.linalg.matrix_rank(right)<len(right)
    print("PASS: separate half-drives, failure of a one-port counter and deficient excitation")

def empirical():
    rng=np.random.default_rng(55021)
    h=.93*S+.23*I
    F=pulse(h)
    M=correlated()
    X=np.linalg.cholesky(M) @ ((rng.standard_normal((n,320))+1j*rng.standard_normal((n,320)))/np.sqrt(2))
    w=8
    band=np.arange(L-w,L+w)
    Y=F[band,:] @ X
    D=p[band,None]*Y-F[band,:] @ (p[:,None]*X)
    cov=Y @ Y.conj().T
    cross=D @ Y.conj().T
    est=np.trace(np.linalg.solve(cov,cross))
    assert abs(est-1)<.01,est
    # A masked pulse independent of the first one misses the cross term.
    false=np.trace(np.linalg.solve(cov,(p[band,None]*Y) @ Y.conj().T))
    assert abs(false-w)<1.e-10 and abs(false-est)>5
    print("PASS: paired complex pulses and a negative control dropping the required cross term")

shifts()
disorder()
halves()
empirical()

def apparatus_bounds():
    import math
    M,sigma,m,b,t,v,w=1.42,.58,.4,1.6,.21,.03,800
    K=lambda v: math.expm1(t*M*math.exp(v))/t
    k,kp=K(0),K(2*v)
    g1=2*math.exp(-v/2)/(1-math.exp(-v))
    g2=(1+math.exp(-v))/(1-math.exp(-v))
    Bv=4*kp*g1*g2/sigma
    assert t*M<math.log(1.5) and kp-k<.13<sigma/4
    assert k<1.66 and kp<1.78 and max(g1,g2)<67 and Bv<56000
    eps=2/t*(t*M)**17/math.factorial(17)/(1-t*M/18)
    assert 4*b*k*eps<1.e-15
    a=m*sigma**2/4
    error=1.e-8
    bound=Bv*math.exp(-v*w)*(1+b*k*k/a)+2*w/(a-error)*(error+2*b*k*k*error/a)
    assert bound<.14
    print("PASS: finite-apparatus constants, truncation tail and rounding budget in Section 4")
apparatus_bounds()
