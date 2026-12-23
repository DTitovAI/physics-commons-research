"""Deterministic dimensionless template and distinguishability tests. Frequencies in mHz."""
import numpy as np
from math import pi,sqrt,log
G = 4/3
cs = 1/sqrt(3)
alpha = 2.15
u,r,K,s,N,v = .0165,.01,.10,.02,2.,.8
X = u/r
Delta = abs(v-cs)/max(v,cs)
a,c,b = .2*X,.5*X/Delta,2.2*X
t = X*sqrt(s/G)/N
d = u/(2*pi*t)
def A(k,R):
    return k*k*R*min(1.,R*sqrt(G/k))
def kin(am,R):
    return sqrt(am/R) if am<=G**2*R**5 else (am/(sqrt(G)*R**2))**(2/3)
def sound(f,k,R):
    area = pi/2*a*a*c**4/(a**4+c**4)*((a*a+c*c)/(sqrt(2)*c)-a)
    return .11*A(k,R)*f**3/((1+(f/a)**2)*(1+(f/c)**4)*area)
def q(z):
    return np.log1p(z)/z
def stress(f):
    return (1+(f/b)**alpha)**(-11/(3*alpha))
def turb(f,U,S,T,exact=True):
    z = U/(2*pi*np.maximum(f,T))
    response = np.log1p(z)**2 if exact else (U/(2*pi*T))**2/(1+(f/T)**4)**.5
    return 3*.085*S*S*(f/X)**3*stress(f)*response
def scale(lam):
    return u/lam**2,r/lam**2,K*lam**(8/3),s*lam**2,N*lam
def relative(U,f):
    return 2*np.log(q(U/(2*pi*np.maximum(f,t)))/q(u/(2*pi*np.maximum(f,t))))
def run():
    for small in (.00004,G*r*r,.1):
        assert abs(kin(A(small,r),r)/small-1)<1e-12
    alt = cs*(1-Delta)
    assert abs(abs(alt-cs)/cs-Delta)<1e-13
    print("Breaks a,c,b,t (mHz)",*(round(z,7) for z in [a,c,b,t]))
    print("Wall branches",round(alt,6),v,"duration",round(d,7))
    U,R,k,S,n = scale(1.2)
    assert 0<S<k<1 and G*R*R<k and abs(U/R-X)<1e-14
    T = X*sqrt(S/G)/n
    assert abs(t-T)<1e-13
    f = np.geomspace(.04,30.,160)
    sw = sound(f,K,r)
    ref = turb(f,u,s,t)
    change = turb(f,U,S,T)
    assert np.max(abs(sound(f,k,R)/sw-1))<2e-14
    assert np.max(abs(turb(f,U,S,T,False)/turb(f,u,s,t,False)-1))<2e-14
    ratio = np.log(change/ref)
    assert np.max(abs(ratio-relative(U,f)))<2e-14
    assert np.max(np.diff(ratio))<1e-14
    eps = np.max(abs(ratio))/2
    floating = np.ptp(ratio)/4
    middle = np.sqrt(change*ref)
    for arr in (change,ref):
        assert max(abs(np.log(middle/arr)))<=eps+1e-13
    print("T values GeV",100,round(100*U/u,4))
    print("Overlap log radii fixed/free amplitude",round(eps,8),round(floating,8))
    print("Max fractional difference of sums","%.7g"%max(abs((change-ref)/(sw+ref))))
    # Invert the high-branch shape of the isolated component at two finite frequencies.
    w = np.array([.24,2.4])
    val = turb(w,u,s,t)/(w*stress(w))
    a0,a1 = .0001,.2
    for _ in range(65):
        x = (a0+a1)/2
        h = q(x/(2*pi*w))**2
        if h[0]/h[1]>val[0]/val[1]: a0=x
        else: a1=x
    assert abs(x/u-1)<1e-11
    print("Recovered u (mHz)",round(x,9))
    # Constant plateau equality: change r and u, keep X,s,d and compensate N.
    assert np.max(abs(turb(f[f<t/2],U,s,t*U/u)/ref[f<t/2]-1))<1e-12
    # Illustrative foreground and smooth calibration columns, free offsets.
    peak = max(sw+ref)
    extra = f**(2/3)
    gal = extra*np.exp(-(f/1.5)**1.4)*(1+np.tanh((2.1-f)/.6))
    acc, opt = f**(-1),f**3
    B = np.column_stack([extra,gal,acc,opt])
    assert np.linalg.matrix_rank(B)==4
    dev = (change-ref)/peak
    proj = B @ np.linalg.lstsq(B,dev,rcond=None)[0]
    h = dev-proj
    assert max(abs(B.T @ h)/np.linalg.norm(B,axis=0))<1e-10
    assert 0<np.linalg.norm(h)<np.linalg.norm(dev)
    print("Euclidean separation / peak, before and after nuisance fit",
          "%.7g"%np.linalg.norm(dev),"%.7g"%np.linalg.norm(h))
    # Local Jacobian rank with free alpha and effective turnover in the band.
    def model(z):
        u0,x0,k0,s0,D,t0,al = np.exp(z)
        ai,ci,bi = .2*x0,.5*x0/D,2.2*x0
        area = pi/2*ai**2*ci**4/(ai**4+ci**4)*((ai**2+ci**2)/(sqrt(2)*ci)-ai)
        y = .11*A(k0,u0/x0)*f**3/((1+(f/ai)**2)*(1+(f/ci)**4)*area)
        y += .255*s0**2*(f/x0)**3*(1+(f/bi)**al)**(-11/(3*al))*np.log1p(u0/(2*pi*np.maximum(f,t0)))**2
        return y/peak
    z = np.log([u,X,K,s,Delta,t,alpha])
    assert np.max(abs(model(z)-(sw+ref)/peak))<1e-13
# Differentiate the template analytically before interpreting a small singular value.
    w1,w2,wb = [(f/bb)**p/(1+(f/bb)**p) for bb,p in [(a,2),(c,4),(b,alpha)]]
    area_c = 4-4*c**4/(a**4+c**4)+(c-a*a/c)/((a*a+c*c)/c-sqrt(2)*a)
    chi = u/(2*pi*np.maximum(f,t))
    h0 = chi/((1+chi)*np.log1p(chi))
    da = 11/3*(np.log1p((f/b)**alpha)/alpha-wb*np.log(f/b))
    J = np.column_stack([2*sw+2*h0*ref,(-5+2*w1+4*w2)*sw+(-3+11/3*wb)*ref,
                         1.5*sw,2*ref,(area_c-4*w2)*sw,-2*h0*ref*(f<t),da*ref])/peak
    H = np.column_stack([J,B])
    H /= np.linalg.norm(H,axis=0)
    vals = np.linalg.svd(H,compute_uv=False)
    print("Analytic unit-column joint rank",np.linalg.matrix_rank(H),
          "smallest singular value","%.5g"%vals[-1])
    assert np.linalg.matrix_rank(H)==11
    for step in [1e-5,3e-6]:
        jac = np.column_stack([(model(z+h)-model(z-h))/(2*step) for h in np.eye(7)*step])
        rel = max(np.linalg.norm(jac-J,axis=0)/np.linalg.norm(J,axis=0))
        est = np.column_stack([jac,B])
        check = np.linalg.svd(est/np.linalg.norm(est,axis=0),compute_uv=False)
        assert rel<1e-6 and abs(check[-1]/vals[-1]-1)<.005
    print("Two finite-difference cross-checks passed.")
if __name__=="__main__":
    run()

from fractions import Fraction as F

def cube_upper(p):
    # Upward round the cube root of p in [0,1].
    den = 10**12
    lo,hi = 0,den
    while hi-lo>1:
        m = (lo+hi)//2
        if m**3*p.denominator>=p.numerator*den**3:
            hi = m
        else:
            lo = m
    z = F(hi,den)
    assert z**3>=p
    return z

def ideal_spectrum_bound():
    # Every decimal in this function is converted from a string or integers.
    exposure = F(4*36525*864,1000)
    a,c,b,t,z,v = map(F,('.33','2.96','3.63','.101','.00263','.000804'))
    area_upper = F(11,7)*a**2*((F('2.97')+a*a/c)/F('1.41')-a)
    A_lower = F('.11')*F('.1')**2*F('.01')**2*F('3.65')
    assert F('.255')*F('.02')**2*area_upper < 18*F('1.65')**3*A_lower
    assert F('.0165')/F('6.28')<z
    assert F('.0165')*(1-F(25,36))/F('6.28')<v
    x,y = F(0),t
    upper = F(0)
    count = 0
    while x<500:
        stress_bound = F(1) if x<=b else cube_upper((b/x)**11)
        H = 18*(1+(y/a)**2)*(1+(y/c)**4)*stress_bound*(z/max(x,t))**2
        change = H/(1+H)*v/(max(x,t)-v)
        value = 3*(1+exposure*(y-x))*change**2/2
        scale = 10**15
        upper += F(-((-value.numerator*scale)//value.denominator),scale)
        count += 1
        x,y = y,min(F(500),y*F(11,10))
    assert upper<F(3,10000)
    assert (1-2*F('.4938'))**2>upper/2
    print("Four-year ideal Gaussian bins through 0.5 Hz",int(exposure*500),
          "intervals",count,"KL upper",str(upper),"equal-prior error > 0.4938")

if __name__=="__main__":
    ideal_spectrum_bound()
