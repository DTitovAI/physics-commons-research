"""Independent numerical diagnostics of the analytic estimates. Requires Python and NumPy."""
import numpy as np

rng = np.random.default_rng(77190344)
I = np.eye(2)
X = np.array([[0,1],[1,0]])
Y = np.array([[0,-1j],[1j,0]])
Z = np.diag([1.,-1.])
P = [I,X,Y,Z]
J = np.kron(Y,Y)
operators = np.array([[np.kron(a,b) for b in P] for a in P])
def sv(M):
    return np.linalg.svd(M,compute_uv=False)
def gap(M):
    p,q = sv(M)
    return p-q
def coeff(R):
    return np.einsum('abij,ji->ab',operators,R).real
def test(G,aa,bb):
    G = G/np.linalg.norm(G)
    R = G @ G.conj().T
    r = coeff(R)
    a,b,T = r[1:,0],r[0,1:],r[1:,1:]
    powers = np.array([aa,bb])
    data = np.r_[aa*a,bb*b,(aa*bb*T).ravel()]
    mu = sv(G.T @ J @ G)
    L,C = mu[0]+mu[1],mu[0]-mu[1]
    H = T-np.outer(a,b)
    assert abs(np.linalg.det(H)+(L*C)**2)<2.e-13
    for v,t in [(a,H),(b,H.T)]:
        h = 1-v@v
        if h>1.e-7:
            W = np.eye(3)+np.outer(v,v)/(np.sqrt(h)*(1+np.sqrt(h)))
            assert np.max(np.abs(sv(W@t)[:2]-[L,C]))<3.e-9
    def rot(v):
        return np.linalg.eigh(sum(x*M for x,M in zip(v,P[1:])))[1][:,::-1]
    U = np.kron(rot(a),rot(b))
    A = (aa*bb)*(U.conj().T @ R @ U)
    t = A[0,0].real
    h,j,g = A[1:,0]
    assert t>0 and abs(A[3,1]+j)+abs(A[3,2]+h)<1.e-12
    S = A[1:,1:]-np.outer(A[1:,0],A[0,1:])/t
    p,q,s = S[0,1],S[2,1],S[2,0]
    assert abs(S[1,1]*s-p.conjugate()*q)<1.e-13
    assert abs(s+j+g*h.conjugate()/t)<1.e-13
    lam,D = np.linalg.eigh(S)
    vec = D[:,-1]*np.sqrt(max(0,lam[-1]))
    if abs(vec[1])>0:
        vec *= np.exp(-1j*np.angle(vec[1]))
    u,v,w = vec
    z = np.sqrt(t)*w-(h*v+j*u)/np.sqrt(t)
    M = np.array([[2*(g-h*j/t),z],[z,-2*p]])
    assert abs(gap(M)-aa*bb*C)<1.e-8
    return data,powers,C,abs(S[1,1]*s-p*q)
def ratio(A,B):
    e = np.linalg.norm(A[0]-B[0])
    d = np.linalg.norm(A[1]-B[1])
    F = abs(A[2]-B[2])
    return F/(e**(2/3)+np.sqrt(e)*d**.25),e,d,F

# The two-scale family of Zhang and Cui, proof.md section 7.
def two_scale(t,z,r):
    p = r*t
    q = z*(1-p**2)/r
    w = t*z*(1-p**4)/r
    G = np.array([[1.,0],[0,p],[0,q],[-p*q,w]])
    G /= np.linalg.norm(G)
    K = coeff(G@G.T)
    a,b = K[1:,0],K[0,1:]
    def turn(v):
        angle = np.arctan2(v[0],v[2])/2
        return np.array([[np.cos(angle),np.sin(angle)],[-np.sin(angle),np.cos(angle)]])
    return test(np.kron(turn(a),turn(b))@G,.5/np.linalg.norm(a),.5/np.linalg.norm(b))

for special in (np.eye(4)[:,:2],np.eye(4)[:,[0,2]],np.eye(4)[:,[0,3]],
                np.array([[1,0],[0,0],[0,0],[0,0]]),
                np.array([[1,0],[0,0],[0,0],[1,0]])):
    test(special,1/3,2/3)
print('5 degenerate controls passed')
bad = 0
worst = 0.
for i in range(1800):
    a = rng.normal(size=(4,2))+1j*rng.normal(size=(4,2))
    if i%3==0: a[:,1] = 0
    if i%3==1: a[1:] *= 10**rng.uniform(-4,-.3)
    v = rng.uniform(1/3,2/3,size=2)
    r = test(a,*v)
    h = 10**rng.uniform(-6,-1)
    B = test(a+h*(rng.normal(size=(4,2))+1j*rng.normal(size=(4,2))),
             *np.clip(v+h*rng.normal(size=2),1/3,2/3))
    worst = max(worst,ratio(r,B)[0])
    bad += r[3]>1.e-7
assert bad>100
print('1800 complex pairs passed. Largest sampled modulus ratio %.6g.'%worst)
print('Wrong conjugation detected in',bad,'first endpoints.')
print('t z e/(t*z*z) d/(t*t) F/(t*z) modulus_ratio')
for i,j in [(4,4),(5,8),(6,9),(6,12),(7,14),(7,17)]:
    t,z = 2.**-i,2.**-j
    v,e,d,F = ratio(*[two_scale(t,z,r) for r in (1,2)])
    assert .7<F/(t*z)<1.3 and .1<e/(t*z*z)<25 and .1<d/t**2<18
    print(' '.join('%.7g'%a for a in (t,z,e/(t*z*z),d/t**2,F/(t*z),v)))

def c(x,y,z):
    return gap(np.array([[x,z],[z,y]]))
worst = 0.
for i in range(4000):
    x,y,z = 10**rng.uniform(-5,2,size=3)*np.exp(2j*np.pi*rng.random(3))
    if i%4==0: z = np.sqrt(x*y)
    if i%4==1: y = x
    zp = z*(1+10**rng.uniform(-4,.4)*np.exp(2j*np.pi*rng.random()))
    L = abs(c(x,y,z)-c(x,y,zp))
    R = abs(y)*abs(z-zp)/max(abs(z),abs(zp))
    assert L<10*R+2.e-11
    if R>1.e-8: worst = max(worst,L/R)
print('4000 relative gap tests passed. Largest sampled relative ratio above cutoff %.6g.'%worst)
print('Finite diagnostics only. No optimization over the continuum.')
