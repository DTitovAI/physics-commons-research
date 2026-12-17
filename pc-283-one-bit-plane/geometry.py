"""Independent numerical attempts to break the circle reduction and strip bounds."""
import numpy as np

def check(n,seed):
    g=np.random.default_rng(seed)
    # rows indexed by state. Units use the third Schmidt axis
    z=np.array([0.,0.,1.])
    c=g.uniform(1e-7,.26,(n,1))
    s=np.sqrt(1-c*c)
    T=np.column_stack([s,-s,np.ones_like(s)])
    def unit(x):return x/np.linalg.norm(x,axis=1,keepdims=True)
    def dot(x,y):return (x*y).sum(axis=1,keepdims=True)
    V=unit(g.normal(size=(n,3)))
    v=unit(np.cross(V,z))
    u=np.cross(v,V)
    b=c*z
    h=dot(u,b)
    assert h.min()>=0
    q=np.sqrt(1-h*h)
    R=(b-h*T*u)/q**2
    A=(T*u-h*b)/q**2
    B=T*v/q
    y=unit(g.normal(size=(n,3)))
    assert (abs(dot(R,y))+np.hypot(dot(A,y),dot(B,y))).max()<1+1e-12
    a=g.uniform(-np.pi,np.pi,(n,1))
    bad=0
    for sign in (-1,1):
        x1=sign*np.cos(a)
        x2=sign*np.sin(a)
        obs=(b+T*(x1*u+x2*v))/(1+h*x1)
        out=R+(A*(h+x1)+q*B*x2)/(1+h*x1)
        assert abs(obs-out).max()<2e-12
        bad+=np.count_nonzero(np.linalg.norm(obs-(out-R),axis=1)>1e-4)
    assert bad>n
    print('Tilted planar steering tests passed for both signs on',n,'inputs.')
    print('Control omitting the scalar part detected in',bad,'of',n*2,'comparisons.')
    # Direct quadrature for truncated angular weights.
    t=g.uniform(0,np.pi,(n,1))
    cutoff=np.minimum(.1,c**(1/3)/2)
    delta=cutoff/500
    r=np.where(g.random((n,1))>.5,cutoff,g.uniform(cutoff,1))
    V=np.sqrt(1-r*r)*g.choice([-1,1],(n,1))
    sign=g.choice([-1,1],(n,1))
    beta=delta*g.choice([-1,1],(n,1))
    K=np.pi*(1-c*c)/(4*(1-(c*np.cos(t))**2)**1.5)
    # integrate over polar angles in each cap
    nodes,w=np.polynomial.legendre.leggauss(24)
    angle=np.arcsin(cutoff)*(1+nodes)/2
    tiny=np.sin(angle)
    cap=(w*(1-c*c)*tiny**2/(1-(c*tiny*np.cos(t))**2)**2).sum(axis=1,keepdims=True)*np.arcsin(cutoff)/2
    F=2*K/(1-c)*np.maximum(0,np.abs(np.cos(t-a))-c*abs(np.cos(t)))
    live=abs(np.sqrt(1-beta**2)*sign*np.cos(t-a)+beta*V/r)
    for m in (0,1.13*cutoff**3):
        H=2*(K-cap)/(1-c)*(np.maximum(0,live-c*abs(np.cos(t)))+2*m/.997*np.maximum(0,sign*np.cos(t)))
        assert abs(H-F).max()<.01 and H.max()<2
    print('Exterior perturbation diagnostic passed, including the cap edge.')
if __name__=='__main__':check(8192,283)
