"""Finite diagnostics for PC-976. Python 3 and NumPy. No numerical proof claims."""
import math
from fractions import Fraction as F
import numpy as np
np.seterr(all='raise')
rng=np.random.default_rng(976)
def mm(a,b):
    return np.einsum("ij,jk->ik",a,b,optimize=False)
def adj(a):
    return a.T.conj()
def rms(a):
    return np.linalg.norm(a)/math.sqrt(2.)
def project(z,c,r):
    d=rms(z-c)
    if d<=r:return z.copy()
    return c+(z-c)*(r/d)
def H(a,w):
    return a*w-w*w/2 if w<a else a*a/2
def answer(levels,vs,kin,spin,C,B):
    # Each row holds labels 0 through 3 for one lift.
    if B==0:return np.full(2,C/2)
    w=max(range(len(levels)),key=lambda i:levels[i][1])
    u0,u,v,u3=levels[w]
    gaps=[u-u0,u3-v]+[u-lev[1] for i,lev in enumerate(levels) if i!=w]
    delta=min(gaps)/2.
    assert delta>=0
    s,t=np.min(vs,axis=0)
    e=.5*(H(kin,min(u,s))+H(kin,min(max(l[2] for l in levels),t)))
    l=np.array([e,e])
    if delta>0:
        a=spin[w]
        z=H(a,min(u,s))
        y=min(H(a,v),H(a,t),z+H(a,v)-H(a,u))
        l=project(np.array([z,y]),e,kin*min(delta,1/a))
    return project(l,C/2,B/2)
def rounding():
    count=0
    for b in np.linspace(-4.,4.,61):
        a=math.hypot(1,b)
        for f in np.linspace(-1,1,101):
            k=f*a
            xy=(k-b)*(k+b)
            # normalize ingoing ray where possible
            x=xy*math.copysign(1,k-b)
            y=math.copysign(1,k-b)
            t=math.hypot(1,(x-y)/2)
            j=(x+y)/2
            q=t-j
            r=t-abs(j)
            z=answer([[-t-j,q,q,math.hypot(2,(x-y)/2)-j]],[[r,r]],t,[t],1.,abs(xy))
            assert np.max(abs(z-(1-xy)/2))<1.e-11
            count+=1
    print('round grid',count)
def adversarial():
    N=12000
    for i in range(N):
        l=np.sort(rng.normal(size=(4,4)),axis=1)
        l[1,1:]=abs(l[1,1:])
        l[1,:].sort()
        if i%4==0:l[1,:]=[0,0,0,0]
        if i%8==0:l[:]=l[1]
        v=np.sort(abs(rng.normal(size=(4,2))),axis=1)
        kin=1+float(rng.random())*4
        spin=1+rng.random(4)*6
        C,B=rng.random(2)*3
        z=answer(l,v,kin,spin,C,B)
        assert z[1]>=z[0]-1.e-13 and z[0]>=-1.e-13 and rms(2*z-C)<=B+1.e-12
        # A flat trace can arise in a different lift from the signed winner.
        v[3]=0
        assert rms(answer(l,v,kin,spin,C,max(B,C)))<2.e-14
    print('ordered cone, radial bound and cross-lift flat tests',N)
    # Isolated level, exterior gap approaching zero, arbitrary large gain.
    for t in [1.e-2,1.e-4,1.e-7,0.]:
        for a in [1.,5.,1.e9]:
            s=answer([[-1,.4,.9,.9+t]],[[2.,3.]],1.,[a],1,10.)
            assert rms(s-(H(1,.4)+H(1,.9))/2)<=t/2+1.e-14
        for a in [1.,1.e10]:
            z=answer([[-5,.3,.7,4]],[[1.,2.]],1.,[a],1,t)
            assert rms(z-.5)<=t/2+1.e-14
    # Two competing lifts with unrelated gains and reversed order of the winner.
    for t in [0.,1.e-7,-1.e-7]:
        s=answer([[-1,.25+t,.8,2],[-1,.25,.9,2]],[[.8,1],[.8,2]],1.,[2.,21.],1.,8.)
        assert rms(s-.5*(H(1,.25)+H(1,.9)))<2.e-7
    print('gap, winner and vanishing radius limits OK')
def magnetic():
    # Test a generic complex dipole at the tangency of the optical ball.
    E=1.4
    V=np.array([[.16,.54-.32j],[.54+.32j,-.16]])
    I=np.eye(2)
    H0=E*I+V
    for t in [1.e-2,1.e-3,1.e-4,1.e-5]:
        q=t*H0
        b=1-2*E*t
        m=.5*I+(q-.5*I)*min(1.,b/rms(2*q-I))
        e=rms(m/t-H0)
        # Deliberate wrong norm: the smaller eigenvalue is raised by first order.
        l=np.linalg.eigvalsh(q)
        bad=max(0.,(.5-b/2)-l[0])/t
        assert e<t and bad>.6
        assert np.linalg.norm(m-t*H0)<2*t*t
        print('radius test %.0e, scaled matrix error %.4e, wrong norm %.4f'%(t,e,bad))
def threshold():
    # Test the inertia count by diagonalizing full indefinite matrices
    # independently of the singular values used to predict the crossings.
    seen=set()
    for i in range(1200):
        n=5
        A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        x,y=rng.normal(size=(2,n))*2.
        if i%2==0:x,y=-abs(x),-abs(y)
        inv=np.linalg.inv(A)
        sx=np.sqrt(np.maximum(-x,0))
        sy=np.sqrt(np.maximum(-y,0))
        sv=np.linalg.svd(sx[:,None]*inv*sy[None,:],compute_uv=False)
        loss=np.count_nonzero(sv>=1)
        T=np.block([[-np.diag(x),adj(A)],[A,-np.diag(y)]])
        count=np.count_nonzero(np.linalg.eigvalsh(T)<0)-n
        assert count>=-loss
        if i%2==0:
            seen.add(int(loss))
            assert count==-loss
        fx,fy=rng.normal(size=(2,n))
        U=np.exp(fx/2)
        W=np.exp(fy/2)
        changed=A/W[:,None]*U[None,:]
        other=np.linalg.svd((sx*U)[:,None]*np.linalg.inv(changed)*(sy/W)[None,:],compute_uv=False)
        assert np.max(abs(other-sv))<1.e-9
    assert len(seen)>=3
    print('inertia and boost tests 1200, exact crossing counts observed',sorted(seen))
    # Use t=s^2/L^2 as an exact rational coordinate. Ricci after multiplying by L^2.
    for i in range(1001):
        t=F(2*i,3000)
        der=1-3*t
        radial=12/(1-t)
        angular=(12-15*t)/(1-t)**2
        density=(radial+2*angular)/2
        assert min(density-abs(e-density) for e in (radial,angular))>0
        if 1>t>0:assert (1-der**2==0)==(i==1000)
    assert der==-1
    # Strict negative cut, zero is not counted.
    assert np.count_nonzero(np.array([0.,0.,2.,2.])<0)-2==-2
    print('warped ball 1001 exact nodes, endpoint beta=1')
if __name__=='__main__':
    rounding()
    adversarial()
    magnetic()
    threshold()
    print('PASS')

if __name__ == '__main__':
    # Rational light-cone coordinates. The normal rapidity of the test vector
    # relative to the bisector is log(w), and t=z^2.
    from fractions import Fraction as Fr
    trials=0
    for k in range(1,21):
        z=Fr(1,2**k)
        for j in range(1,40):
            w=Fr(j,20)
            for mu in (Fr(1), Fr(1-z*z/9,2),Fr(5,4)):
                e1=mu*(w/z+z/w)/2
                e2=mu*(z*w+1/(z*w))/2
                sharp=mu*(1+z*z)/(2*z)
                assert max(e1,e2)>=(e1+e2)/2>=sharp
                assert (max(e1,e2)==sharp)==(w==1)
                trials+=1
    print('bisector rational cases',trials)
