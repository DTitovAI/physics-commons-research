"""Exact rational certificate and separate finite checks for PC-4705."""
from fractions import Fraction as F
import numpy as np
from itertools import product

def certificate():
    g,h,D,z,b,r,lo,hi = map(F,('.01','.00001','.005','.00501','.98','.00004','.645','.668'))
    assert h*h+D*D<z*z and 1-F('.01')*F(5,3)>b
    assert (F('1.515')/b)**2<F('2.4')
    assert F('2.4')*z**3/b**2/(1-(z/b)**2)<r*g
    assert (1+F('3.4')*h/g+r)**2+(lo*D/g+r)**2<F(10,9)
    assert (F(1,3)+r)*g/D<hi
    Q=F('1.69')
    assert F('1.62')*F(101,99)**2<Q and lo<Q-1
    lower=lo*(1-((Q-1)**2+lo**2/3)/Q**2)
    path=F('0.81')*625/337
    up_path=hi/(path*F(99,101)**2)
    up_fork=hi/(F('1.62')*F(99,101)**2)
    beta=F(4,3)+D
    assert F('1.44')*F('.99')*beta/(beta**2+h*h)>F('1.06')
    up_star=2*g/3/(F('.02')*F('1.06'))
    assert lower>F('.506') and up_path<F('.463') and up_fork<F('.430') and up_star<F('.315')
    assert lower-up_path>F('.043') and lower-up_star>F('.191')
    assert (g/(g+h*F('2.62')))**2>F('.994')
    assert (g*h/F('.405'))**2<F('1e-12')
    # Distances from the four target frequencies to the unperturbed closed spectrum
    A=F('1.81')
    B=F(16,9)+F('1.44')
    for x,sgn in [(F('1.21'),1),(F('1.44'),-1)]:
        assert sgn*((A-x)*(B-x)-F('1.08')**2)>0
    assert A>F('1.21') and B>F('3.2')
    assert 2*(F(9,4)+F(25,9))<F('3.2')**2
    eps=F('.037')+h
    assert (g*eps/(F('.1')*(F('.1')-eps)))**2<F('.0036')
    print("Rational bounds, decimal displays only")
    for tag,val in [('wall lower',lower),('path upper',up_path),('fork upper',up_fork),('star upper',up_star)]:
        print(tag,"%.8f"%float(val))

def layout(name):
    a=np.array([.9,1.2])
    f=np.array([1.,4/3])
    P=np.linalg.norm(a)
    R=np.array([[a[0],a[1]],[-a[1],a[0]]])/P
    G=R @ np.diag(f*f) @ R.T
    if name=="star":
        return np.r_[0.,f,-f],[(0,i+1,t) for i,t in enumerate(np.tile(a,2)/np.sqrt(2))]
    if name=="wall":
        V=np.diag(f)
        c=a
    else:
        c=np.array([P,0.])
        V=np.linalg.cholesky(G) if name=="path" else np.linalg.cholesky(G[::-1,::-1])[::-1,::-1]
        assert np.allclose(V @ V.T,G)
    w=np.linalg.solve(V,c)**2
    assert abs(sum(w)-1.62)<1e-13
    print(name,"outer weights","%.8f %.8f"%tuple(w))
    return np.zeros(5),[(0,i+1,p) for i,p in enumerate(c) if p]+[
        (i+1,j+3,V[i,j]) for i,j in product(range(2),repeat=2) if V[i,j]]

def amplitude(design,f,delta,mult):
    offset,edges=design
    assert len(edges)==4
    g,h=.01,.00001
    A=(h+1j*(np.asarray(delta)+offset-np.asarray(f)[...,None]))[...,None,:]*np.eye(5)
    A[...,0,0]+=g
    for j,(b,c,v) in enumerate(edges):
        A[...,b,c]=A[...,c,b]=1j*v*mult[...,j]
    return g*np.linalg.inv(A)[...,0,0]

def run():
    names=['wall','path','fork','star']
    models=[layout(name) for name in names]
    f=np.r_[0,1,-1,4/3,-4/3,np.linspace(-3,3,1501)]
    ref=amplitude(models[0],f,np.zeros(5),np.ones(4))
    assert abs(ref[0])**2>.994 and np.max(abs(ref[1:5])**2)<1e-12
    for obj in models:
        trial=amplitude(obj,f,np.zeros(5),np.ones(4))
        assert np.max(abs(ref-trial))<1e-9
        for common in [-.005, .003]:
            assert abs(amplitude(obj,0.,np.full(5,common),np.ones(4))-
                       amplitude(models[0],-common,np.zeros(5),np.ones(4)))<1e-10
    print("Nominal transfer, four notches and common shift passed")
    corners=np.array(list(product([-1.,1.],repeat=9)))
    rng=np.random.Generator(np.random.PCG64(1844705))
    U=rng.uniform(-1.,1.,(60000,9))
    for name,obj in zip(names,models):
        for grid in (corners,U):
            d=.005*grid[:,:5]
            mult=1+.01*grid[:,5:]
            wave=amplitude(obj,0.,d,mult)
            for notch in f[1:5]:
                assert np.max(abs(amplitude(obj,notch,d,mult))**2)<.0036
            if name!="star":
                edges=obj[1]
                h=np.zeros((len(grid),5,5))
                for j,(k,l,v) in enumerate(edges):h[:,k,l]=h[:,l,k]=v*mult[:,j]
                B=h[:,1:3,3:]
                c=h[:,0,1:3]
                w=(np.linalg.inv(B) @ c[...,None])[...,0]**2
                shift=d[:,0]+(w*d[:,3:]).sum(axis=1)
                approx=1+.001*(1+w.sum(axis=1))+1j*shift/.01
                assert np.max(abs(1/wave-approx))<.00004
                ok=abs(wave)**2>=.9
                assert np.all(ok[abs(shift)<=.005*.645]) and np.all(~ok[abs(shift)>=.005*.668])
        print(name,"illustrative passes / 60000",np.count_nonzero(abs(wave)**2>=.9))

if __name__=="__main__":
    certificate()
    run()
