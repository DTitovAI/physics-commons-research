"""Independent angular check of the flux matrix and pointwise spin transport.
Complex harmonics in Cartesian spin frames. No field-equation inference.
"""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss,legval,legder
np.seterr(all='raise')
def mm(a,b):
    return np.einsum('...ij,...jk->...ik',a,b,optimize=False)
def adj(a):
    return a.swapaxes(-1,-2).conj()
def norm(a):
    return np.linalg.norm(a,axis=(-2,-1))/math.sqrt(2)
def project(a,c,r):
    I=np.eye(2)
    rad=norm(a-c*I)
    return a if rad<=r else c*I+(a-c*I)*(r/rad)
def sphere(L, export=False):
    zz,ww=leggauss(2*L+10)
    nphi=4*L+10
    z=np.repeat(zz,nphi)
    weight=np.repeat(ww/(2*nphi),nphi)
    phi=np.tile(2*math.pi*np.arange(nphi)/nphi,len(zz))
    s=np.sqrt(1-z*z)
    xy=s*np.exp(1j*phi)
    G=np.zeros((len(z),2,2),complex)
    G[:,0,0]=z
    G[:,1,1]=-z
    G[:,1,0]=xy
    G[:,0,1]=xy.conj()
    basis=[]
    labels=[]
    for l in range(L+1):
        for m in range(-l,l+1):
            a=abs(m)
            amp=math.sqrt((2*l+1)*math.factorial(l-a)/math.factorial(l+a))
            h=(-1)**a*s**a*legval(z,legder(np.r_[np.zeros(l),1.],a))*amp*np.exp(1j*a*phi)
            if m<0:h=(-1)**a*h.conj()
            for spin in range(2):
                v=np.zeros((len(z),2),complex)
                v[:,spin]=h
                basis.append(v)
                labels.append((l,m,spin))
    V=np.stack(basis,axis=-1)
    W=adj(V)*weight[:,None,None]
    def coeff(col):
        return np.einsum('qki,qij->kj',W,col,optimize=False)
    D=np.eye(len(labels))
    for j,(l,m,t) in enumerate(labels):
        D[j,j]+=m*(1-2*t)
        if t==0 and m<l:
            k=labels.index((l,m+1,1))
            D[j,k]=D[k,j]=math.sqrt((l-m)*(l+m+1))
    assert np.max(abs(coeff(V)-np.eye(len(labels))))<1.e-11
    I=np.eye(2)
    if export:return z,s,phi,weight,G,V,labels,D,coeff
    P=np.array([.2,-.16,.11])
    H=I-np.array([[P[2],P[0]-1j*P[1]],[P[0]+1j*P[1],-P[2]]])
    m=1+3*(P[0]*xy.real+P[1]*xy.imag+P[2]*z)
    def run(eps,shift,shear):
        # x=1, y=1+eps*(-2m+div w), Z=eps*dw0 with w0=shift*z
        yi=1-2*eps*(m+shift*z)
        shear2=shear**2*15/8*s**4  # pointwise half HS square
        eta=-eps*shift*z
        av=lambda a:float(np.sum(weight*a))
        c=.5*math.log(av(np.exp(-2*eta)*(yi**2+shear2)))
        f=c+eta
        x=np.exp(f)
        y=yi/x
        k,b=(x+y)/2,(x-y)/2
        B=math.sqrt(av(x*x)*av(y*y+shear2/x**2))
        kin=math.sqrt(1+av(b*b))
        A=k[:,None,None]*I+b[:,None,None]*G
        T=D-coeff(mm(A,V))
        assert norm(T-adj(T))<1.e-10
        dval,evec=np.linalg.eigh(T)
        j=np.argsort(abs(dval))[:2]
        j.sort()
        assert j[1]==j[0]+1 and min(dval[j])>0
        gap=.5*min(dval[j[0]]-dval[j[0]-1],dval[j[1]+1]-dval[j[1]])
        line=evec[:,j]
        gf=np.cosh(f/2)[:,None,None]*I-np.sinh(f/2)[:,None,None]*G
        t=mm(adj(line),coeff(gf))
        left,_,right=np.linalg.svd(t)
        U=mm(left,right)
        pair=mm(V,mm(line,U))
        d=av(abs(np.linalg.det(pair)))
        # In this regime the physical residual caps are inactive by contraction.
        vals=dval[j]
        assert max(vals)<min(1/d,kin)
        raw=mm(mm(adj(U),np.diag(vals)),U)
        box=raw/d-mm(raw,raw)/2
        r=float(np.mean(kin*vals-vals**2/2))
        Q=project(project(box,r,kin*min(gap,d)),.5,B/2)/eps
        vi=mm(np.cosh(f/2)[:,None,None]*I+np.sinh(f/2)[:,None,None]*G,pair)
        J=vi/np.sqrt(np.linalg.det(vi))[:,None,None]
        Ji=np.linalg.inv(J)
        qz=mm(mm(adj(Ji),Q),Ji)
        err=max(norm(Q-H),np.max(norm(qz-H)))
        assert abs(np.linalg.det(qz)-np.linalg.det(Q)).max()<2.e-11
        # Reference basis change by a unitary with nontrivial determinant
        S=np.array([[1,1j],[1j,1]])/math.sqrt(2)*np.exp(.37j)
        Bz=mm(vi,S)
        Bi=np.linalg.inv(Bz/np.sqrt(np.linalg.det(Bz))[:,None,None])
        alt=mm(mm(adj(Bi),mm(mm(adj(S),Q),S)),Bi)
        assert np.max(norm(alt-qz))<2.e-11
        if shear!=0:assert norm(raw/eps-H)>.14
        return err
    for shift,shear in [(0.,0.),(0.,math.sqrt(3)),(.37,math.sqrt(3))]:
        errors=[run(e,shift,shear) for e in (1.e-2,1.e-3,1.e-4)]
        print('L',L,'shift',shift,'shear',round(shear,3),'max errors',*(format(float(a),'.5e') for a in errors))
        assert errors[2]<3.e-3 and errors[2]<.025*errors[0]
if __name__=='__main__':
    sphere(3)
    sphere(5)
    print("PASS")
