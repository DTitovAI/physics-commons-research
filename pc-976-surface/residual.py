"""Direct angular test of the two input pairs on the limiting shear sphere."""
import numpy as np
from numpy.polynomial.legendre import legval,legder,leggauss
np.seterr(all='raise')
def test(cut,delta):
    z,w=leggauss(4*cut+20)
    w*=.5
    s=np.sqrt(1-z**2)
    n=2*cut+1
    a=np.zeros((len(z),n))
    b=np.zeros_like(a)
    da=np.zeros_like(a)
    db=np.zeros_like(a)
    a[:,0]=1.
    D=np.eye(n)
    for l in range(1,cut+1):
        f=np.r_[np.zeros(l),np.sqrt(2*l+1)]
        fp=legder(f)
        i,j=2*l-1,2*l
        k=np.sqrt(l*(l+1))
        a[:,i]=legval(z,f)
        da[:,i]=-s*legval(z,fp)
        b[:,j]=da[:,i]/k
        db[:,j]=(-z*legval(z,fp)+s*s*legval(z,legder(fp)))/k
        D[i,j]=D[j,i]=k
        D[j,j]=0
    S=np.sqrt(15/8)*s**2
    norm=np.sqrt(1+delta**2/3)
    vals=[]
    for eps in (1,-1):
        if eps==1:
            x,y,dx,dy,ix,iy=a,b,da,db,0,1
        else:
            x,y,dx,dy,ix,iy=-b,a,-db,da,-1,0
        I=np.eye(2)[None,:,:]
        def mat(a,b,c,d):
            zero=0*z
            return np.stack((np.stack((a+zero,b+zero),axis=1),np.stack((c+zero,d+zero),axis=1)),axis=1)
        def apply(m,v):return np.einsum('qij,qjn->qin',m,v,optimize=False)
        def gram(u,v):return np.einsum('qin,q,qim->nm',u.conj(),w,v,optimize=False)
        G=mat(z,s,s,-z)
        St=mat(-s,z,z,s)
        Sp=mat(0,-1j,1j,0)
        Ct,Cp=-1j*Sp,1j*St
        V=np.stack((x,y),axis=1)
        minus=apply(.5*(I-G),V)
        At=np.stack((dx,dy),axis=1)-.5*apply(Ct,V)-.5*((S+delta*z)/norm)[:,None,None]*apply(St,minus)
        Ap=1j*np.stack((ix*x,iy*y),axis=1)/s[:,None,None]-.5*apply(Cp,V)-.5*((-S+delta*z)/norm)[:,None,None]*apply(Sp,minus)
        T=gram(V,apply(Ct,At)+apply(Cp,Ap))
        assert np.max(abs(T-(D-delta/norm*gram(V,z[:,None,None]*minus))))<2e-10
        h=2*(gram(At,At)+gram(Ap,Ap))
        assert np.max(abs(h-h.T.conj()))<1e-11
        v=np.sqrt(np.linalg.eigvalsh(h)[0])
        u,uvec=np.linalg.eigh(T.real)
        j=np.argmin(abs(u-1))
        mode=np.einsum('qin,n->qi',V,uvec[:,j])
        vals.append((v,u[j],mode))
    v1,v2=sorted(o[0] for o in vals)
    u1,u2=sorted(o[1] for o in vals)
    M,N=vals[0][2],vals[1][2]
    d=np.sum(w*abs(M[:,0]*N[:,1]-M[:,1]*N[:,0]))
    scale=1/d
    def H(x):return .5*(scale**2-max(scale-x,0)**2)
    q1=min(H(u1),H(v1))
    q2=min(H(u2),H(v2),q1+H(u2)-H(u1))
    if delta==0:
        assert max(abs(v1-1),abs(v2-1))<1e-10
        return
    assert u1<v1<=v2<1+2e-11 and u2>1
    return (1-v2)/delta**2,(np.sqrt(q1*q2)-.5)/delta**2,(q2-q1)/2/delta**2
if __name__=='__main__':
    print('cut, delta, (1-v2)/delta^2, (m/R-1/2)/delta^2, |P|/(R delta^2)')
    for cut in [8,14]:
        test(cut,0.)
        for d in [.02,.01,.005,.0025,.00125]:
            coef=test(cut,d)
            print(cut,d,*[float(x) for x in coef])
        assert abs(coef[1]-7/1296)<1.e-4 and abs(coef[2]-1/144)<1.e-4
    print('last two limits',7/1296,1/144)
