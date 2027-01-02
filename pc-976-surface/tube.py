"""Full angular Galerkin test, both sides of the timelike tube. Run beside angular.py."""
import runpy,math
import numpy as np
from pathlib import Path
m=runpy.run_path(str(Path(__file__).with_name('angular.py')))
mm,adj,norm=m['mm'],m['adj'],m['norm']
answer=runpy.run_path(str(Path(__file__).with_name('stress.py')))['answer']
def rms(a):return np.linalg.norm(a)/math.sqrt(2)
def test(L):
    z,s,ph,w,G,V,labels,D,coeff=m['sphere'](L,export=True)
    def sigma(a,b,c):
        return np.array([[c,a-1j*b],[a+1j*b,-c]]).transpose(2,0,1)
    t=sigma(z*np.cos(ph),z*np.sin(ph),-s)
    p=sigma(-np.sin(ph),np.cos(ph),np.zeros(len(z)))
    ct,cp=-1j*p,1j*t
    I=np.eye(2)
    R=np.zeros_like(D)
    for j,(l,k,o) in enumerate(labels):
        if k<l:R[labels.index((l,k+1,o)),j]=math.sqrt((l-k)*(l+k+1))
    u=mm(V,R)
    v=mm(V,R.T)
    dtheta=(np.exp(-1j*ph)[:,None,None]*u-np.exp(1j*ph)[:,None,None]*v)/2
    dphi=1j*V*np.array([k for l,k,o in labels])[None,None,:]/s[:,None,None]
    N1=dtheta-mm(ct,V)/2
    N2=dphi-mm(cp,V)/2
    assert norm(coeff(mm(ct,N1)+mm(cp,N2))-D)<1e-10
    def deriv(N,a,xx,yy):
        P=xx[:,None,None]*(I+G)-yy[:,None,None]*(I-G)
        return N+mm(a,mm(P,V))/4
    def gram(V):
        return np.einsum('qin,q,qim->nm',V.conj(),w,V,optimize=False)
    k=.12
    delta=.09
    amp=math.sqrt(15/8)*s**2
    U=(amp+delta*z)/math.sqrt(1+delta**2/3)
    W=(-amp+delta*z)/math.sqrt(1+delta**2/3)
    idx=L*(L+1)
    assert (np.linalg.eigvalsh(D)<0).sum()==idx
    for time in [-.01,.01,-.001,.001,-.0001,.0001]:
        scale=k*k*abs(time)/(1+k*time)
        x1,x2=[scale*(1+time*h) for h in (U,W)]
        y1,y2=[math.copysign(1,time)*h for h in (U,W)]
        x,y=(x1+x2)/2,(y1+y2)/2
        A1,A2=deriv(N1,t,x1,y1),deriv(N2,p,x2,y2)
        T=coeff(mm(ct,A1)+mm(cp,A2))
        assert norm(T-adj(T))<1e-9
        assert norm(T-D+coeff(mm(((x+y)[:,None,None]*I+(x-y)[:,None,None]*G)/2,V)))<1e-9
        levels,e=np.linalg.eigh(T)
        sel=levels[idx-1:idx+3]
        assert sel[0]<0<sel[1] and sel[3]>sel[2]
        h=2*(gram(A1)+gram(A2))
        res=np.sqrt(np.linalg.eigvalsh(h)[:2])
        plane=mm(V,e[:,idx:idx+2])
        d=np.sum(w*abs(np.linalg.det(plane)))
        a0=math.sqrt(1+np.sum(w*((x-y)/2)**2))
        B=math.sqrt(np.sum(w*(x1*x1+x2*x2)/2))
        z0=answer([sel],[res],a0,[1/d],1.,10.)
        z1=answer([sel],[res],a0,[1/d],1.,B)
        after=rms(z1-.5)
        assert after<=B/2+2e-13 and rms(z0-.5)>2e-5
        assert abs(math.sqrt(z1[0]*z1[1])-.5)<=B
        print(L,'%+.4f'%time,'pre %.5g post %.5g radius %.5g'%(rms(z0-.5),after,B/2))
if __name__=='__main__':
    for order in [3,5]:test(order)
    print("PASS")
