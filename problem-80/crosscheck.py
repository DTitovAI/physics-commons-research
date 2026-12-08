"""Floating-point tests of the photon identities, separate from the proof.
Small-number thresholds only diagnose these fixed fixtures. See verify.py for exact tests.
"""
import numpy as np
import itertools as it
from math import factorial,prod
from functools import lru_cache
from numpy.linalg import norm
from numpy import einsum
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
I=np.eye(2)
@lru_cache(None)
def indices(m):
 words=np.array(list(it.combinations_with_replacement(range(m),4)),dtype=int)
 cnt=np.eye(m)[words].sum(1)
 fac=np.array([prod(factorial(int(j)) for j in x) for x in cnt])
 return words,cnt,fac
def patterns(U):
 m=len(U)
 w,cnt,fac=indices(m)
 amp=0.
 for a,b,c,d in it.permutations(range(4)):
    v=U[w[:,a],0:2]; l=U[w[:,b],2:4]
    amp=amp+einsum('mi,mj,m->mij',v,l,U[w[:,c],4]*U[w[:,d],5])
 return amp/np.sqrt(fac[:,None,None])
def fixture():
 h=np.array([[1,1],[1,-1]])/np.sqrt(2)
 U=np.eye(6,dtype=complex)
 U[:4,:4]=np.kron(h,np.eye(2))
 U[4:,4:]=h
 V=np.eye(6)
 both=[0,1,4,5]
 V[np.ix_(both,both)]=np.kron(h,np.eye(2))
 return V@U
def random(m,r):
 return np.linalg.qr(r.normal(size=(m,6))+1j*r.normal(size=(m,6)))[0]
def chk(x,y,tol=1e-9):
 err=np.max(np.abs(x-y))
 assert err<tol,(err,np.shape(x),np.shape(y))
def tests(U):
 m=len(U)
 chk(U.conj().T@U,np.eye(6))
 w,cnt,fac=indices(m)
 amp=patterns(U)
 M=amp.reshape(-1,4)
 chk(M.conj().T@M,np.eye(4))
 N=np.abs(M)**2
 N=N.sum(1)
 bm=np.array([[1,0,0,1],[1,0,0,-1],[0,1,1,0],[0,1,-1,0]])/np.sqrt(2)
 bell=(np.sum(np.abs(M@bm.T)>1e-11,axis=1)==1)
 succ=abs(2*np.abs(np.linalg.det(amp))-N)<1e-12*np.maximum(N,1e-15)
 f=N[~succ].sum()
 delta=4*f-4
 A,B,C=[U[:,i:i+2]@U[:,i:i+2].conj().T for i in [0,2,4]]
 x,y,z=[R.diagonal().real for R in [A,B,C]]
 K=B+2*C
 v=y+2*z
 a=U[:,:2].conj()
 s=np.einsum('mi,kij,mj->mk',a.conj(),P,a).real
 s=s/np.where(x>1e-22,x,1.)[:,None];s[x<=1e-22]=[0,0,1]
 chk(norm(s,axis=1),1.)
 r=(1+s@s.T)/2
 t=1-r
 PP=(np.eye(2)+einsum('ik,kst->ist',s,P))/2
 chk(x[:,None,None]*PP,einsum('mi,mj->mij',a,a.conj()))
 R=einsum('kia,kja->kij',amp.conj(),amp)
 Q=R.copy();Q[succ]=0
 Qi=einsum('ki,kab->iab',cnt,Q)
 fi=Qi.trace(axis1=-2,axis2=-1).real
 chk(Qi,2*einsum('i,ijk->ijk',x,PP)+einsum('i,jk->ijk',fi/2-x,I))
 Qij=np.einsum('ni,nj,nab->ijab',cnt,cnt,Q)-np.einsum('ij,iab->ijab',np.eye(m),Qi)
 f2=Qij.trace(axis1=-2,axis2=-1).real
 R2=einsum('i,j,jab->ijab',v,x,PP)+einsum('j,i,iab->ijab',v,x,PP)
 X=einsum('ij,ia,jb->ijab',K,a,a.conj())
 R2=R2+X+X.swapaxes(0,1)
 chk((R2-Qij),einsum('ij,ab->ijab',(R2-Qij).trace(axis1=-2,axis2=-1)/2,I))
 d=einsum('iab,ijba->ij',2*PP-I,Qij).real
 chk(f2.sum(),12*f)
 chk(np.sum(f2-d),3*delta)
 chk(d-d.T,2*t*(np.outer(x,v)-np.outer(v,x)))
 D=(d+d.T)/2
 chk(D,(np.outer(v,x)+np.outer(x,v))*r+2*(K*A.conj()).real)
 assert (f2*t).sum()<=4*delta+1e-8
 H=s.T@(x[:,None]*s)/2
 W=(np.abs(A)**2*t).sum()
 chk(1-np.trace(H@H),W)
 assert W<3.5*delta+1e-8
 p=np.sqrt(np.outer(x,x))
 q=np.sqrt(np.outer(v,v))
 t2=np.divide(v,x,out=np.zeros_like(v),where=x>1e-22)
 V=K+(t2[None,:]+t2[:,None])*A/2
 diff=f2*f2-D*D-4*t*p*p*abs(V)**2
 assert diff.min()>-1e-8
 assert (t*p*abs(V)).sum()<np.sqrt(6)*delta+1e-8
 assert (np.abs(v-3*x)).sum()<=6*delta+1e-8
 assert (np.abs(z-x)).sum()<=3.5*delta+1e-8

 k=abs(K)
 chk(norm(K@A),0.)
 assert (k*k-9*p*p*r-6*p*np.maximum(0,k-q*np.sqrt(np.maximum(r,0)))-np.maximum(0,q*q-9*p*p)).max()<1e-8
 assert (t*p*np.maximum(0,k-q*np.sqrt(np.maximum(r,0)))).sum()<=(np.sqrt(6)+1.5)*delta+1e-8
 for G in [A,B,C,K]:
    comm=sum(norm((col[:,None]-col[None,:])*G)**2 for col in s.T)
    chk(comm,4*(t*abs(G)**2).sum())
 for G in [B,C]:
    assert (t*abs(G)**2).sum()<=(t*abs(K)**2).sum()+1e-8
 e1,e2=M[:,0],M[:,3]
 assert np.sum(abs(abs(e1)**2-abs(e2)**2))<=f+1e-8
 return 1-f/4,N[bell].sum()/4

def pure(U):
    # Four single photon columns (a duplicated column is normalized separately).
    w,_,fac=indices(len(U))
    z=sum(np.prod(U[w[:,p],np.arange(4)],axis=1) for p in it.permutations(range(4)))
    return z/np.sqrt(fac)

def close_split(r,sigma):
    # Sector sizes 4 and 5, arbitrary complex block optics, then small rotations.
    m=9
    pos=np.arange(m)<4
    U=np.zeros((m,6),complex)
    U[:4,::2]=random(4,r)[:,:3]
    U[4:,1::2]=random(5,r)[:,:3]
    if sigma:
        for a,b in [(0,4),(1,7),(2,6),(3,8)]:
            th=r.uniform(-sigma,sigma)
            U[[a,b]]=np.array([[np.cos(th),np.sin(th)],[-np.sin(th),np.cos(th)]])@U[[a,b]]
    anc=random(2,r)
    c=U[:,4:]@anc
    g=np.sqrt(2)*anc[:,0]*anc[:,1]
    h=anc[0,0]*anc[1,1]+anc[0,1]*anc[1,0]
    chk(abs(g[0]),abs(g[1]))
    chk(2*abs(g[0])**2+abs(h)**2,1.)
    counts=indices(m)[1][:,:4].sum(1)
    tie=counts==2
    for j in (0,1):
        side=pos if j==0 else ~pos
        a,b,cs,co=U[:,[j,j+2,j+4,5-j]].T
        ms=counts if j==0 else 4-counts
        e=norm(a[~side])**2+norm(b[~side])**2
        ga,gb=norm(cs[~side])**2,norm(co[side])**2
        base=pure(np.column_stack((a,b,c)))
        same=pure(np.column_stack((a,b,cs,cs)))/np.sqrt(2)
        opp=pure(np.column_stack((a,b,co,co)))/np.sqrt(2)
        mix=pure(np.column_stack((a,b,cs,co)))
        lead=pure(np.column_stack((a*side,b*side,co*(~side),co*(~side))))/np.sqrt(2)
        chk(base,g[j]*same+g[1-j]*opp+h*mix)
        for v0 in (same,opp,mix,base):
            chk(norm(v0),1.)
        chk(norm(lead[~tie]),0.)
        assert norm(base[ms<=1])**2<=(4+e)*e+1e-10
        assert norm(same[tie])<=e+2*ga+1e-10
        assert norm(opp[tie]-lead[tie])<=4*np.sqrt(e*gb)+e*gb+1e-10
        assert norm(mix[tie])**2<=(2+e+ga+gb)*(e+ga+gb)+1e-10
    # Independently sum the two ordered-pair laws occurring in the phase test.
    a,b,d=U[:4,0],U[:4,2],U[:4,4]
    w=np.exp(1j*np.angle(a*b.conj()))
    F=np.outer(w,w.conj()).real
    signal=abs(np.outer(a,b)+np.outer(b,a))**2/2
    aux=abs(np.outer(d,d))**2
    X,Y=abs(a)**2,abs(b)**2
    g0=np.sqrt(X*Y)
    chk(np.sum(F*signal),((X@w)*(Y@w).conj()).real+(g0.sum()**2+abs(g0@(w*w))**2)/2)
    chk(np.sum(F*aux),abs((abs(d)**2)@w)**2)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    rng=np.random.default_rng(80)
    U=fixture()
    chk(np.array(tests(U)),[.625,.625])
    chk(np.array(tests(np.eye(6))),[0,0])
    fan=np.vstack([U/np.sqrt(2),U/np.sqrt(2)])
    chk(np.array(tests(fan)),[.625,.625])
    # Two three-port Fourier blocks with one extra photon each. Count all
    # maximally entangled patterns separately from the four standard labels.
    tritter=np.eye(6,dtype=complex)
    tritter[:4,:4]=np.kron(np.array([[1,1],[1,-1]])/np.sqrt(2),np.eye(2))
    fourier=np.exp(2j*np.pi*np.outer(np.arange(3),np.arange(3))/3)/np.sqrt(3)
    for group in ([0,1,4],[2,3,5]):
        tritter[group]=fourier@tritter[group]
    chk(np.array(tests(tritter)),[2/3,4/9])
    print('Fourier fixture: 2/3 for general maximally entangled effects, 4/9 for fixed Bell labels.')
    print('Known analyzer and 12-mode fan-out: 5/8. Identity: 0.')
    for j in range(60):
        m=6+j%5
        tests(random(m,rng))
        V=np.zeros((m,6),complex)
        V[:m-3,::2]=random(m-3,rng)[:,:3]
        V[m-3:,1::2]=random(3,rng)[:,:3]
        V[:,4:]=V[:,4:]@random(2,rng)
        tests(V)
    print('Checked first and second factorial moments, angular inequalities and commutators on 120 complex networks.')
    for j in range(60):
        close_split(rng,[0,.0001,.02,.12,.32][j%5])
    print('Checked the coherent expansion, termwise leakage bounds and phase formula on 60 sector or perturbed networks.')
    print('Finite tests only. No numerical optimization used to infer a universal bound.')
    # Each sector is a Fourier frame on 3--6 outputs. On the auxiliary
    # support both signal powers coincide with the auxiliary power. Test
    # changes of input basis, including arbitrary phases and ancillary mixing.
    for j in range(32):
        m,n=3+j%4,3+(j//4)%4
        U=np.zeros((m+n,6),complex)
        for modes,g,sl in ((m,0,slice(0,m)),(n,1,slice(m,m+n))):
            U[sl,g::2]=np.exp((2j*np.pi/modes)*np.outer(np.arange(modes),[0,1,2]))/np.sqrt(modes)
        for j0 in (0,2,4):
            U[:,j0:j0+2]=U[:,j0:j0+2]@random(2,rng)
        p_me,p_bell=tests(U)
        assert p_bell<=p_me+1e-8 and p_me<=.625+1e-8
    print('Checked the sharp subcase on 32 sector networks with complex changes of basis.')
