"""Run python3 -I verify.py with NumPy and assertions enabled. Finite checks only."""
import itertools as it
from math import sqrt,cos,sin
import numpy as np
assert __debug__
rng=np.random.default_rng(2926)
I,X,Y,Z=np.eye(2),np.array([[0.,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])
P=[I,X,Y,Z]
def adj(a):return a.conj().T
def kron(xs):
    a=np.array([[1.]])
    for b in xs:a=np.kron(a,b)
    return a
def ket(x):
    x=x.flatten();return np.outer(x,x.conj())
def rand(n,m):return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
def check(a,b):
    assert np.max(np.abs(a-b))<3e-11
def tr(x):return np.trace(x).real
def trace1(a):return np.sum(np.linalg.svd(a,compute_uv=False))
def random_channel(d,h):
    q,_=np.linalg.qr(rand(d*h,d))
    return list(q.reshape(h,d,d))
def choi(ops):
    # Use all matrix units directly, without Bell measurements.
    d=len(ops[0]);ch=np.zeros((d*d,d*d),complex)
    for i,j in it.product(range(d),repeat=2):
        E=np.zeros((d,d));E[i,j]=1
        ch+=np.kron(E,sum(K@E@adj(K) for K in ops))/d
    return ch
def bell(a,b):
    # Signs (-1)^a, (-1)^b for XX and ZZ, in that order.
    v=np.zeros((2,2))
    v[0,b]=1/sqrt(2);v[1,1-b]=(-1)**a/sqrt(2)
    return v
bits=list(it.product(range(2),repeat=2))
def chi(q,t):return [1,(-1)**t[0],(-1)**sum(t),(-1)**t[1]][q]
def tables(ops,k,left=P,right=P):
    d=2**k
    W=list(it.product(range(4),repeat=k))
    ideal=np.array([kron([P[i] for i in q]) for q in W])
    L=np.array([kron([left[i] for i in q]) for q in W])
    R=np.array([kron([right[i] for i in q]) for q in W])
    vals=np.zeros((len(W),len(W)))
    raw=[]
    # Each matrix index pair is (outside reference, device output) or
    # (probe port, outside output). Sum Kraus branches incoherently.
    states=[np.einsum('ac,oc,db->aodb',np.eye(d),K,np.eye(d))/d for K in ops]
    for ts in it.product(bits,repeat=k):
        B=kron([bell(*t) for t in ts])
        rho=sum(ket(np.einsum('aodb,od->ab',u,B.conj())) for u in states)
        check(tr(rho),1/d**2)
        s=np.array([np.prod([chi(i,t) for i,t in zip(w,ts)]) for w in W])
        M=np.einsum('iaj,kbl,jlab->ik',L,R,rho.reshape(d,d,d,d),optimize=True)
        check(M.imag,0.)
        raw.append(M.real)
        vals+=M.real*s[None,:]
    J=np.einsum('ij,iab,jcd->acbd',vals,ideal,ideal).reshape(d*d,d*d)/(d*d)
    return J,np.array(raw),vals

def calibration(theta):
    co,si=cos(theta),sin(theta)
    tilt=[I,co*X+si*Z,Y,co*Z+si*X]
    H=(X+Z)/sqrt(2);G=(X-Z)/sqrt(2)
    xx,yy,zz,ch=0.,0.,0.,0.
    for a,b in bits:
        middle=bell(a,b)
        leaves=np.einsum('ac,db,cd->ab',np.eye(2)/sqrt(2),np.eye(2)/sqrt(2),middle.conj())
        rho=ket(leaves)
        def E(A,B):return tr(np.kron(A,B)@rho)
        xx+=(-1)**a*E(tilt[1],X)
        zz+=(-1)**b*E(tilt[3],Z)
        yy-=(-1)**(a+b)*E(Y,Y)
        ch+=(-1)**a*E(H+G,X)+(-1)**b*E(H-G,Z)
    check(np.array([xx,yy,zz,ch]),np.array([co,1,co,2*sqrt(2)]))
    return tilt
def measurement(r):
    _,u=np.linalg.eigh((X+Z)/sqrt(2));_,v=np.linalg.eigh(Y)
    return [np.outer(v[:,j],u[:,i].conj())*sqrt((1+(1 if i==j else -1)*r)/2)
             for i,j in bits]
def tilted_test():
    goal=choi(measurement(1.))
    for a,b in bits:
        rho=ket(bell(a,b))
        check(np.kron(X,X)@rho,(-1)**a*rho)
        check(np.kron(Z,Z)@rho,(-1)**b*rho)
        check(np.kron(Y,Y)@rho,-(-1)**(a+b)*rho)
    for theta in [0.,.3,.05,.01,.001,.0001,.00001]:
        t=calibration(theta)
        r=1/(cos(theta)+sin(theta))
        J,raw,vals=tables(measurement(r),1,t)
        check(J,goal)
        check(raw,tables(measurement(1.),1)[1])
        check(vals[1,2],1/sqrt(2));check(vals[3,2],1/sqrt(2))
        check(trace1(choi(measurement(r))-goal),1-r)
        if theta:
            gap=(1-r)/(sqrt(2)*sin(theta/2))
            print('tilt %.5f ratio %.7f'%(theta,gap))
    assert abs(gap-sqrt(2))<.00004

def extraction():
    # Direct left/right extraction identities in higher dimensions with
    # an untouched purification. Includes non-anticommuting reflections.
    def refl(d):
        U,_=np.linalg.qr(rand(d,d))
        return (U*rng.choice([-1,1],size=d))@adj(U)
    for n in (2,3,5,8):
        D=np.eye(n)
        for _ in range(70):
            x,z=refl(n),refl(n)
            w=np.vstack(((D+z)/2,x@(D-z)/2))
            check(adj(w)@w,D)
            check(w@z,np.kron(Z,D)@w)
            t=w @ x - np.kron(X,D)@w
            u=x@z+z@x
            check(adj(t)@t,adj(u)@u/2)
            f=rand(2*n,3*n)
            rho=f@adj(f);rho/=tr(rho)
            d1,d2=refl(n),refl(n)
            diff=d1-d2
            ld=np.kron(I,diff)
            h=(ld@rho).reshape(2,n,2,n).trace(axis1=1,axis2=3)
            assert trace1(h)<=sqrt(max(0.,tr(ld@ld@rho)))+1e-10
    print('280 isometry and partial-trace bounds passed')

def pure_target_tests():
    # Check the one-site cancellation and the entire grouped remainder in (9)
    # using dense Pauli expansions independent of the Bell wiring.
    count=0
    for k in (1,2):
        m=2*k;d=2**k;n=d*d
        words=list(it.product(range(4),repeat=m))
        matrices=np.array([kron([P[a] for a in w]) for w in words])
        for _ in range(10):
            U=random_channel(d,1)[0]
            u=U.T.flatten()/sqrt(d)
            rho=ket(u)
            check(choi([U]),rho)
            c=np.einsum('wab,ba->w',matrices,rho).real
            w=np.sum(abs(c))/n
            assert 1-1e-12<=w<=d+1e-12
            check(np.einsum('w,wab->ab',c,matrices)/n,rho)
            noise=rand(n,1).flatten()
            noise-=u*np.vdot(u,noise);noise/=np.linalg.norm(noise)
            psi=u*cos(.04)+noise*sin(.04)
            L=1-abs(np.vdot(psi,u))**2
            settings=[];errors=[]
            first=0.;bound=0.
            for i in range(m):
                curr=[I]
                err=[0.]
                for a in (1,2,3):
                    b=1+(a%3)
                    theta=rng.uniform(-.10,.10)
                    op=P[a]*cos(theta)+P[b]*sin(theta)
                    curr.append(op)
                    def at(A):return kron([I]*i+[A]+[I]*(m-i-1))
                    diff=at(op-P[a])
                    r=np.linalg.norm(diff@psi)
                    err.append(r)
                    H=sum(v*kron([P[x] if j!=i else I for j,x in enumerate(R)])
                          for R,v in zip(words,c) if R[i]==a)/n
                    check(H@u,at(P[a])@u/4)
                    check(np.linalg.norm(H,2),.25)
                    one=np.vdot(psi,diff@H@psi).real
                    assert abs(one)<=r*r/8+r*sqrt(max(0.,L))/2+1e-12
                    first+=one
                    bound+=r*r/8+r*sqrt(max(0.,L))/2
                settings.append(curr);errors.append(err)
            replaced=np.array([kron([S[a] for S,a in zip(settings,R)]) for R in words])
            score=np.vdot(psi,np.einsum('w,wab->ab',c,replaced)@psi).real/n
            remainder=score-(1-L)-first
            pairs=sum(abs(v)*sum(errors[i][R[i]]*errors[j][R[j]]
                                  for i,j in it.combinations(range(m),2))
                       for v,R in zip(c,words))/n
            assert abs(remainder)<=pairs+1e-11
            assert L<=1-score+bound+pairs+1e-11
            t=rand(d,d);tau=t@adj(t);tau/=tr(tau)
            mix=.97*rho+.03*np.kron(np.eye(d)/d,tau)
            check(1-tr(mix@rho),.03*(1-1/n))
            count+=1
    print(count,'unitary targets: Pauli cancellation, remainder and constant-output bound passed')

def run():
    controlled=[np.diag([1,sqrt(.63)]),np.array([[0.,sqrt(.37)],[0.,0.]])]
    channels=[[I],controlled,[I/sqrt(2),Z/sqrt(2)],measurement(.6)]
    channels.extend(random_channel(2,h) for h in (1,2,4,8) for _ in range(8))
    channels.extend(random_channel(4,h) for h in (1,3,6,16) for _ in range(4))
    for ops in channels:
        d=len(ops[0]);k={2:1,4:2}[d]
        check(sum(adj(v)@v for v in ops),np.eye(d))
        goal=choi(ops)
        ch,raw,vals=tables(ops,k)
        check(ch,goal)
        bar=[I,X,-Y,Z]
        check(tables(ops,k,bar,bar)[0],goal.conj())
        if d==2 and ops is channels[0]:
            assert np.linalg.eigvalsh(tables(ops,k,bar,P)[0])[0]<-.49
    print(len(channels),'one- and two-qubit channels recovered under both common orientations')
    p=.37
    mix=tables([sqrt(p)*I,sqrt(1-p)*X],1)[1]
    check(mix,p*tables([I],1)[1]+(1-p)*tables([X],1)[1])
    check(trace1(choi([I])-choi([X])),2)
    print('hidden flags: identical full branch tables, distinct component channels')
    tilted_test();extraction();pure_target_tests()
    print('PASS')
if __name__=='__main__':run()
