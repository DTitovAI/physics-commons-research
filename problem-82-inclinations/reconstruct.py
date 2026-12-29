"""Diagnostic against the Born amplitudes. Only Python standard library. No score."""
from math import sqrt, sin, cos, asin, pi, atanh, exp
from cmath import exp as cexp
from random import Random
from fractions import Fraction
from runpy import run_path
from pathlib import Path
cases=run_path(str(Path(__file__).with_name('verify.py')))['cases']
if not __debug__:raise RuntimeError("use assertions")
L=11/7
sg=[1,-1,0]
tiny=1.e-12
def u(s):return sqrt(max(0,1-s*s))
def fill(a,g):
    # Direct transfers, then pairs of transfers through the loss column.
    out=[[0.,0.,0.] for _ in a]
    for i,(x,y,f) in enumerate(a):
        h=min(x,y,g)
        out[i]=[h,-h,0.]
        g-=h
    if g>tiny:
        for b in [0,1]:
            rem=g
            for i,(x,y,f) in enumerate(a):
                q=min(a[i][b]-abs(out[i][b]),f,rem)
                out[i][b]+=sg[b]*q
                out[i][2]-=sg[b]*q
                rem-=q
            assert rem<tiny, (a,g,b,rem)
    return out
def cap(c,t):
    f=u(c)*t/u(t)
    v=min(L-1,max(0.,(1-c*t-2*t*t)/(1+c*t)))
    return max(1.,f,(c+sqrt(1+f*f))/2,c*v+sqrt((1-v)**2+((1+v)*f)**2))
def angular(k,alpha,beta,t,weights,P,J):
    # Integrate directly across the discontinuities of both responses.
    marks=sorted([0,2*pi]+[(a+h*pi/2)%(2*pi) for a in (alpha,beta) for h in [1,-1]])
    joint=[[0.]*3 for _ in range(3)]
    for x,y in zip(marks,marks[1:]):
        if y-x<tiny:continue
        angle=.5*(x+y)
        bsign=1 if cos(angle-beta)>0 else -1
        ai=int(cos(angle-alpha)<0)
        for i,weight in enumerate(weights):
            if weight<tiny:continue
            A=[0.]*3
            if k>=t:A[i]=1.
            else:
                A[ai]=(pi/(2*L))*abs(sin(y-alpha)-sin(x-alpha))/(y-x)
                A[2]=1-A[ai]
            B=[(x1+bsign*x2)/weight for x1,x2 in zip(P[i],J[i])]
            assert min(A+B)>-tiny and abs(sum(B)-1)<tiny
            w=weight*(y-x)/(2*pi)
            for j in range(3):
                for b in range(3):joint[j][b]+=A[j]*B[b]*w
    return joint
def layer(c,t,k,z,alpha,beta):
    rad=cap(c,t)
    H=u(c)*u(z)*t/u(t)/2
    Q=[(c+b*z)/2 for b in sg[:2]]
    D=[max(abs(q),H) for q in Q]
    weights=[(rad+i*c)/2 for i in sg[:2]]
    P=[[(D[b]+i*Q[b])/2 for b in range(2)] for i in sg[:2]]
    weights.append((L-1)*rad)
    P.append([(L-1)*d for d in D])
    for r,w in zip(P,weights):
        r.append(w-sum(r))
        assert min(r)>=-tiny
    J=fill(P,L*H)
    assert all(min(v-abs(y) for v,y in zip(x,r))>=-tiny for x,r in zip(P,J))
    return angular(k,alpha,beta,t,weights,P,J)
def tail(c,k,z,alpha,beta,K):
    H=u(c)*u(z)*u(K)/2
    D=[]
    for b in (1,-1):
        p=(1+b*c*z)/2
        q=abs(c+b*z)/2
        D.append(p-K*q if q>=K*p else H)
    T=1-K*c if c>=K else u(c)*u(K)
    return angular(k,alpha,beta,2,[L*T],[[D[0]*L,D[1]*L,(T-sum(D))*L]],[[L*H,-L*H,0]])
# Positive half of the 10-node Gauss rule
gauss=[(.1488743389816312,.2955242247147529),(.4333953941292472,.2692667193099963),(.6794095682990244,.2190863625159820),(.8650633666889845,.1494513491505806),(.9739065285171717,.0666713443086881)]
def raw(c,k,z,alpha,beta,a,K):
    q=[abs(c+b*z)/(1+b*c*z) for b in (1,-1) if 1+b*c*z>tiny]
    pts=sorted(set([asin(x) for x in [k,K,a,1/3]+q if a<=x<=K]))
    tab=tail(c,k,z,alpha,beta,K)
    # Pool the whole purely polar portion, including t>1/sqrt(2) if needed.
    for i,sig in enumerate((1,-1)):
        r=a*(1+sig*c)/2
        for j,b in enumerate((1,-1)):
            p=(1+b*c*z)/2
            w=(c+b*z)/2
            mass=(min(a*abs(w),p) if abs(w)>=a*p else p-u(c)*u(z)*u(a)/2)
            joint=(mass+a*sig*w)/2
            assert joint>=-tiny
            tab[i][j]+=joint
            r-=joint
        assert r>=-tiny
        tab[i][2]+=r
    for left,right in zip(pts,pts[1:]):
        if right-left<tiny:continue
        mid=(left+right)*.5
        dist=(right-left)*.5
        for x,w in gauss:
            for sig in [1,-1]:
                angle=mid+sig*dist*x
                M=layer(c,sin(angle),k,z,alpha,beta)
                for i in range(3):
                    for j in range(3):
                        tab[i][j]+=M[i][j]*cos(angle)*dist*w
    return tab
def born(c,k,z,alpha,beta):
    def bra(k,x,j):
        p=sqrt((1+k)/2);q=sqrt((1-k)/2)
        return (p,cexp(-1j*x)*q) if j==0 else (-q,cexp(-1j*x)*p)
    A=[bra(k,alpha,i) for i in range(2)]
    B=[bra(z,-beta,i) for i in range(2)]
    return [[abs(sqrt((1+c)/2)*a[0]*b[0]+sqrt((1-c)/2)*a[1]*b[1])**2 for b in B] for a in A]
def sphere(c,k,z,alpha,beta):
    # The integral of n over the two-hemisphere intersection equals (u+v)/8.
    E=[[0.]*3 for _ in range(3)]
    for j,b in enumerate((1,-1)):
        w=[b*u(c)*u(z)*cos(beta),b*u(c)*u(z)*sin(beta),c+b*z]
        n=sqrt(sum(x*x for x in w))
        for i,a in enumerate((1,-1)):
            v=[a*u(k)*cos(alpha),a*u(k)*sin(alpha),a*k]
            E[i][j]=(n+sum(x*y for x,y in zip(v,w)))/4
    extra=(1-c*c)*atanh(c)/c if 0<c<1 else 1-c
    for i in range(2):E[i][2]=extra/2
    return E
def test(c,k,z,alpha,beta,a,K,eta):
    X=raw(c,k,z,alpha,beta,a,K)
    Y=sphere(c,k,z,alpha,beta)
    P=born(c,k,z,alpha,beta)
    p=int(min(1,(1/eta-1)/(L-1)/u(a))*10**8)/10**8
    R=[[eta*eta*(p*X[i][j]+(1-p)*Y[i][j]) for j in range(3)] for i in range(3)]
    correct=[[eta*eta*P[i][j] for j in range(2)]+[eta*(1-eta)*sum(P[i])] for i in range(2)]
    correct.append([eta*(1-eta)*(P[0][j]+P[1][j]) for j in range(2)]+[(1-eta)**2])
    # Fill the missing single-click mass using the *analytic* marginal budgets.
    S=sum(map(sum,X[:2]))-1
    D=(1-c*c)*atanh(c)/c if 0<c<1 else 1-c
    d=1/eta-1
    def T(a,z,b):
        m=(1+b*c*z)/2;q=abs(c+b*z)/2
        return m-a*q if q>=a*m else u(a)*u(z)*u(c)/2
    E=p*S+(1-p)*D
    for i,sig in enumerate((1,-1)):
        A=(d*(1+sig*c*k)-E)/2
        B=d*(1+sig*c*z)/2-p*(L-1)*T(a,z,sig)
        assert A>-1.e-8 and B>-tiny
        R[i][2]+=eta**2*A; R[2][i]+=eta**2*B
    rem=1-sum(map(sum,R))
    assert rem>-1.e-9 and min(map(min,R))>-tiny
    R[2][2]+=rem
    return max(abs(R[i][j]-correct[i][j]) for j in range(3) for i in range(3))
def diagnostic():
    bias=.3;t=.60;z=(t+bias)/(1+bias*t)
    H=u(bias)*u(z)*t/u(t)/2
    missed=L*H-((1-z)/2+(L-1)*H)
    print('Deficit ignoring simultaneous responses',missed)
    assert missed>.10
    rng=Random(82)
    for eta,spans in cases:
        for x,y in spans:
            a=x/100;K=y/100
            data=[]
            for c in [0,.1,.333,.49,.8,.99,1]:
                for k in [a,(a+K)/2,K]:
                    for z in [-1,0,1,-c,c]:
                        data.append((c,k,z,0.,pi))
                    for sig in [-1,1]:
                        # Bob aligned or antialigned with a conditional pure state.
                        if c<1:
                            z=(c+sig*k)/(1+c*sig*k)
                            data.append((c,k,z,.63,.63 if sig==1 else pi+.63))
            data.extend((rng.random(),rng.uniform(a,K),rng.uniform(-1,1),rng.uniform(0,2*pi),rng.uniform(0,2*pi)) for _ in range(100))
            error=max(test(*w,a,K,float(eta)) for w in data)
            print(str(eta),a,K,len(data),'max full table error %.4g'%error)
            assert error<1.e-10
if __name__=='__main__': diagnostic()
