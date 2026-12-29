"""Independent Slater waves on the lifted graph. Small floating-point diagnostics."""
from cmath import exp, pi
from math import sqrt, cos, sin
from itertools import combinations
from localcheck import histories, positions, clock, right_hops

def det(a):
    if len(a)==1:
        return a[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in a[1:]]) for j,x in enumerate(a[0]))

def modes(L,J,phi):
    return [(phi+pi*(len(J)-1)+2*pi*j)/L for j in J]

def slater(eta,ps):
    L=len(eta)
    y=[i for i in range(1,L+1) if eta[i%L]]
    return det([[exp(-1j*p*i)/sqrt(L) for p in ps] for i in y])

def test(n,w,J):
    L=n+3
    K=len(J)
    words, inc, d, delta = histories(n,w)
    M=len(words)
    cum=[0]
    for x in inc:
        cum.append(cum[-1]+x)
    eta_set = [eta for eta in clock(L) if sum(eta)==K]
    u=positions(d,delta,eta_set[0])[0]
    ranks={eta:positions(d,delta,eta)[1] for eta in eta_set}
    theta=sum((bin(i).count('1')%2)*2.**(-i-1) for i in range(55))
    z=exp(2j*pi*theta)
    zpow=[z**p for p in cum]
    beta=0.374
    b=exp(1j*beta)
    def wave(a):
        phi=2*pi*((cum[-1]*theta)%1+a)/u
        ps=modes(L,J,phi)
        A={eta:slater(eta,ps)/sqrt(u) for eta in eta_set}
        f={(eta,t):A[eta]*zpow[t]*exp(-1j*phi*r) for eta in eta_set for t,r in ranks[eta].items()}
        eig=sum(exp(1j*p) for p in ps)
        return eig,f
    def residual(eig,f):
        R={a:0j for a in f}
        Rd=R.copy()
        for eta in eta_set:
            for i,y in right_hops(eta):
                for t in ranks[eta]:
                    step = i==d[t]
                    a,c=(eta,t),(y,(t+step)%M)
                    val=z**inc[t] if step else 1
                    R[c]+=val*f[a]
                    Rd[a]+=val.conjugate()*f[c]
        norm=sum(abs(x)**2 for x in f.values())
        er=sqrt(sum(abs(R[a]-eig*x)**2 for a,x in f.items()))
        ed=sqrt(sum(abs(Rd[a]-eig.conjugate()*x)**2 for a,x in f.items()))
        eh=sqrt(sum(abs(b*R[a]+b.conjugate()*Rd[a]-2*(b*eig).real*x)**2 for a,x in f.items()))
        print('L,w,J',L,w,J,'u',u,'errors < 1e-8',max(abs(norm-1),er,ed,eh)<1.e-8)
        assert max(abs(norm-1),er,ed,eh)<1.e-8
    eig,f=wave(u//3)
    residual(eig,f)
    if abs(eig)<1.e-9:
        # DFT packet. Use only ranks near the pulse for the concentration check.
        s=u//2
        for eta in eta_set:
            X=sum(i for i in range(1,L+1) if eta[i%L])
            vals=[]
            for r in ranks[eta].values():
                a=(r+X/L-s+u/2)%u-u/2
                amp=sin(pi*a)/(u*sin(pi*a/u)) if abs(a)>1.e-10 else 1
                vals.append((abs(a),amp**2))
            assert abs(sum(p for a,p in vals)-1)<1e-9
            assert sum(p for a,p in vals if a>L)<=1/L
        print('checked exact-level pulse envelopes on',len(eta_set),'clock configurations')
def exact9():
    # Reduce x^j modulo Phi_18=x^6-x^3+1.
    def rem(J,e):
        a=[0]*18
        for j in J:
            a[2*j+e]=1
        for i in range(17,5,-1):
            a[i-3]+=a[i]
            a[i-6]-=a[i]
        return a[:6]
    _,_,d,delta=histories(6,1)
    size=positions(d,delta,(1,1,1,0,0,0,0,0,0))[0]
    assert size%2==0
    a=rem((0,1,3),1)
    assert a==rem((0,2,3),0) and any(a)
    print('L=9 w=1 K=3 opposite twists, u',size,'same nonzero remainder',a)

if __name__=='__main__':
    test(2,1,(0,2))
    test(3,1,(0,1,3))
    test(3,1,(0,2,4))
    exact9()
