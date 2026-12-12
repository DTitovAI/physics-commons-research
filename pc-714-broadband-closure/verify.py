"""Rational checks for the PC-714 extension. Python 3.9+, assertions on.
verify_642.py is a byte-for-byte copy of the author's earlier certificate.
The two input hypotheses (642 and its self-contained estimates) are rechecked.
No network, files outside this directory or floating point operations required.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import factorial,prod
from pathlib import Path
from runpy import run_path
if not __debug__: raise SystemExit('Assertions required')
base=Path(__file__).resolve().with_name("verify_642.py")
assert sha256(base.read_bytes()).hexdigest()=="884379089e101fd2406b19b8d65d462bb4b572384a290e81eb123d4586e280a9"
old=run_path(str(base))
def get(*names): return (old[k] for k in names)
T,V,MU,root,dot,up,dec,K = get('T','V','MU','root','dot','up','dec','K')
assert (K,T,V)==(14,F(1,4),F(1,10**6))
ep=F(3,10**12)
X=F(5,10**6)
def exp_up(x):
    assert 0<=x<=2
    return up(sum(x**i/factorial(i) for i in range(21))+x**21/factorial(21)/(1-x/22))

def weights(v,n):
    # Fourier l1 moments for derivatives, l2 moments outside shell one.
    a=[F(0)]*5; norm={}
    for k,b in v.items():
        l=dot(k,k)
        g=T**(2*n-2)*dot(b,b)*prod(F(3*i,n)**i for i in k[3:])
        for j in range(1,5): a[j]+=root(g*l**j)
        if l>1:
            idx=k[:3]
            norm[idx]=norm.get(idx,F(0))+root(g)
    q=[root(sum(dot(k,k)**j*b*b for k,b in norm.items())) for j in range(6)]
    return a,q

def data():
    pm,dm=[F(0)],[F(0)]
    sh={}
    D=[[F(0)]*5 for i in range(K+1)]
    Q=[F(0)]*6
    for n,(p,d) in enumerate(old['levels'](),1):
        pm.append(old['mass'](p,n)); dm.append(old['mass'](d,n))
        sh.update((k,v) for k,v in p.items() if dot(k,k)==1)
        if n==1:
            D[n]=[0,F(1),root(3),root(3),root(3)]
        if n==2:
            for j in range(1,5):D[n][j]=T*root(3*2**(j-1))
            Q=[root(3*2**j)/8 for j in range(6)]
        if n>2:
            a,q=weights(p,n); b,r=weights(d,n)
            D[n]=[up(x+MU*y) for x,y in zip(a,b)]
            Q=[z+up(x+MU*y) for z,x,y in zip(Q,q,r)]
    H=old['shellpoly'](sh)
    old['curvature'](H);old['edge']();old['rects'](H)
    for m,x,z in [(F(3),F(3,10**7),F(75,10**8)),(F(7,2),F(13,10**7),F(25,10**7)),(F(4),X,F(1,10**5))]:
        assert old['domain'](pm,dm,H,m,x)<z
    old['rates'](H)
    assert F(35,10000)+6*F(1,10**5)+F(1,250) < F(1,128)
    center=sum(v for k,v in H.items() if sum(k)<=6)
    assert center+F(75,10**8)<F(2293,10**5)
    # Recompute the finite residual sum used for M=3.
    P,B=[[F(0)]+[up(row[n]*root(F(3)**n)) for n in range(1,K+1)] for row in [pm,dm]]
    P[1]=B[1]=root(9);P[2]=3*T;B[2]=6*T
    A=[up(x+MU*y) for x,y in zip(P,B)]
    C=A.copy();C[1]=up(root(3)*(1+MU));C[2]=A[2]/2
    e=[F(0)]
    for n in range(1,K+1):
        res=MU**2*(n*n*B[n]+sum(i*B[i]*B[n-i] for i in range(1,n))*T)/(n+1)
        lin=sum(i*(e[i]*C[n-i]+(A[i]+e[i])*e[n-i]) for i in range(1,n))
        e.append(up(res+T*lin/max(1,n-1)))
    assert sum(e)<ep
    for j in range(6):
        assert (F(41,40)**j)**2*3<4
        b=X*root(max(F(3,4)**n*n**(2*j) for n in range(15,41)))
        Q[j]+=ep*K**j+b
        if 1<=j<=4:
            D[1][j]+=ep*K**j
            D[14][j]+=b # rho**14 <= rho**13
    print('High-shell H[0..5] bounds:',*(dec(z,True,7) for z in Q))
    # Q0 can be replaced by sqrt(2 F) at T.
    Q[0]=root(F(4586,10**5))
    return D,Q

def lattice():
    R=32
    count={}
    for i in range(-R,R+1):
        for j in range(-R,R+1):
            for k in range(-R,R+1):
                r=i*i+j*j+k*k
                if r:count[r]=count.get(r,0)+1
    total=sum(up(F(num,m*m)) for m,num in count.items())+(24+F(2,R**2))/R
    assert total<18
    print('Lattice inverse fourth power sum below',dec(total,True,6))

def adjoint(D,Q,N=256):
    h=T/N
    B=[[F(0)]+[up(sum(D[n][j]*F(i+1,N)**(n-1) for n in range(1,K+1))) for j in range(1,5)] for i in range(N)]
    g=[F(0)]
    for b in B:g.append(g[-1]+h*b[1])
    E=exp_up(g[-1])
    assert E*E < 2
    assert E*Q[0]<F(301,1000)
    print('Strain integral and amplification below',dec(g[-1]),dec(E))
    y=Q[:4];cost=F(0)
    for i in reversed(range(N)):
        _,s,d2,d3,d4=B[i]
        assert 4*s*h<1
        for j in range(4):
            b=[F(0),d2*y[0],3*d2*y[1]+d3*y[0],6*d2*y[2]+4*d3*y[1]+d4*y[0]][j]
            y[j]=up((y[j]+h*(b+2*V*Q[j+2]))/(1-h*(j+1)*s))
        cost+=2*h*y[3]*exp_up(2*g[i+1])
    print('Dual H[0..3] bounds:',*(dec(z,True,7) for z in y))
    print('Quadratic error coefficient below',dec(cost+F(1,2)))
    assert cost<5 and y[3]<20

def shear():
    # Heat walks for the passive component and its initial mixed sideband.
    def bounds(lo,hi):
        xl=F(10**15)*root(lo)/4
        xl=F(xl.numerator//xl.denominator-1,10**15)
        x=root(hi)/4
        assert 0<xl and xl**2<=lo/16<=hi/16<=x**2 and x<F(39,100)
        # h at T. First cosine-return term can only decrease h.
        tail_h=(x**4/64)/(1-x**2/36)
        tail_k=(x**5/384)/(1-x**2/48)
        h=1-x**2/4-tail_h
        k=xl*(1-2*MU)/2-x**3/16-tail_k
        assert h>0 and k>0
        # Upper bound on all times using absolute walks.
        Kmax=x/2+x**3/16+tail_k
        bl=root(3-hi)-F(1,10**18)
        assert 0<bl and bl**2<=3-hi
        return (1-2*MU)*bl*h*k, (1-2*MU)*k*k,Kmax*Kmax
    l=F(63396599,10**8);r=F(63396601,10**8)
    A= bounds(l,r);B=bounds(3-r,3-l);C=bounds(F(3,2),F(3,2))
    print('Matched edge slopes above',dec(A[0],False,7),dec(B[0],False,7))
    print('Symmetric amplitude slope above',dec(C[0],False,7))
    print('Centered half-gap coefficient above',dec((B[1]-A[2])/2,False,7))
    assert A[0]+B[0]>F(294,1000) and C[0]>F(18,100) and B[1]-A[2]>F(24,1000)

def comparisons():
    c=old['C0'];err=old['UPPER']+3*old['EC']+old['ED']
    assert c+old['EC']<F(7676,10**6)
    assert F(301,1000)+4*F(7676,10**6)*root(F(27,2))<F(415,1000)
    assert 4*F(7676,10**6)*12<F(37,100)
    scale=F(400,3)
    R=F(15285,10000)
    for den in (10**4,10**6):
        d2=F(3,2*den);d=root(d2)
        errors=[err+F(301,1000)*d+d2/2,err+F(415,1000)*d+F(87,100)*d2,err+F(55,10)*d2,err+F(587,100)*d2]
        print('Tail fraction 1/'+str(den)+' of core. Filtered, bounded, centered filtered, centered bounded (pp)')
        print('upper',*(dec(scale*x,True,7) for x in errors))
        print('gain above',*(dec(R/(scale*x),False,4) for x in errors))
        minima=([2,2,12,11] if den==10**4 else [23,18,91,91])
        assert all(b*scale*x<R for b,x in zip(minima,errors))
    print('All finite certificates passed.')

if __name__=='__main__':
    D,Q=data()
    lattice()
    adjoint(D,Q)
    shear()
    comparisons()
