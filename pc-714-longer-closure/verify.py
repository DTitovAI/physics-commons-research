"""Outward rational arithmetic for the smooth prediction window and low-mode errors.
All assertions are finite checks. There is no PDE solver in this file."""
from fractions import Fraction as F
from math import factorial
from itertools import permutations
if not __debug__:
    raise SystemExit('Run with assertions enabled.')
D=10**15
def up(x):return F(-((-x*D)//1),D)
def dn(x):return F((x*D)//1,D)
def expbounds(x):
    # Taylor through 32, geometric tail on [0,6].
    assert 0<=x<=6
    y=F(1)
    for j in range(32,0,-1):
        y=1+x*y/j
    return dn(y),up(y+x**33/factorial(33)/(1-x/34))
def expup(x):return expbounds(x)[1]
def expdn(x):return expbounds(x)[0]
b=F(11,20)
d=F(3,5)
e=F(93,100)
l=F(19,5)
h=F(817,1000)
f=F(28,5)
p=F(17)
smax=F(5,16)
def constants():
    # A diagonal traceless unit tensor diag(1,-1,0)/sqrt(2).
    # Hermite covariance for the order-four far tensor with two slots contracted.
    pairs=list(permutations(range(4)))
    tot=0
    for i in range(3):
        for j in range(3):
            for k in range(2):
                for m in range(2):
                    a=(i,j,k,k)
                    z=(i,j,m,m)
                    tot+=(-1)**(k+m)*sum(tuple(z[v] for v in w)==a for w in pairs)
    assert F(tot,32)==F(15,4)<4
    pi0=F(314,100)
    assert (l/4)**4*pi0>F(5,2)
    assert b**2>F(3,10)
    assert d**4>F(1,8)*F(2,15)**2*(6**3*60)/4**4
    assert e**4*pi0>F(1,4)*F(3,4)**2*16
    assert h*h>F(2,3) and F(41,100)**2>F(1,6)
    assert expdn((f-F(41,100))/b-5)>(2*d/b)**4*2/b
    assert expdn(((p-2-h/2)/(2*b)-8)/4)>2*d*e/b**2
    assert (2*l+4*p)/6==F(63,5)>f
    print('Pressure, transport, and comparison constants passed.')
def loggrad(s):
    # log gradient envelope v(s)=12.6*s - (70/33)*(1-exp(-3.3*s))
    lo,hi=expbounds(F(33,10)*s)
    return dn(F(63,5)*s-F(70,33)*(1-1/hi)),up(F(63,5)*s-F(70,33)*(1-1/lo))
def out(x):return '%d.%08d'%divmod(x*10**8//1+1,10**8)
def window():
    constants()
    step=F(1,8192)
    N=int(smax/step)
    assert N*step==smax
    tlo=thi=inv_g=F(0)
    inv_g=F(1)
    v=F(0)
    c=r=F(0)
    goals=[F(1,64),F(1,32),F(1,16),F(1,10),F(1,8)]
    print('horizon | s upper | orders 2, 3 and 4 upper bounds divided by t, t^2 and t^3')
    for i in range(1,N+1):
        s=i*step
        lg,ug=loggrad(s)
        dt=up(step*inv_g)
        inv_g=up(1/expdn(lg))
        tlo+=dn(step/expup(ug))
        thi+=dt
        U=expup(l*s)
        v+=up(U*dt)
        Z=U-1+v
        a=up((expup(h*thi)-1)/h)
        c+=up((U+1)*a*dt)
        r+=up(2*(2*c+F(708,1000)*Z*a)*dt)
        if goals and tlo>=goals[0]:
            T=goals.pop(0)
            S2=2*a/T
            S3=(a*a+F(1415,1000)*c)/T**2
            S4=(r+F(1415,1000)*a*c)/T**3
            print(str(T),*(out(x) for x in (s,S2,S3,S4)))
            if T==F(1,16):assert S4<F(61,10)
    assert not goals and tlo>F(1,8)
    assert F(708,1000)**2>F(1,2) and F(1415,1000)**2>2
    assert expup(ug)<14 and U<F(33,10) and expup(p*smax)<204
    assert S2<F(211,100) and S3<F(16,5) and S4<F(91,10)
    print('Covered time greater than',tlo*10**8//1,'/ 100000000. Endpoint upper bounds U, G, B:',*(out(x) for x in (U,expup(ug),expup(p*smax))))
    return S2,S3,S4


def pairs():
    A,B,C,K,Q=F(59,100),F(1,2),F(5,8),F(9997,10000),F(3,100)
    R=A*B*C*K/(A*A+B*B+C*C/2)
    # max sin^2(y) - (3/4)y at (pi - arcsin(3/4))/2 or zero
    x=F(85,100)
    assert x-x**3/6+x**5/120-x**7/5040>F(3,4)
    assert (F(3,4)*(F(314,100)-x)/2-F(1,2))**2>F(7,64)
    assert K<1<K*K+Q*Q and Q<F(1,2)<K
    assert A*A+B*B+C*C<1
    assert K*K*(B*B+C*C)+Q*Q*(A*A+C*C)<1
    # Simultaneous increments via the unit sphere, forecast.md Section 4.
    assert 0<Q<=K
    chord=F(3,2)*(K**3*(B*B+C*C)+K*Q**2*C*C+Q**3*A*A)
    assert chord==F(122958617507079,128000000000000)<F(961,1000)
    print('Squared gradient half-Holder bound via chords:',chord,'< 0.961')
    m=F(1,100)*Q*Q/8
    heat=1-F(2,800)
    # Odd and even walk bounds for |A*K*t|<=0.09
    x=F(9,100)
    assert F(7,10)*K/8<x
    assert F(1,2)*(1-2*m)-F(3,16)*x*x-F(7,25)*x**4>F(497,1000)
    assert F(2**5,120)/(1-x/3)<F(7,25)
    assert F(3,16)*(1-24*m)-F(7,25)*x*x*F(17,12)>F(182,1000)
    assert (1-6*m)/2-F(16,24)*x*x/(1-2*x/5)>F(49,100)
    r2=2*R*heat*F(497,1000)
    r4=2*R*(A*K)**2*heat*F(182,1000)/4
    a0,b0=F(7,10),F(57,100)
    assert 2*a0*a0<1 and 3*(a0*a0*Q**3+b0*b0*K**3)<1
    r3=heat*F(49,100)*a0*a0*b0*b0*K*K/(2*(a0*a0+b0*b0))
    assert r2>F(229,1000) and r3>F(47,1000) and r4>F(72,10000)
    print('Matched-pair lower coefficients above',*(str(v*10**7//1)+'/10000000' for v in (r2,r3,r4)))
    assert F(229,1000)*64>F(16,10)*F(91,10)*(1+F(2,800))
    assert F(229,1000)*F(16)**2>F(95,10)*F(61,10)*(1+F(2,1600))


def sqrtup(x):
    from math import isqrt
    r=F(1+isqrt(x*D**2//1),D)
    assert r*r>x
    return r

def long_case():
    A=Q=F(1,2)
    nu=F(1,10**6)
    T=F(3006,625)
    X=A*T
    assert X==F(1503,625)
    # J0 via the power series, with alternating tail
    z=X*X/4
    j0=sum((-z)**i/factorial(i)**2 for i in range(13))
    assert 0<j0-z**13/factorial(13)**2<j0<F(14,10**6)
    err=nu*(T+Q*Q*(A*T*T+A*A*T**3/3))
    eps=j0+err
    assert eps<F(3,100000)
    loss=eps**2+2*nu*T*F(6,5)
    assert loss<F(2,100000)
    panels=512
    G=X/panels*sum(sqrtup((1+Q**2*(1+(X*i/panels)**2))/3) for i in range(1,panels+1))
    amp=expup(G)
    assert amp<F(615,100)
    delta=F(1,100)
    pert_loss=(eps+sqrtup(F(2))*delta*amp)**2+2*nu*T*F(6,5)*2*(1+delta**2)
    assert pert_loss<F(8,1000)
    print('Time',T,'upper bounds for |J0|, viscous comparison and strain integral:',out(j0),out(err),out(G))
    print('Amplification below',out(amp),'missing fractions below',out(loss),out(pert_loss))
    print('Robust nonlinear exit above 99.2% of initial band energy.')
    assert Q*Q*A**4/4==F(1,256)
    print('Fourth-order endpoint statistics: 0 and',Q*Q*A**4/4)
    # Strict margins for the randomly oriented regions in packets.md, section 6.
    parallel=expup(X*sqrtup(1+Q*Q)/2)
    assert parallel<F(39,10)
    low=F(99,100)
    assert 2*(1+delta)**2/low<F(21,10)
    assert sqrtup(2/low)*delta*F(615,100)<F(88,1000)
    assert sqrtup(2/low)*delta*F(39,10)<F(56,1000)
    assert eps**2<F(6,10**5)<F(8,1000)**2
    assert 1-2*nu*T>F(99994,10**5)>F(99996,10**5)**2
    assert 1-F(96,1000)**2-2*nu*T*F(6,5)*F(21,10)>low
    assert 1-(F(99996,10**5)-F(56,1000))**2<F(11,100)
    print('Parallel amplification in the large-region limit below',out(parallel))
    print('Perturbed-region separation above 88 percentage points under the stated hypotheses.')

if __name__=='__main__':
    window()
    pairs()
    long_case()
    print('All rational checks passed.')
