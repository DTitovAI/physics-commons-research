"""Additional finite checks of the single-well example."""
from fractions import Fraction as F
from math import factorial

def crystals():
    # Compute coefficients of F and G in d/dy for y=r^2.
    # For -u^(-a) P(2 log u), u=1+y, derivative u^(-a-1)(-a P + 2P') for u^(-a)P.
    def diff(A,a):
        d,s,c=A
        return (-a*d,-a*s-2*c,-a*c+2*s)
    coefs=[]
    for i in range(101):
        a=F(5,4)+F(i,400)
        f=diff((-2,-1,0),a)
        g=diff(f,a+1)
        assert f==(2*a,a,-2)
        assert g==(-2*a*(a+1),4-a*(a+1),4*a+2)
        assert f[0]**2>f[1]**2+f[2]**2
        assert (F(11,2)-f[0])**2>=f[1]**2+f[2]**2
        assert sum(map(abs,g))<17
        coefs.append(g[0]+g[2])
    assert min(coefs)==F(1,2)
    print('12174 comparison: coefficient checks at',len(coefs),'rational exponents, min G(0)=',min(coefs))
    # 79*2^(5/2) < 512. 18 - 17 > 0.
    assert 79**2*2**5<512**2 and 18-17>0
    # A wrong frequency 1 instead of 2 makes the G(0) argument fail.
    for a in (F(5,4),F(3,2)):
        assert -2*a*(a+1)+2*a+1<0
    print('Frequency-one control fails the proposed positive-curvature-at-zero-phase test as expected.')

def exp_bounds(q):
    # Positive arguments below 14
    s=sum(q**n/F(factorial(n)) for n in range(101))
    return s,s+q**101/F(factorial(101))/(1-q/102)

def estimates():
    c=F(1,10**120)
    # Z6: sum n^-2 from 3 is <= integral from 2.
    assert 6+9*F(1,2)<12
    # 1/sqrt(2) < 71/100
    r=F(71,100)
    assert 2*r*r>1
    assert 25*11/(1-r)<500*F(36,16)
    assert (1+F(16,25))*exp_bounds(F(4,5))[1]<4
    # Well, separation and shell bounds.
    assert 12>17*c*(F(5,2)**3) and F(3,5)>3*500*c
    assert F(4,3)**12-2*F(4,3)**6>3*c
    assert 50*F(4,3)**4/(1-F(1,16))+75*c*F(4,3)/(1-r)<200
    assert 2**10-2*2**4-3*c>200
    e11=exp_bounds(F(11))[0]
    e13=exp_bounds(F(13))[1]
    assert 72/e13*(F(12**5,120)-169)>F(1,10)
    # Start at n=3 for m-1 and P. Bound all subsequent ratios by 3/exp(11).
    tail=9*27/e11**2/(1-3/e11)
    assert tail/6<F(1,10**6) and tail<1
    assert F(1,12)-F(1,10**6)>F(1,13)
    assert F(1,13*12*7)>F(1,10**4)
    assert 1/(1-F(12,10**6))<F(101,100)
    assert 36*3*27/e11/(1-3/e11)<F(1,10)
    assert exp_bounds(F(68,100)*F(22,7))[1]<10
    assert 6-5*F(101,100)-F(1,10)-F(1,10**24)>F(1,2)
    assert 81*10**24+28+10**12<10**27
    assert (1+4*200)**2<10**6 and (1+4*4)**2<10**3
    # Use the looser scale factor 2^(6+2) for the two profiles on annuli.
    assert 96*(512+500*1000)*2**8 < 10**12
    assert 500*2**6<10**5
    assert 10**12/(1-r)**2+10**5/(1-F(1,8))<10**14
    assert 10**(70+14+34)*c<F(1,2)
    print('Scalar bounds for the pressure correction, contact, shell and absorption estimates passed.')
    print('Conservative loss coefficient at c=1e-120:',10**(70+14+34)*c)
def flexible():
    c=F(1,10**120)
    # Lower bound on F, upper bound on negative change to the remote force.
    assert (F(5,2)-F(14,100))**2 > F(5,4)**2+4
    assert F(14,100)**2>2**5*F(5,1000)**2
    assert F(1,2)**2>2**7*F(5,1000)**2
    assert c*(17*2**8+F(2*2**7,400))<12
    assert F(4,3)**12-2*F(4,3)**6>4*c
    assert 50*F(4,3)**4/(1-F(1,16))+100*c*F(4,3)/(1-F(71,100))<200
    assert 2**10-2*2**4-4*c>200
    bound=12*F(100,99)**3*25/(1-F(71,100))
    assert bound<1200<50*36
    assert 36*(1-F(99,100)**6)>1200*c
    assert 4**6*(1+8+24+96+2*8*24+42*16)<5*10**6
    assert 20*50*5*10**6+96*513<10**12
    assert 96*(513*2**5+50*49*2**8)<10**12
    assert 50*4**6<10**6
    assert 10**12/(1-F(71,100))**2+10**6/(1-F(1,8))<10**14
    print('Untuned profile ball: shape, separation, positive curvature, opposite pressure signs, cutoff and absorption checks passed.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    crystals()
    estimates()
    flexible()
