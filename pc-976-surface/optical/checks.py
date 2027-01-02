"""Algebraic checks for the optical normalization and the ordered response."""
import itertools
import math
from fractions import Fraction as F

def channel(s1,s2,b1,b2):
    return s1-max(0,s1-b1), s2-max(0,s1-b1,s2-b2)

def calibrated(a,x):
    return a*x-x*x/2 if x<=a else a*a/2

def test_response():
    grid=[F(i,4) for i in range(9)]
    pairs=list(itertools.combinations_with_replacement(grid,2))
    changed=0
    for (s,t),(b,c) in itertools.product(pairs,repeat=2):
        lo,hi=channel(s,t,b,c)
        if hi<min(t,c):
            changed+=1
        assert 0<=lo<=hi and hi-lo<=t-s and lo<=min(s,b) and hi<=min(t,c)
        # Honest brute-force comparison on this grid.
        for x,y in pairs:
            if x<=s and x<=b and y<=t and y<=c and y-x<=t-s:
                assert lo>=x and hi>=y
    assert channel(1,1,F(1,4),F(3,4))==(F(1,4),F(1,4))
    print('Ordered grids',len(pairs)**2,'tightenings vs separate minima',changed)
    n=0
    for j in range(-12,13):
        r=F(5,4)**j
        b,s=(r-1/r)/2,(r+1/r)/2
        assert s*s==1+b*b
        for i in range(-20,21):
            k=s*F(i,20)
            # Rational starting boost, then the selected constant.
            for ell in range(-4,5):
                d=F(3,2)**ell
                X,Y=(k+b)*d,(k-b)/d
                if Y: a=abs(Y)
                elif X: a=1/abs(X)
                else: a=1
                X,Y=a*X,Y/a
                K,B=(X+Y)/2,(X-Y)/2
                S2=1+B*B
                assert K*K<=S2
                # Use the squared distance from the saturation point.
                assert (S2-K*K)/2==(1+b*b-k*k)/2
                assert calibrated(s,s-abs(k))==(1+b*b-k*k)/2
                if k<0: assert s-k>=s-abs(k)
                n+=1
    print('Exact rational spherical comparisons',n)
    # Large shear test: for a -> 2 on the ingoing null ray C -> 5/4.
    for n in (10,100,1000,10000,100000):
        y=1-2/n
        a=math.sqrt(y*y+3)
        k=(a+y/a)/2
        b=(a-y/a)/2
        s=math.hypot(1,b)
        x=2/(n*(s+k))
        assert abs(n*calibrated(s,x)-1)<1.e-14
    assert abs(n*x-.8)<2.e-5
    print('Radiation control (linear, corrected, target)',round(n*x,6),round(n*calibrated(s,x),6),1)

def test_frame():
    # Start with an arbitrary zero-mean potential and co-closed remainder.
    def mean(x):return math.fsum(x)/len(x)
    def fix(h,Y):
        c=.5*math.log(mean([math.exp(-2*a)*b*b for a,b in zip(h,Y)]))
        return [a+c for a in h]
    n=0
    for i in range(1,42):
        q=[math.sin(i*j*.27) for j in range(17)]
        h=[x-mean(q) for x in q]
        y=[0 if j%3==0 else math.cos(i-j) for j in range(17)]
        a=fix(h,y)
        assert abs(mean([(math.exp(-u)*v)**2 for u,v in zip(a,y)])-1)<2.e-14
        for k in range(-8,9):
            w=[k*.047*j-2 for j in range(17)]
            wp=[v-u+mean(w) for u,v in zip(w,h)]
            b=fix(wp,[math.exp(-u)*v for u,v in zip(w,y)])
            assert max(abs(x-y-z) for x,y,z in zip(a,b,w))<2.e-14
            n+=1
    print('Changes of starting frame',n)
    for i in range(-20,21):
        t=i/100
        a=1-t+t*t/2
        x,y=t/math.sqrt(2),(2-t)/math.sqrt(2)
        assert 3*(1+(t-1)**2)>abs(1+(t-1)**2+2*a)
        assert y>0 and (x==0 if i==0 else x*i>0)
        assert abs(x*y-(1-(t-1)**2)/2)<1.e-15
    print('Dynamical slices',41)



# Exact sphere averages in the independent interface calculation.
# The time-dependent collar has angular metric at rho = 0 equal
# to (1+k*tau) times the round metric. Set tau to rational values
# giving rational R, so all multipliers can be checked exactly.
def interface_checks():
    mean_z2=F(1,3)
    d2=(mean_z2-mean_z2**2)/18
    split=mean_z2/2
    loss=split**2/2-d2
    assert (split,d2,loss)==(F(1,6),F(1,81),F(1,648))
    k=F(1,25)
    for i in range(1,100):
        R=1+F(1,1000*i)
        tau=(R*R-1)/k
        # coefficients in the formal basis (I, Y_delta)
        H=(k/2,k*tau)
        K=(k/2,0)
        X=[(a+b)/R for a,b in zip(H,K)]
        Y=[(a-b)/R for a,b in zip(H,K)]
        boost=k*tau/R
        assert [v/boost for v in Y]==[0,1]
        assert [boost*v for v in X]==[k*k*tau/(R*R),k*k*tau*tau/(R*R)]
    print('Interface coefficients',split,d2,loss,'and 99 exact collar checks')
if __name__=='__main__':
    test_response()
    test_frame()
    interface_checks()
    print('PASS')
