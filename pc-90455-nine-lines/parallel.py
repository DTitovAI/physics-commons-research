"""Integer interval proof of the pair lemma. Python >= 3.8. No dependencies."""
from math import isqrt
if not __debug__:raise RuntimeError('Enable assertions')
S=10**8
T=76300000 # lower bound for the required distance
def up(x):return isqrt(x)+1
def precheck():
    from fractions import Fraction as Q
    t=Q('0.76536')
    assert (2-t*t)**2>2  # tau > t
    assert 4*(Q('.343')**2+(1-Q('.343')**2)*Q('.17')**2)<t*t
    u=Q(22,63)
    assert u-u**3/6+u**5/120<Q('.343')
    C=Q('.70710679')
    assert C*C>Q(1,2)
    for h,s,t0,c in [(Q('.0045'),Q('.17'),Q('.71'),Q('.708')),
                      (Q('.000005'),Q('.0045'),Q('.7631'),Q('.707107'))]:
        assert (C+h*h)<c*(1-h*h)
        assert (1+2*h/s)**2 < (1+t-t0)**2*(1-h*h)
    delta=Q(1,10**6)
    assert (1-delta**2/2+delta-delta**3/6)**2>2*Q('.707107')**2
    a,f=Q('.986'),Q('.223')
    def low(x):return Q(isqrt(x.numerator*S*S//x.denominator),S)
    assert a*low(1-f*f)-f*(low(1-a*a)+Q(1,S))>Q('.92398')
    assert 2/(1+low(1-f*f))<Q('1.01')**2
    assert 2*Q('.92398')**2>1+C
    print('Cone thresholds and small-cap test pass.')
precheck()
def box(split):
    ab=(5400000,16300000) if split else (T,98600000)
    stack=[(ab,ab,(0,up((2 if split else 3)*S*S)))]
    cuts=[0,0]
    while stack:
        bounds=stack.pop()
        (a,A),(c,C),(x,X)=bounds
        q=30000000 if split else (101*(A+C-2*T)+99)//100
        d=max(A-c,C-a)
        b,B=isqrt(S*S-A*A),up(S*S-a*a)
        e,E=isqrt(S*S-C*C),up(S*S-c*c)
        H=up(max(B-e,E-b)**2+(B*E*X*X+S*S-1)//(S*S))
        # Exclude by tangency-point distance.
        if d*d+H*H < (T-q)**2:
            cuts[0]+=1
            continue
        # Exclude by the infinite-line normal inequality. Twice the
        # scaled lower bound for sin(Delta) is x*sqrt(4-X^2).
        left=T*isqrt(4*S*S-q*q)-2*S*d
        assert left>0
        if left*x*isqrt(4*S*S-X*X) > 2*S*S*(q*q+2*q*H):
            cuts[1]+=1
            continue
        j=max(range(3),key=lambda k:bounds[k][1]-bounds[k][0])
        l,r=bounds[j];m=(l+r)//2
        assert l<m<r, bounds
        for interval in [(l,m),(m,r)]:
            stack.append(bounds[:j]+(interval,)+bounds[j+1:])
    print('split' if split else 'one arc', 'feet / normal exclusions', *cuts)
box(True)
box(False)
print('PASS. Both interval covers close.')
