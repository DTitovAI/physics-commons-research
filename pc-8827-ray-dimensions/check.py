"""Finite consistency checks for the identities used in the proof."""
from fractions import Fraction as Q
from math import exp, log, sqrt

def test_weights():
    # Finite invertible test model for the algebra, with durations in log 2 units.
    n=31
    roof=[1+(3*i)%5 for i in range(n)]
    h=[Q(1+min(i%9,8-i%9),1) for i in range(n)]
    E={8,17,26}
    assert all(h[j]==h[j+1]==1 for j in E)
    tested=0
    for sign in [-1,1]:
        g=[Q(1,16**roof[j]) if j in E else Q(1) for j in range(n)]
        H=[g[j]*h[j]**sign for j in range(n)]
        R=[Q(1,16**roof[j])*H[(j+1)%n]/H[j] for j in range(n)]
        assert all(0<r<=1 and (r==1)==(i in E) for i,r in enumerate(R))
        for t in range(0,260,3):
            hits=[0]*n
            for start in range(n):
                i,S,W=start,0,Q(1)
                while S+roof[i]<=t:
                    S+=roof[i]
                    W*=R[i]
                    i=(i+1)%n
                assert W*16**t == H[i]/H[start]*16**(t-S)
                hits[i]+=1
                tested+=1
            assert max(hits)<=1+Q(max(roof),min(roof))
    print("PASS raw time endpoint identity, opening and count bound",tested)

def test_tail():
    # Substitute y=sqrt(1+s) in the maximal tail.
    for k in (1,2,10,100,1000):
        value=Q(0)
        for j in range(50):
            # integral from k+j to k+j+1 of 2*y*exp(-2*(y-k))
            value+=((k+j+0.5)*exp(-2*j)-(k+j+1.5)*exp(-2*(j+1)))
        assert abs(float(value)-(k+0.5))<1.e-9
    print("PASS integrated square-root deficit at five shell starts")

def test_alternation():
    # In each growing interval qF-2s is convex. In each flat interval it decreases.
    for q in (1.01,1.25,2.,5.,11.):
        L,F,peak=2,0.,0.
        for j in range(8):
            U=L*L
            if j%2==0:
                F+=2*(U-L)-2*(sqrt(1+U)-sqrt(1+L))
            peak=max(peak,q*F-2*U)
            d=2-peak/(U*(q-1))
            assert -1.e-10<=d<=2+1.e-10
            if j>=6:
                assert abs(d-(0 if j%2==0 else 2))<1.e-8
            L=U
    print("PASS five orders, eight alternating scale intervals")

def test_stretch():
    # Diagonal shuttle, two radii 2/5 and 1/5.
    t=sqrt(0.5)-0.6
    def matrix(k):
        return [[1,t],[2*k,1+2*k*t]]
    B,A=matrix(5),matrix(2.5)
    P=[[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    tr=P[0][0]+P[1][1]
    assert abs(P[0][0]*P[1][1]-P[0][1]*P[1][0]-1)<1.e-13
    step=log((tr+sqrt(tr*tr-4))/2)
    for a in (0.2,0.8,1.4,1.8):
        offset=1/(2-a)**2
        for q in [1.1,2,7]:
            for m in (10,50,500):
                L=(m+0.7)*step
                def value(s):
                    return q*a*max(0,s-offset)-2*s
                expected=max(0,value(L))
                discrete=max(value(j*step) for j in range(m+1))
                assert 0<=expected-discrete<=(q*2+2)*step
    print("PASS determinant and stable-ray sampling error in 36 power tests")

if __name__=="__main__":
    assert __debug__
    test_weights()
    test_tail()
    test_alternation()
    test_stretch()
