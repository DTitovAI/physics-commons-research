"""Independent rational reductions. Python 3, assertions on, this directory."""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

grid=10**19
def down(t):
    return Q(int(t*grid//1),grid)
def up(t):
    return -down(-t)
def zm(t):
    # exp(-2/t), alternating series, odd partial sum first
    a=Q(-2)/t
    term=s=Q(1)
    for k in range(1,28):
        term*=a/k
        s+=term
    return down(s),up(s+term*a/28)

def S(z): return z/(1-z+z*z)
def ring(z,L): return (1+z*z*L)/(1+z*z*L+(1/z-z)**2)
def F(z,a,b,c):
    L=(z*(a*b+b*c+c*a)+3*z*z*a*b*c)/(1+z**3*a*b*c)
    return ring(z,L)

def Phi(z,r):
    def u(t):return (1-z*z*t)/(1+3*z*z*t)
    a,b,c=u(1),u(S(z)),u(r)
    return 3*(a*b+b*c+c*a)-1

# Qian cap (18 internal sites). Divide out the outer ring. For each of the
# two outer conditions on the remaining 15 sites, sum the subvectors first.
def pair(a,b,c):
    return ((a,b),(b,c),(c,a))
def cuts(edges): return sum(a!=b for a,b in edges)
triples=list(product([1,-1],repeat=3))
def spoke(old,inner):
    return sum((a!=w)+(b!=w) for (a,b),w in zip(pair(*old),inner))
def core(z,U):
    def side(a,b,w):
        return sum(z**cuts([(p,a),(p,b),(p,w),(r,w),(r,a),(r,p),(t,p),(t,w),(t,r)])
                   for p,r,t in triples)
    Z=0
    for V in triples:
        v=z**(spoke(U,V)+cuts(pair(*V)))
        for (a,b),w in zip(pair(*U),V):
            v*=side(a,b,w)
        Z+=v*sum(z**(spoke(V,W)+cuts(pair(*W))) for W in triples)
    return Z
def Qrange(l,h):
    # All coefficients nonnegative, and the core is cyclic.
    return (down(ring(l,3*core(l,(-1,1,1))/core(h,(1,1,1)))),
            up(ring(h,3*core(h,(-1,1,1))/core(l,(1,1,1)))))

def dp(t,N):
    z,zu=zm(t)
    qr,_=Qrange(z,zu)
    best=[]
    for k in range(N+1):
        trial=[Q(1)]
        if k: trial.extend([best[-1],S(z)])
        if k>=18: trial.append(qr)
        if k>=3: trial.append(ring(z,3*best[k-3]))
        m=k-4
        for i in range(m//3+1):
            for j in range(i,(m-i)//2+1):
                trial.append(F(z,best[i],best[j],best[m-i-j]))
        best.append(down(min(trial)))
    return Phi(z,best[-1])

def cell(z):
    r=ring(z,3)
    s=S(z)
    e=F(z,Q(1),Q(1),Q(1))
    return F(z,F(z,s,r,r),F(z,s,r,e),F(z,r,r,r))

def fixed(z,rounder,seed):
    r=Q(seed)
    for _ in range(48):
        r=rounder(F(z,r,r,r))
    return r

if __name__=='__main__':
    report=json.loads(Path('check_output.txt').read_text())
    lo,hi=map(Q,report['theta_interval'])
    a,b=Q('4.48496'),Q('4.48497')
    required=Q(report['required_theta_lower_bound'])
    assert a<required<Q('4.484963991812')<b<lo
    assert lo-required>Q('0.00001285350')
    assert report['research_target_met'] and report['valid'] and report['q_budget']==9
    ex=dp(a,39)
    assert ex<Q('-0.000099')
    z=zm(b)[1]
    ok=Phi(z,cell(z))
    assert ok>Q('0.0000041')
    print("43 or fewer: Phi upper at 4.48496",up(ex))
    print("44 example: Phi lower at 4.48497",down(ok))
    print("cell size range checked up to 43, Qian cap and unary rings included")
    x,y=Q('4.49475020323'),Q('4.49475020324')
    l,lh=zm(x)
    hl,h=zm(y)
    assert Q('.64')<zm(a)[0]<h<Q('.65')
    assert Phi(lh,fixed(lh,up,1))>0>Phi(hl,fixed(hl,down,0))
    u,v=fixed(l,down,0),fixed(h,up,1)
    p,q=Qrange(l,h)
    assert min(S(l),p,ring(l,3*u))>v
    assert Q('.62424')<u<v<Q('.62425')
    print("fixed-point bracket",u,v,"Qian leaf ratio bracket",p,q)
    # f'(r)=3 z^2 D [s(zr)+zr s'(zr)] / [1+3 z^2 r s(zr)+D]^2
    d0,d1=(1/h-h)**2,(1/l-l)**2
    j,k=l*u,h*v
    assert 0<j<k<Q(1,2)
    g0=S(j)+j*(1-k*k)/(1-j+j*j)**2
    g1=S(k)+k*(1-j*j)/(1-k+k*k)**2
    low=down(3*l*l*d0*g0/(1+3*h*h*v*S(k)+d1)**2)
    high=up(3*h*h*d1*g1/(1+3*l*l*u*S(j)+d0)**2)
    assert 3**1345*high**1000 < 1 < 3**1347*low**1000
    print("diagonal derivative bracket",low,high)
    print("gap exponent in (1.345,1.347)")
