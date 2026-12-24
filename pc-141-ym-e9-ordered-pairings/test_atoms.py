"""Exact diagnostics for the transition-atom identities of proof.md. Energy unit is log(2), time step one."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from math import isqrt
assert __debug__
def mm(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def tr(A):
    return sum(a[i] for i,a in enumerate(A))
def trans(A):
    return list(zip(*A))
def series(*As):
    v=As[0]
    for A in As[1:]: v=mm(v,A)
    return v
def test():
    E=[0,1,1,2,3,5]
    rng=range(len(E))
    def T(n): return [[Q(2)**(-n*e) if i==j else Q(0) for i,e in enumerate(E)] for j in rng]
    A=[[Q((i+1)*(j+3)%13+1,11) for j in rng] for i in rng]
    At=trans(A)
    M=60
    Z=tr(T(M))
    prob=[Q(2)**(-M*e)/Z for e in E]
    q=1-prob[0]
    r,n=1,1
    d=2*r+n
    g=(M-2*d)//2
    b=series(At,T(n),A)
    row=[b[i][i]*Q(2)**(E[i]*d) for i in rng]
    def reading(B,s):return tr(mm(T(M-s),B))/Z
    H={}
    B=b
    duration=d
    for order in (1,2,4,8):
        H[order]=reading(B,duration)
        assert H[order]>=sum(p*x**order for p,x in zip(prob,row))
        B=series(B,T(1),B)
        duration=2*duration+1
    data=defaultdict(Q)
    for i,j,ip,jp in product(rng,repeat=4):
        scale=Q(2)**(-g*E[i]-g*E[ip]-n*E[j]-n*E[jp])/Z
        data[E[j]-E[i],E[ip]-E[i],E[jp]-E[i]]+=scale*A[j][i]*A[j][ip]*A[jp][ip]*A[jp][i]
    for a,h,c in ((0,0,0),(2,-2,4),(0,2,1),(1,-3,2)):
        direct=tr(series(T(g-a-h-c),At,T(n+c),A,T(g+h),At,T(n+a),A))/Z
        assert direct==sum(v*Q(2)**(-a*x-h*y-c*z) for (x,y,z),v in data.items())
    m=defaultdict(Q)
    for i,j in product(rng,repeat=2):
        m[E[j]-E[i]]+=A[j][i]**2*Q(2)**(-(M-d)*E[i]-n*E[j])/Z
    assert sum(m.values())==H[1]
    assert sum(m[w] for w in m if w>0 and w not in E)>0
    detected=[]
    diagonal=Q(0)
    upper_sqrt_sum=Q(0)
    for w in m:
        Gr=Q(0)
        for i,ip in product(rng,repeat=2):
            if E[i]!=E[ip]:continue
            v=sum(A[j][i]*A[j][ip]*Q(2)**(d*E[i]-n*E[j]) for j in rng if E[j]==E[i]+w)
            Gr+=prob[i]*v*v
            if i==ip and w==4:diagonal+=prob[i]*v*v
        assert Gr==data[w,0,w]
        if w>0 and m[w]**2>q*Gr:
            assert w in E
            detected.append(w)
        upper_sqrt_sum+=Q(isqrt(Gr.numerator*Gr.denominator*10**80)+1,Gr.denominator*10**40)
    assert diagonal<data[4,0,4]
    assert sorted(detected)==[1,2,3,5]
    R3=tr(T(M//3))**3/Z
    assert upper_sqrt_sum**4<=H[4]*R3
    assert (m[4]**4)<=q**2*H[4]*R3
    print('Exact: 4 gap transforms, all transition weights, multiplicity and 4 diagonal moments OK')
    print('Detected absolute levels',sorted(detected),'in log(2) units. Thermal frequency 4 rejected.')
    print('Dropping coincident-source cross terms undercounts the fourth-order atom at 4.')
    assert sum(i*i for i in (6,5,1))==sum(i*i for i in (7,3,2))==62
    print('Two simple-top distributions: same purity, different energy ratios.')

test()
