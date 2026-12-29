"""Outward integer enclosure of the entire continuum of Schmidt biases and layers."""
from math import isqrt
from fractions import Fraction as F
import sys
if not __debug__: raise RuntimeError('run with assertions')
# (detector efficiency, left and right endpoints in hundredths)
cases = [(F(33,50),[(0,57),(26,60),(44,65),(65,70),(69,71),(72,73)]),
         (F(2,3),[(0,53),(40,60),(55,65),(69,70)])]
SCALE=10**8
def ceildiv(a,b): return -((-a)//b)
def root(n,d):
    assert n>=0 and d>0
    return isqrt(n//d)+1

def mass_grid(Q=2000):
    assert Q%100==0
    B=SCALE
    L=F(11,7)
    S=Q*Q
    C=[]
    for eta,bands in cases:
        delta=1/eta-1
        for a,b in bands:
            f=F(a,100); k=F(b,100)
            cap=(B*delta/(L-1))**2/(1-f*f)
            p=F(min(B,isqrt(cap.numerator//cap.denominator)),B)
            assert 0<=p<=1 and (p*(L-1))**2*(1-f**2)<=delta**2
            C.append((eta,delta,a*Q//100,b*Q//100,p))
    ends=set(t for _,_,a,b,_ in C for t in (a,b))
    results=[[[F(2),0],[F(2),0]] for _ in C]
    for i in range(Q):
        # c in [i/Q,(i+1)/Q]. R upper bound on each layer.
        # k=t varies in [(j-1)/Q,j/Q]. No rounding to nearest.
        prefix={0:0}
        total=0
        for j in range(1,max(ends)+1):
            # For t<=1/3 use v=1/3 and square the inequality (3-c)^2 >= 6-2c^2.
            if 3*j<=Q:
                total+=B
            else:
                # any v=V/B in [0,4/7] works
                V=max(0,min(4*B//7,B*(S-i*j-2*j*j)//(S+i*j)))
                N=(S-i*i)*j*j
                D=S*(S-j*j)
                R=ceildiv(V*(i+1),Q)+root((B-V)**2*D+(B+V)**2*N,D)
                if 2*j*j>S:
                    R=max(R,root(B*B*N,D),ceildiv(ceildiv((i+1)*B,Q)+root(B*B*(D+N),D),2))
                total+=max(B,R)
            if j in ends:prefix[j]=total
        for idx,(eta,d,a,b,p) in enumerate(C):
            # Tail T(c,K) is nonincreasing in c
            tail=(F(S-i*b,S) if i>=b else F(root(B*B*(S-i*i)*(S-b*b),S*S),B))
            excess=F(a,Q)+F(prefix[b]-prefix[a],Q*B)+tail-1
            assert excess>=0
            margins=[d*(1-F((i+1)*b,S))-p*excess-(1-p)*(1-F(2*i*i,3*S)),
                     d*d-p*(L-1)*excess]
            for l,m in enumerate(margins):
                if m<results[idx][l][0]:results[idx][l]=[m,i]
    print('Schmidt cells',Q,'threshold width 1/'+str(Q),'upward scale',B)
    for (eta,d,a,b,p),row in zip(C,results):
        print(eta,'[',F(a,Q),F(b,Q),'] mix',p,'lower bounds in millionths / cell',[(int(m*10**6//1),i) for m,i in row])
    assert all(m>0 for pair in results for m,i in pair)
    print('PASS: all single and total budgets strictly within the target')
if __name__=='__main__': mass_grid(int(sys.argv[1]) if len(sys.argv)>1 else 2000)
