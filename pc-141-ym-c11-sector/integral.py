"""Certified sign of the reference integral. Python 3.9+ standard library, assertions on."""
from fractions import Fraction as Q
from math import factorial, lcm
from functools import lru_cache
S=10**26
K=26
nodes=(0,11,43,95,165,250,345,448,552,655,750,835,905,957,989,1000)

def rule():
    m=len(nodes)
    assert m==16 and all(nodes[i]+nodes[-1-i]==1000 for i in range(m))
    w=[]
    for i in nodes:
        p=[1]
        d=1
        for j in nodes:
            if i==j: continue
            p=[a-b*j for a,b in zip([0]+p,p+[0])]
            d*=i-j
        w.append(sum(Q(c*1000**k,d*(k+1)) for k,c in enumerate(p)))
    assert min(w)>0
    for k in range(m):
        assert sum(z*Q(i,1000)**k for z,i in zip(w,nodes))==Q(1,k+1)
    den=lcm(*(z.denominator for z in w))
    table={}
    for j in range(K):
        for i,z in zip(nodes,w):
            idx=1000*j+i
            table[idx]=table.get(idx,0)+int(den*z)
    assert sum(table.values())==K*den
    return table,K*den

def pi():
    def atan_inv(q):
        s=sum(Q((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(32))
        return s,s+Q(1,65*q**65)
    a,b=atan_inv(5)
    c,d=atan_inv(239)
    return (16*a-4*d)*S//1,-(-(16*b-4*c)*S//1)

ONE=(S,S)
def mul(x,y):
    a,b=x
    c,d=y
    p=(a*c,a*d,b*c,b*d)
    return min(p)//S,-(-max(p)//S)
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def add(x,y):return x[0]+y[0],x[1]+y[1]
def rat(x,a,b=1):
    assert a>=0 and b>0
    return x[0]*a//b,-((-x[1]*a)//b)

def horner(z,cosine):
    # Evaluate cos(sqrt(z)) or exp(-z) with outward rounding.
    assert 0<=z[0]<=z[1]
    a,b=z
    lo=hi=S
    for j in range(26,0,-1):
        den=(2*j*(2*j-1) if cosine else j)*S
        lo,hi=S+(-max(a*hi,b*hi)//den),S-min(a*lo,b*lo)//den
    return lo-1,hi+1

@lru_cache(maxsize=None)
def cos_sq_arg(z):
    return horner(z,True)

def exp_minus(z):
    y=rat(z,1,64)
    assert y[0]>=0 and y[1]<=S
    e=horner(y,False)
    for j in range(6):e=mul(e,e)
    return e

def check():
    if not __debug__: raise RuntimeError("run with assertions enabled")
    assert Q(22,7)**54*S < factorial(54)
    assert S < factorial(27)
    p=pi()
    assert p[1]-p[0]<=2 and p[1]*7<22*S
    weights,den=rule()
    L=U=0
    N=K*1000
    for i,wi in weights.items():
        if not i:continue
        r=rat(p,i,N)
        rr=mul(r,r)
        cr=cos_sq_arg(rr)
        tss=rat(sub(ONE,mul(cr,cr)),i,N)
        for j,wj in weights.items():
            if j==N:continue
            s=rat(p,i*j,3*N*N)
            ss=mul(s,s)
            cs=cos_sq_arg(ss)
            x=sub(rat(add(mul(cs,cr),mul(cs,cs)),2),ONE)
            c3=mul(cs,sub(rat(mul(cs,cs),4),rat(ONE,3)))
            d=sub(c3,cr)
            z=add(sub(rat(ONE,6),rat(x,2)),rat(add(rr,rat(ss,3)),2*828,1000))
            f=mul(mul(tss,mul(d,d)),mul(exp_minus(z),sub(rat(x,1,3),rat(ONE,685,1000))))
            L+=wi*wj*f[0]
            U+=wi*wj*f[1]
    lo=Q(L,S*den**2)
    hi=Q(U,S*den**2)
    error=200*Q(4,K)**16
    print("One-axis nodes",len(weights),"degree 15, positive, symmetric")
    print("Quadrature enclosure, units of 1e-12",lo*10**12//1,-(-hi*10**12//1))
    print("Tensor error, units of 1e-12, at most",-(-error*10**12//1))
    assert hi+error < Q(-6,10**9)
    print("Integral < -6/10^9. Upper endpoint 685/1000 certified.")
if __name__=='__main__':check()
