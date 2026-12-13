"""Exact arithmetic checks for the examples and information arguments."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from functools import lru_cache

assert __debug__

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def mul(c,x):
    return tuple(c*v for v in x)

def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

def project(x,v):
    return add(v,mul(-F(dot(x,v),dot(x,x)),x)) if dot(x,x) else v

m=(1,1,-1)
e=(1,1,2)
zero=(F(0),)*3

def conv(N,J,c,w,carrier):
    # Coefficients are real at time zero. A negative imaginary forcing
    # coefficient times two gives the sine amplitude.
    modes={}
    def wave(x,v):
        assert dot(x,v)==0
        for s in (1,-1):
            assert mul(s,x) not in modes
            modes[mul(s,x)]=mul(F(1,2),v)
    if carrier:wave((0,0,N),(0,1,0))
    for j,a,b in zip(J,c,w):
        wave((1,0,N*j),(0,a,0))
        wave((0,1,-N*j-1),(b,0,0))
        assert dot((1,0,N*j),(1,0,N*j))+dot((0,1,-N*j-1),(0,1,-N*j-1))-dot(m,m)==2*N*j*(N*j+1)
    out=defaultdict(lambda:zero)
    for (k,a),(l,b) in product(modes.items(),repeat=2):
        p=add(k,l)
        assert dot(a,l)==dot(a,p)
        out[p]=add(out[p],mul(2*dot(a,l),b))
    result={p:project(p,v) for p,v in out.items() if dot(p,p)<=9}
    assert result[m]==mul(dot(c,w)/6,e)
    assert result[mul(-1,m)]==mul(-1,result[m])
    assert all(v==zero or p in (m,mul(-1,m)) for p,v in result.items())

cnt=0
for N in (8,16,23,128,257,10**6+3):
    for start in (2,4,25):
        for carrier in (True,False):
            for i in range(3):
                conv(N,range(start,start+3),[F(j-i,j+3) for j in range(3)],
                     [F((-1)**(i+j),j+1) for j in range(3)],carrier)
                cnt+=1
print('Exact two-family convolutions with heat-rate check:',cnt)

def test_oracle(d,rows):
    # Rational Gram-Schmidt, non-coordinate readings, including a redundant constraint.
    ort=[]
    for a in rows:
        v=a
        for b in ort:v=add(v,mul(-F(dot(v,b),dot(b,b)),b))
        if any(v):ort.append(v)
    @lru_cache(maxsize=None)
    def Q(x):
        y=(0,)*d
        for a in ort:y=add(y,mul(F(dot(a,x),dot(a,a)),a))
        return y
    @lru_cache(maxsize=None)
    def P(x):return add(x,mul(-1,Q(x)))
    E=[tuple(F(i==j) for i in range(d)) for j in range(d)]
    weights=tuple(F(d*d,(d+i)**2) for i in range(d))
    for x in E:
        assert P(P(x))==P(x) and Q(Q(x))==Q(x)
        assert all(not dot(y,P(x)) for y in rows)
    for x,y in product(E,repeat=2):
        assert dot(P(x),P(y))+dot(Q(x),Q(y))==dot(x,y)
        assert dot(P(x),Q(y))==0
    count=0
    avg=[F(0),F(0)]
    var=[F(0),F(0)]
    mixed=F(0)
    pc=[P(x) for x in E]
    qv=[Q(v) for v in E]
    for i,j,s,t,r in product(range(d),range(d),(-1,1),(-1,1),(-1,1)):
        # c=s e_i, v=t e_j. Conditional average of r*c_i*w_i tests (18).
        count+=1
        zi=t*qv[j][i]+r*s*pc[i][i]
        u=weights[i]*s*zi
        z=weights[i]*s*t*int(i==j)
        mixed+=r*u
        for l,f in enumerate((z,u)):
            avg[l]+=f
            var[l]+=f*f
    assert avg==[0,0]
    assert var[0]/count==sum(t*t for t in weights)/(d*d)
    assert var[1]/count>=F(9,16)*min(weights)**2
    assert mixed/count==sum(weights[i]*pc[i][i] for i in range(d))/d
    assert mixed/count>=F(3,4)*min(weights)
    return count
count=0
for d in [4,8,12,24,48]:
    rows=[tuple((j+1)**i for j in range(d)) for i in range(d//4)]
    count+=test_oracle(d,rows+[rows[0]])
print('Signed reference histories, matched covariance and variance inequalities:',count)

def f(n,k):
    return max(F(0),1-F(abs(k),n))
checks=0
for j in range(81):
    l=j+1
    def kernel(k):return 2*f(2*l,k)-f(l,k)
    # Constants through degree j and the first nontrivial transition.
    assert kernel(j+2)==1-F(1,l)
    for m0 in range(j+1):
        assert kernel(m0)==kernel(-m0)==1
        checks+=1
    # Fourier representation of (2 i sin theta)^p.
    coeff={0:1}
    for p in range(j+1):
        assert sum(v*kernel(k) for k,v in coeff.items())==int(p==0)
        new=defaultdict(int)
        for k,v in coeff.items():
            new[k+1]+=v
            new[k-1]-=v
        coeff=new
print('Exact moment-matching identities for degree budgets 0 through 80:',checks)
t=F(1,128)
assert (2*t+t*t/4)/(1-2*t)==F(1025,64512)<F(1,60)
assert (1-28*t)/3>F(1,4) and (1-12*t)*F(3,20)>F(1,8)
assert 24**2>16**2*2
print('Shrinking-time comparison constants passed.')
