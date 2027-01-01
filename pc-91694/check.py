"""Rational validation of the special cases and mixed-channel brackets. Python 3.9+."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt

def dot(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))

def row(n,q):
    t=[0]*(n+1)
    t[0]=comb(n-1,q)*(q-1)
    t[1]=-n*comb(n-2,q-1)
    t[n]=-comb(n-2,q-2)
    t[q]=comb(n,q)
    return t

def elementary(n):
    L=4*(n-1) if n%2 else 2*n*(n-2)
    X=[1,-1]+[0]*(n-2)+[-1 if n%2 else 1]
    residues=[]
    for q in range(2,n):
        r=(comb(n-2,q-2)*L-dot(row(n,q),X)+L)%(2*L)-L
        assert abs(r)<=comb(n,q)
        residues.append(r)
    if n<14:
        print("n =",n,"residues",residues)
    if n%4==0:
        a,b,D=row(n,2),row(n,n-2),row(n,n-1)
        g=a[::-1]
        assert g==[x-(n-2)*y for x,y in zip(b,D)]
        w=[abs(x+y) for x,y in zip(a,g)]
        assert sum(w)==2*L
        for j in range(n+1):
            assert max(abs(D[j]),abs(a[j]-g[j]-(n-2)*D[j]))<=w[j]

for n in range(5,151):
    if n%4!=2:
        elementary(n)
    elif n>=14:
        assert comb(n,3)>=2*(n-1)**2
print("Residues and weight comparisons through n=150 OK")
one=[F(v,15) for v in [-9,-15,15,-15,-9,1,15]]
assert [dot(one,row(6,q)) for q in range(2,6)]==[32,0,0,0]

def atan_sum(d,h):
    return sum(F((-1)**i,d**(2*i+1)*(2*i+1)) for i in range(h))

# Machin's identity and alternating sums bound pi.
P=F(314159265358979323846264,10**23)
err=F(1,10**23)
assert P < 16*atan_sum(5,20)-4*atan_sum(239,7)
assert 16*atan_sum(5,21)-4*atan_sum(239,6) < P+err

def trig(x):
    # Output safe bounds on f(x)=1-cos(pi*x) and an approximate derivative.
    assert abs(x)<=F(1,4)
    z=x*P
    a=sum((-1)**(i+1)*z**(2*i)/factorial(2*i) for i in range(1,13))
    g=P*sum((-1)**i*z**(2*i+1)/factorial(2*i+1) for i in range(12))
    # |z| < 1. Taylor remainders and the error from rounding pi.
    return a-2*err,a+2*err,g

def inverse(A):
    k=len(A)
    L=[[F(x) for x in a]+[F(i==j) for j in range(k)] for i,a in enumerate(A)]
    for i in range(k):
        pivot=L[i][i]
        assert pivot>0
        L[i]=[x/pivot for x in L[i]]
        for j in range(k):
            if j!=i:
                L[j]=[x-L[j][i]*v for x,v in zip(L[j],L[i])]
    return [v[k:] for v in L]

def point(n,qs,k,t):
    # Angles in units of pi. Fill unconstrained coordinates by nearest residue.
    x=[t[0],t[1]]+[F(0)]*(n-2)+[t[2]]
    for q in range(2,n):
        rhs=comb(n-2,q-2)
        shift=dot(row(n,q),x)
        rem=(rhs-shift+1)%2-1 if q not in qs else k[qs.index(q)]-shift
        x[q]=F(rem,comb(n,q))
        assert (dot(row(n,q),x)-rhs)%2==0
    return x

# For each n the first 6 integers give the 0,1,n angles in two branches,
# the seventh gives the mixture fraction, all scaled by 10^14.
# The remaining integers give the dual weights before normalization.
data={
6: [-1322246970035, -2864074752295, 3193922583165, 5102898369449, -2513158705407, 476557372806, 75309381431141, 5413506431222, 13678760203441, 36521075147799, 17500539662964, 14811200124906, 7547414288124, 4527504141544],
10: [-120913008623, -837226270813, 850757041473, 2095974064100, -381806706165, -67024918687, 86085099746059, 4749422976542, 24676496090635, 33040534452699, 20589093008983, 5476380089800, 11468073381342],
14: [-43891666234, -399023254228, 404572912648, 978145675933, -163869170247, 22133673511, 85531559316907, 4661654445922, 26204957370377, 31525853938595, 18788891031793, 6361626172531, 12457017040782],
}

def cert(n,seed):
    qs=[2,3,4,5] if n==6 else [2,n-2,n-1]
    ks=[(1,0,0,0),(1,2,2,0)] if n==6 else [(1,0,0),(1,2,0)]
    J=[0,1]+qs+[n]
    w=[F(x,sum(seed[7:])) for x in seed[7:]]
    assert min(w)>0 and sum(w)==1 and len(w)==len(J)
    t=[F(x,10**14) for x in seed[:7]]
    p=t[6]
    assert 0<p<1
    candidates={k:point(n,qs,k,t[i*3:i*3+3]) for i,k in enumerate(ks)}
    a,c=candidates.values()
    U=max(p*trig(x)[1]+(1-p)*trig(y)[1] for x,y in zip(a,c))
    assert 8*U<min(w) and P**2/2-(P+err)**4/384>F(23,5)
    C=[[row(n,q)[i] for i in J] for q in qs]
    G=[[sum(x*y/r for x,y,r in zip(u,v,w)) for u in C] for v in C]
    A=inverse(G)
    ranges=[]
    for i,q in enumerate(qs):
        b=isqrt(int(U*G[i][i]/2))
        parity=comb(n-2,q-2)%2
        ranges.append([z for z in range(-b,b+1) if z%2==parity and (i or z>0)])
    # Conjugation allows k_2>0. Cauchy-Schwarz accounts for larger lifts.
    lower=U
    tested=0
    tight=set()
    for k in product(*ranges):
        tested+=1
        min_sq=dot(k,[dot(r,k) for r in A])
        if F(23,5)*min_sq>=U:
            continue
        assert k in candidates,(k,float(F(23,5)*min_sq),float(U))
        tight.add(k)
        x=candidates[k]
        f=sum(w[j]*trig(x[h])[0] for j,h in enumerate(J))
        grad=[r*trig(x[h])[2] for h,r in zip(J,w)]
        # Tangent after eliminating pivot coordinates q in qs.
        proj=[grad[j+2]/comb(n,q) for j,q in enumerate(qs)]
        residual=[g-dot(proj,[v[j] for v in C]) for j,g in enumerate(grad)]
        # Norm of coordinate change <=1 in the quarter cube.
        # The total l1 error in the original gradient is < 10*err.
        lower=min(lower,f-sum(map(abs,residual))-10*err)
    assert tight==set(ks) and 0<lower<=U<1
    e=lambda v: 2*v*(2-v)
    lo,hi=e(lower),e(U)
    assert hi-lo<F(1,10**11)
    scale=10**12
    left,right=int(lo*scale),-((-hi*scale)//1)
    print("n =",n,"lifts tested",tested,"tangents",len(tight),
          "e_n in [%d, %d] * 10^(-12)"%(left,right))
    if n==6:
        assert U<trig(F(1,32))[0]

for n,seed in data.items():
    cert(n,seed)
