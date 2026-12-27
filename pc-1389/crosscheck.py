"""Independent matrix checks. Requires Python 3.9+ with assertions."""
from fractions import Fraction as Q
from math import sin, cos, sinh, cosh, exp, sqrt, log, pi, ceil
assert __debug__

def mul(a,b):
    r,s,t,v = a
    w,x,y,z = b
    return (r*w+s*y,r*x+s*z,t*w+v*y,t*x+v*z)

# Exact Taylor coefficients at three successive switch times.
I = (1,0,0,1)
O = (0,0,0,0)
def jets(A,B):
    return tuple(tuple(sum(t) for t in zip(*(mul(A[i],B[n-i]) for i in range(n+1)))) for n in range(3))
def jet(v,m,L,a,U):
    d=a*a-U*U
    return (L,tuple(m*t for t in mul(L,(a,v,-v,-a))),tuple(d*m*m*t/2 for t in L))

def shift(a,U,r):
    d=a*a-U*U
    if d*r*r>=1:return 0
    # Points on C^2 - d S^2 = 1, including oscillatory arcs after a quarter turn.
    C=(1+d*r*r)/(1-d*r*r)
    S=2*r/(1-d*r*r)
    c=1+2*a*a*S*S
    def mid(v):return (C+a*S,v*S,-v*S,C-a*S)
    m1,m2,m3=-1/(2*U),-c/U,-1/(2*U)
    A=jet(-U,m1,I,a,U)
    A=jets(jet(U,m2-m1,mid(U),a,U),A)
    A=jets(jet(-U,m3-m2,mid(-U),a,U),A)
    A=jets(jet(U,-m3,I,a,U),A)
    t,b,n,z=A[0]
    inv=(z,-b,-n,t)
    assert mul(inv,A[0])==I and A[1]==O
    T,B,N,Z=mul(inv,A[2])
    h,k=-C/(2*U*S*a),-1/(2*a)
    assert T+Z==0 and h*(T-Z)+k*(B+N)==(4*c-2)/(2*U)>0
    return 1
count=sum(shift(Q(a),Q(u),r) for a in (1,2,3) for u in (1,2,3,4) for r in (Q(1,30),Q(1,5),Q(1,2),Q(1),Q(3)))
print('Exact switch-shift second derivatives:',count)

# Full two-qubit evolution, with bare phase and an integrated heat coordinate.
# In sender-first basis 00,01,10,11, the two jumps only flip the last bit.
def generator(v,u,p,k,eps):
    out=[0j]*17
    for i in range(4):
        for j in range(4):
            r=4*i+j
            val=v[r]
            out[r]-=1j*eps*((i//2+i%2)-(j//2+j%2))*val
            if i in (1,2): out[r]-=1j*u*v[4*(3-i)+j]
            if j in (1,2): out[r]+=1j*u*v[4*i+3-j]
            for src,rate in [(0,k*p),(1,k*(1-p))]:
                left,right=i%2==src,j%2==src
                out[r]-=rate*(left+right)*val/2
                if left and right:out[4*(i^1)+(j^1)]+=rate*val
                if i==j and left:out[16]+=rate*eps*(1-2*src)*val
    return out
def direct(i,j,w,p,k,eps):
    v=[0j]*17
    v[8*i+2*j]=1
    for u,t in w:
        steps=max(1,ceil(t*(2*abs(u)+2*k+2*eps)*2))
        for _ in range(steps):
            term=v
            for n in range(1,17):
                term=[y*(t/steps/n) for y in generator(term,u,p,k,eps)]
                v=[x+y for x,y in zip(v,term)]
    return v
def transfer(w,p,k,eps):
    V=direct(0,0,w,p,k,eps)
    W=direct(1,1,w,p,k,eps)
    L=direct(1,0,w,p,k,eps)
    F=(V[0]+V[10]+W[5]+W[15]+2*(L[4]+L[14])).real/4
    r=[(x+y)/2 for x,y in zip(V,W)]
    q=r[16].real
    mid=(r[5]+r[10]).real/2
    gap=sqrt(((r[5]-r[10]).real/2)**2+abs(r[6])**2)
    spectrum=[r[0].real,mid+gap,mid-gap,r[15].real]
    assert min(spectrum)>-1e-12 and abs(sum(spectrum)-1)<1e-11
    ent=-sum(z*log(z) for z in spectrum if z>0)-log(2)
    return F,q,ent-q*log((1-p)/p)/eps
def reduced(w,p,k,eps):
    a=k/4
    M=I
    T=sum(t for u,t in w)
    for u,t in w:
        d=a*a-u*u
        f=sqrt(abs(d))
        if d==0:C,S=1,t
        elif d>0:C,S=cosh(t*f),sinh(t*f)/f
        else:C,S=cos(t*f),sin(t*f)/f
        M=mul((C+a*S,u*S,-u*S,C-a*S),M)
    A,C,N,Z=(v*exp(-a*T) for v in M)
    R=-(1-2*p)*N+2*p*exp(-2*a*T)*C
    F=(1+N*N-2*sin(eps*T)*R)/4
    m=(.5-p)*(A*A+N*N)-p*(C*C+Z*Z)
    s=sqrt(m*m+4*p*(.5-p)*exp(-k*T))
    h=lambda x:-x*log(x)-(1-x)*log(1-x)
    q=eps*(m+2*p-.5)
    cost=h(p+(m+s)/2)+h(p+(m-s)/2)-log(2)-q*log((1-p)/p)/eps
    wrong=(1+N*N+2*sin(eps*T)*N)/4
    return F,q,cost,wrong
x,z=.009817139,.4864644494
protocols=[
    ([(-1,x),(0,1-x-z),(1,z)],.25,4,1.5*pi),
    ([(1,.4),(0,.15),(-1,.2)],.1,4,2),
    ([(.4,.3),(-.8,.11),(.1,.26),(0,.14)],.45,4,1.2),
    ([(2,.2),(-2,.45),(2,1.)],.3,1,2.7),
    ([(-.2,.13),(.4,.47),(-1,.81),(.1,.4),(1,.05)],.18,1.6,3),
    ([(0,1)],.22,2,2),
    ([(2,pi/sqrt(3)),(0,.2),(-2,.4)],.25,4,1)
]
diff=[]
for row in protocols:
    y=transfer(*row)
    a=reduced(*row)
    diff.append(abs(y[0]-a[3]))
    assert max(abs(a[i]-y[i]) for i in range(3))<2e-11
    if row is protocols[0]:
        assert abs(y[0]-.35)<1.e-8 and abs(y[2]-.308135217)<1.e-8
assert max(diff)>.03
print('Full lab-frame tests of fidelity, heat and entropy production:',len(diff),'within 2e-11')
print('Replacing the coherence by the population amplitude fails by more than 0.03 in fidelity.')
