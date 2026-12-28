"""Floating stress tests of actual Jones stacks, independent of the interval argument."""
import cmath,math,random
def mat(t,theta,z):
    c=cmath.cos(z*t);s=1j*cmath.sin(z*t)
    w=cmath.exp(2j*theta)
    return c,w*s,w.conjugate()*s,c
def mv(M,v):
    a,b,c,d=M; x,y=v
    return a*x+b*y,c*x+d*y
def prod(M,N):
    u,v=mv(M,N[::2]); x,y=mv(M,N[1::2])
    return u,x,v,y
def norm(v):return math.hypot(*(abs(t) for t in v))
def angle(v,theta):
    x,y=v; w=cmath.exp(2j*theta)
    return math.atan2(abs(x+w*y),abs(x-w*y))
def stress(stack,z):
    v=(1,0)
    loss=V=0
    for t,theta in stack:
        lo=angle(v,theta)
        out=mv(mat(t,theta,z),v)
        hi=angle(out,theta)
        assert lo>=hi-2e-12
        n=norm(out)
        v=tuple(x/n for x in out)
        delta=(lo-hi)*abs(z)/z.imag
        cost=t*z.imag-math.log(n)
        assert delta**2<=6*cost+4e-12
        V+=delta;loss+=cost
    assert V*V<=6*len(stack)*loss+1e-7
    if z.real==0:assert abs(v[0])>=.5-1e-10
random.seed(3373)
for _ in range(40):
    stack=[]
    for j in range(256):
        theta=random.uniform(0,math.pi) if j%2==0 else theta+math.pi/2+1e-9
        stack.append((10**random.uniform(-10,0),theta))
    for z in (.3+1j,1j,2j):stress(stack,z)
print('PASS  120 complex or imaginary propagations including near crossed axes')
R=32;delta=.05; K=6
def cluster(perturb):
    U=(1,0,0,1)
    for j in range(R*R):
        for t,b in [((1-delta)/R**2,0),(delta/R**2,math.pi/2)]:
            U=prod(mat(t,b+perturb*math.sin(2*j+b),1j*K),U)
    return U
M=mat(1-2*delta,0,1j*K)
assert max(abs(x-y) for x,y in zip(M,cluster(0)))<1e-8
for U in [cluster(0),cluster(.01)]:
    a,b,c,d=U
    # The SU(1,1) form gives the singular value and both top lines explicitly.
    assert abs(a-d.conjugate())+abs(b-c.conjugate())<1e-8
    sig=abs(a)+abs(b)
    assert sig**(-2)<.5**2/32
    for u in [a.conjugate()*b,a*b]:
        for angle0 in [-math.pi/6,math.pi/6]:
            w=-cmath.exp(2j*angle0)
            assert abs(1+w.conjugate()*u/abs(u))/2>.5
print('PASS  2048 thin plates, commuting and separately perturbed blocks')
# Failure control: perfect local expansion and an exact global undoing.
M=prod(mat(1,math.pi/2,4j),mat(1,0,4j))
assert max(abs(x-y) for x,y in zip(M,[1,0,0,1]))<1e-9
print('PASS  orthogonal-junction control gives identity')
