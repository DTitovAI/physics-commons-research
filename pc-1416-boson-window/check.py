"""Small algebra and propagation checks. Run with python3 -I -B check.py."""
import math
import cmath
from collections import defaultdict
from itertools import product

def step(t):
    if t<=0:return 0.,0.
    if t>=1:return 1.,0.
    return t**3*(10+t*(-15+6*t)),30*t**2*(1-t)**2

def packet(L,k,shift):
    b=math.ceil(math.sqrt(L))
    def window(x):
        a,da=step((x-shift)/b)
        c,dc=step((L-1-x+shift)/b)
        return a*c,(da*c-a*dc)/b
    v=-2*math.sin(k)
    E=2*math.cos(k)
    l=math.floor(shift)
    n=err=dist=0.
    for x in range(l-2,l+L+3):
        w,wd=window(x)
        xm=window(x-1)[0]
        xp=window(x+1)[0]
        # All terms with the carrier exp(i*k*x-i*E*t) removed.
        res=E*w-1j*v*wd-cmath.exp(-1j*k)*xm-cmath.exp(1j*k)*xp
        err+=abs(res)**2/L
        n+=w*w/L
        dist+=(w-(0<=x-shift<=L-1))**2/L
    assert 1-(2*b+4)/L<n<=1+1e-10
    assert math.sqrt(err)*L**1.25<=10
    assert math.sqrt(dist)*L**.25<=2
    return math.sqrt(err)*L**1.25,math.sqrt(dist)*L**.25

def propagation():
    for L in (64,256,1024,4096):
        for d in (4,2):
            samples=[packet(L,-math.pi/d,s) for s in (0.,.11,324.5,2*L+.987)]
            r,a=map(max,zip(*samples))
            print('L=%d k=-pi/%d scaled residual %.5f, scaled edge distance %.5f'%(L,d,r,a))

def configurations(n,L):
    return [x for x in product(range(n+1),repeat=L) if sum(x)==n]

def norm(x):
    return math.sqrt(sum(abs(t)**2 for t in x.values()))

def minus(x,y):
    return {a:x.get(a,0)-y.get(a,0) for a in set(x)|set(y)}

def hop(c,i,j):
    out=list(c)
    out[i]-=1
    out[j]+=1
    return tuple(out),math.sqrt(c[i]*(1+c[j]))

def H(psi,edges,cap=3):
    out=defaultdict(complex)
    U=2+math.sqrt(2)
    for c,a in psi.items():
        out[c]+=a*U*sum(t*(t-1)//2 for t in c)
        for x,y in edges:
            for i,j in ((x,y),(y,x)):
                if c[i] and c[j]<cap:
                    u,b=hop(c,i,j)
                    out[u]+=a*b
    return out

def projection():
    # Two bosons on sites 0..3 and one on 4..7. The extra edge joins 3 and 4.
    interior=[(j,j+1) for j in (0,1,2,4,5,6)]
    full=interior+[(3,4)]
    def mask(c):
        left=min(3-i for i in range(4) if c[i])
        right=min(i-4 for i in range(4,8) if c[i])
        return min(left/2,1)*min(right/2,1)
    def M(psi):
        return {c:mask(c)*a for c,a in psi.items() if a}
    states=[x+y for x in configurations(2,4) for y in configurations(1,4)]
    psi={c:complex((5*j+3)%19,(3*j+1)%11) for j,c in enumerate(states)}
    chi=M(psi)
    assert norm(minus(H(chi,interior),H(chi,full)))<1e-12
    assert norm(minus(H(chi,full,2),H(chi,full)))<1e-12
    residual=minus(H(chi,full),M(H(psi,interior)))
    direct=defaultdict(complex)
    for c in states:
        assert max(c)<=2 and sum(t*t for t in c)<=5
        assert sum(t*(t-1) for t in c)<=2
        for x,y in interior:
            for i,j in ((x,y),(y,x)):
                if c[i]:
                    u,b=hop(c,i,j)
                    direct[u]+=psi[c]*b*(mask(c)-mask(u))
    d=norm(minus(residual,direct))
    assert d<1e-10 and norm(direct)>1
    # A countercheck at the cut. With the mask removed a transition to three is possible.
    z=(0,0,0,2,1,0,0,0)
    triple=(0,0,0,3,0,0,0,0)
    assert abs(H({z:1},full)[triple]-math.sqrt(3))<1e-12
    assert H(M({z:1}),full)[triple]==0
    print(len(states),'block configurations, masked hopping and commutator checked')
    print('unmasked transition to a triple has amplitude sqrt(3)')

def lindblad():
    # In the highest number sector loss has no recycling term. Propagate
    # its non-Hermitian vector and three loss counters by direct RK4.
    states=configurations(3,3)
    ids={c:i for i,c in enumerate(states)}
    start=(2,1,0)
    edges=[(0,1),(1,2)]
    matrix=[[(ids[y],w) for y,w in H({x:1},edges).items()] for x in states]
    def evolve(rate):
        def rhs(a):
            da=[0j]*len(a)
            for j,c in enumerate(states):
                for k,w in matrix[j]:da[k]+=-1j*a[j]*w
                loss=(rate*sum(c),0.03*sum(t*(t-1) for t in c),
                      0.6*sum(t*(t-1)*(t-2) for t in c))
                da[j]-=sum(loss)*a[j]/2
                for i,t in enumerate(loss):da[len(states)+i]+=t*abs(a[j])**2
            return da
        def add(a,b,w):
            return [v+w*x for v,x in zip(a,b)]
        a=[0j]*(len(states)+3)
        a[ids[start]]=1
        steps=400
        dt=1/steps
        for stepno in range(steps):
            u=rhs(a)
            v=rhs(add(a,u,dt/2))
            w=rhs(add(a,v,dt/2))
            y=rhs(add(a,w,dt))
            a=[z+dt*(b+2*c+2*d+e)/6 for z,b,c,d,e in zip(a,u,v,w,y)]
        surv=sum(abs(z)**2 for z in a[:-3])
        assert abs(surv+sum(a[-3:])-1)<1e-7
        assert a[-1].real>.001 and a[-2].real>.001
        return a[:-3],surv
    v,s=evolve(0)
    w,t=evolve(.15)
    assert max(abs(a*math.exp(-3*.15/2)-b) for a,b in zip(v,w))<1e-7
    assert abs(t/s-math.exp(-3*.15))<1e-7
    print('three-site top sector, one-body survival factor %.7f, predicted %.7f'%(t/s,math.exp(-.45)))

if __name__=='__main__':
    propagation()
    projection()
    lindblad()
