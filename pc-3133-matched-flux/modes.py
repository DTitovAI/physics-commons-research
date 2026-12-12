"""Exact Fourier check of (1), including all velocity products and pressure projection.
Only fractions are used. Here C = sqrt(2) B has rational Fourier parts.
"""
from fractions import Fraction as F
from math import comb
if not __debug__: raise SystemExit("Enable assertions")
zero=(F(0),F(0))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[1]*b[0]+a[0]*b[1])
def scale(a,c):return (a[0]*c,a[1]*c)
def rot(a,c):return (-a[1]*c,a[0]*c)
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def acc(d,k,a):d[k]=add(d.get(k,zero),a)
def sq(k):return dot(k,k)
def plus(k,l):return (k[0]+l[0],k[1]+l[1])
def real_poly(terms):
    return {**terms,**{-j:(v[0],-v[1]) for j,v in terms.items() if j}}
def work(a,b):return dot(a[0],b[0])+dot(a[1],b[1])
def check(N,C):
    nu=F(1,N*N)
    m=max(map(abs,C))
    assert N>6*m
    B2={}
    psi={}
    for j,c in C.items():
        for l,d in C.items(): acc(B2,j+l,scale(mul(c,d),F(1,2)))
        for sign in [-1,1]: acc(psi,(sign*N+j,sign*N),scale(c,F(1,2*N)))
    u={(j,0):(zero,rot(v,j/(1+nu*j*j))) for j,v in B2.items() if j and v!=zero}
    u.update({k:(rot(w,-k[1]),rot(w,k[0])) for k,w in psi.items() if w!=zero})
    assert all(add(scale(v[0],k[0]),scale(v[1],k[1]))==zero for k,v in u.items())
    for k,v in u.items():
        assert u[(-k[0],-k[1])]==tuple((x,-y) for x,y in v)
    # Two independent formulas: vector convection and scalar vorticity convection.
    vel=[{},{}]
    conv={}
    curl={k:add(rot(v[1],k[0]),rot(v[0],-k[1])) for k,v in u.items()}
    for p,v in u.items():
        for q,w in u.items():
            k=plus(p,q)
            adv=rot(add(scale(v[0],q[0]),scale(v[1],q[1])),1)
            for i in (0,1):acc(vel[i],k,mul(adv,w[i]))
            acc(conv,k,mul(adv,curl[q]))
    assert vel[0][0,0]==vel[1][0,0]==conv[0,0]==zero
    forcing={}
    a=b=lo=hi=flux=F(0)
    for k in (set(vel[0])|set(u))-{(0,0)}:
        n=sq(k)
        v=u.get(k,(zero,zero))
        d=1+nu*n
        z=tuple(z0.get(k,zero) for z0 in vel)
        kdot=add(scale(z[0],k[0]),scale(z[1],k[1]))
        proj=tuple(add(z[i],scale(kdot,F(-k[i],n))) for i in (0,1))
        f=tuple(add(proj[i],scale(v[i],d)) for i in (0,1))
        vort=add(rot(f[1],k[0]),rot(f[0],-k[1]))
        assert vort==add(conv.get(k,zero),scale(curl.get(k,zero),d))
        if f!=(zero,zero):
            assert N*N<=n<=16*N*N and abs(k[1]) in (N,2*N)
            forcing[k]=f
        a+=work(v,f)
        b+=n*work(v,f)
        if n<N*N:
            lo+=d*work(v,v)
            flux-=work(v,proj)
        else: hi+=d*work(v,v)
    assert lo==flux and lo>0 and hi>0 and a==lo+hi
    assert b==sum(sq(k)*(1+nu*sq(k))*work(v,v) for k,v in u.items())
    # If the compensating cross stress were absent the residual would be nonzero.
    assert all(u[k][1]!=zero for k in u if not k[1])
    print('N',N,'degree',m,'velocity modes',len(u),'force modes',len(forcing),
          'low force 0, inverse flux',flux)
    return lo
P=real_poly({0:(F(1),F(0)),1:(F(0),F(-1,4))})
for N in (16,73,257):
    lo=check(N,P)
    assert 4*lo==F(1,2)/(1+F(1,N*N))+F(1,32)/(1+F(4,N*N))
for m in (2,4,9):
    C=real_poly({0:(F(2),F(0)),**{j:(F(1,j+2),F((-1)**j,j+1)) for j in range(1,m+1)}})
    check(11*m+1,C)
# The azimuthal factor E[ct(c-t)^2] = -2 E[c^2 t^2].
cs2=F(1,2)-F(comb(4,2),16)
assert -2*cs2==F(-1,4) and -6*(-2*cs2)==F(3,2)
assert F(1,2)+F(1,32)==F(17,32)
print('Signed coefficient 3/2, l = 17/32. Checks passed.')

# At a point of the switching ramp the three carrier polynomials below
# represent sqrt(2) B_j. Include the entire velocity time derivative.
def switching(N,C,b,db,ddb,orders=(1,2,3),amp=F(1)):
    nu=F(1,N*N)
    B2={}
    for j,c in C.items():
        for l,d in C.items(): acc(B2,j+l,scale(mul(c,d),F(1,2)))
    J={j:scale(w,1/(1+nu*j*j)) for j,w in B2.items() if j and w!=zero}
    u={(j,0):(zero,rot(v,j*b*b)) for j,v in J.items()}
    du={(j,0):(zero,rot(v,2*j*b*db)) for j,v in J.items()}
    for k in u:
        u[k]=tuple(scale(z,amp**2) for z in u[k])
        du[k]=tuple(scale(z,amp**2) for z in du[k])
    for ell,sign in zip(orders,(1,1,-1)):
        if ell==1:
            G={j:scale(c,b) for j,c in C.items()}
            Gt={j:scale(c,db) for j,c in C.items()}
        else:
            G={j:scale(c,sign*b*db) for j,c in J.items()}
            Gt={j:scale(c,sign*(db*db+b*ddb)) for j,c in J.items()}
            G[0]=(F(1),F(0))
            Gt[0]=zero
        for j,c in G.items():
            for ii in (-1,1):
                l=ii*ell*N
                k=(sign*l+j,l)
                assert k not in u
                def velpair(h):
                    a=scale(h,amp*F(1,2*ell*N))
                    return rot(a,-k[1]),rot(a,k[0])
                u[k]=velpair(c)
                du[k]=velpair(Gt[j])
    # Work directly with scalar vorticity to test all frequencies.
    def curl(k,v):return add(rot(v[1],k[0]),rot(v[0],-k[1]))
    residual={}
    for k,v in u.items():
        acc(residual,k,add(curl(k,du[k]),scale(curl(k,v),1+nu*sq(k))))
    for p,v in u.items():
        for q,w in u.items():
            z=rot(add(scale(v[0],q[0]),scale(v[1],q[1])),1)
            acc(residual,plus(p,q),mul(z,curl(q,w)))
    support=[k for k,v in residual.items() if v!=zero]
    bound=16 if orders==(1,3,5) else 10
    assert support and all(N*N<=sq(k)<=(bound*N)**2 and k[1] for k in support)
    if bound==16:assert all(not k[1] or abs(k[1])//N%2==1 for k in u)
    assert any(du[k]!= (zero,zero) for k in du if not k[1])
    # Negative control: omitting both new carriers leaves uncancelled low forcing.
    low={}
    for k,v in u.items():
        if k[1]==0:acc(low,k,add(curl(k,du[k]),scale(curl(k,v),1+nu*sq(k))))
    for p,v in u.items():
        if abs(p[1])!=N:continue
        for q,w in u.items():
            if q[1]==-p[1]:
                acc(low,plus(p,q),mul(rot(add(scale(v[0],q[0]),scale(v[1],q[1])),1),curl(q,w)))
    assert all(low.get(k,zero)==curl(k,v) for k,v in du.items() if not k[1])
    assert any(x!=zero for x in low.values())
    print('ramp degree',max(map(abs,C)),'carrier modes',len(u),'low residual 0, without correction nonzero')
for coeff in (P,real_poly({0:(F(1),F(0)),1:(F(2,3),F(1,4)),3:(F(-1,7),F(1,3))})):
    for value,slope,curvature in [(F(1,3),F(4,5),F(3,2)),(F(3,5),F(-5,7),F(-2))]:
        switching(61,coeff,value,slope,curvature)
        switching(61,coeff,value,slope,curvature,(1,3,5),F(7,3))
print('All time-dependent support checks passed.')

# Conditional reflection and half-period signs. Two arbitrary spatial
# components at three different arguments encode a general sign test.
from itertools import product
count=0
for A,Z in [(2,5),(4,25),(7,101)]:
    mass=F(1,A*A)
    pz=(1-mass)/(Z**4-Z**2)
    p1=mass-Z*Z*pz
    laws=({0:mass-mass*mass,A:mass*mass},{0:mass-pz-p1,1:p1,Z:pz})
    for law in laws:
        assert min(law.values())>=0 and sum(law.values())==mass
        assert [sum(p*y**k for y,p in law.items()) for k in [2,4]]==[mass,F(1)]
    U=[(F(1),F(-2)),(F(-5),F(4)),(F(3),F(7))]
    W=[[(F(3),F(4)),(F(1),F(5)),(F(2),F(-3))],
       [(F(1,2),F(-4)),(F(-2),F(1,3)),(F(7),F(5))]]
    def moment(law,indices):
        m=F(0)
        for y,p in law.items():
            for i,sign in enumerate((1,-1)):
                for phase in (1,-1):
                    t=p/4
                    for j,k in enumerate(indices):
                        t*=sign*y*y*U[j][k]+phase*y*W[i][j][k]
                    m+=t
        return m
    for j in range(1,4):
        for ix in product((0,1),repeat=j):
            assert moment(laws[0],ix)==moment(laws[1],ix)
            count+=1
    assert sum(p*y**8 for y,p in laws[0].items())!=sum(p*y**8 for y,p in laws[1].items())
    def delta(j):
        return sum(p*y**j for y,p in laws[1].items())-sum(p*y**j for y,p in laws[0].items())
    assert delta(8)>0 and delta(6)>0 and delta(4)==0
    for u in (0,1,-5):
        for w0,w1 in ((2,-3),(3,4),(0,0)):
            def fourth(law):
                return sum(p*(s*y*y*u+t*y*w)**4/4 for s,w in ((1,w0),(-1,w1))
                           for t in (1,-1) for y,p in law.items())
            gap=fourth(laws[1])-fourth(laws[0])
            assert gap==delta(8)*u**4+3*delta(6)*u*u*(w0*w0+w1*w1)
            assert (gap>0)==(u!=0)
print('Matched sign-averaged tensors:',count,'components through order 3. Eighth powers differ.')
print('27 fourth-difference checks passed, including carrier-only and shear-only observations.')
# Exact constant Fourier coefficients with sin(x) as a polynomial variable.
def mean_power(coeff,n):
    z=[F(1)]
    for _ in range(n):
        out=[F(0)]*(len(z)+len(coeff)-1)
        for i,x in enumerate(z):
            for j,y in enumerate(coeff):out[i+j]+=x*y
        z=out
    return sum(c*F(comb(k,k//2),2**k) for k,c in enumerate(z) if k%2==0)
D4=mean_power([F(1,2),-1,-1],4)*mean_power([0,F(1,2)],4)
E4=4*4*mean_power([0,1],4)*mean_power([1,F(1,2)],4)*(2*F(3,8)+6*F(1,4))
assert D4==F(297,16384) and E4==F(6129,256)
print('Fourth coefficients D4 and E4:',D4,E4)
