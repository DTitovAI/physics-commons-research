"""Finite checks and small reference kernels for PC-6703 (standard library).
The mathematical test is (1). The tests here use doubles and numerical guard bands.
A polynomial on the sphere is a dictionary keyed by tuples of coordinate indices.
"""
from math import pi,cos,cosh,sinh,sqrt,exp,fsum
from itertools import product

def add(*vectors):
    return tuple(map(sum,zip(*vectors)))
def mul(a,x):
    return tuple(a*t for t in x)
def diff(x,y):
    return add(x,mul(-1,y))
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def norm(x):
    return sqrt(dot(x,x))
def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0])
D=range(3)
axes=[tuple(float(i==j) for j in D) for i in D]
modes=[(),(0,),(1,),(2,)]
zero=(0.,)*4

def plus(*ps):
    out={}
    for p in ps:
        for t,x in p.items():
            out[t]=out.get(t,0)+x
    return {t:x for t,x in out.items() if x}
def scale(a,p):
    return {t:a*x for t,x in p.items() if a*x}
def prod(p,q):
    return plus(*[{tuple(sorted(i+j)):x*y} for i,x in p.items() for j,y in q.items()])
def bound(p):
    return sum(abs(t) for t in p.values())
def rot(i,p):
    out={}
    for inds,val in p.items():
        for l,j in enumerate(inds):
            if i==j:continue
            k=3-i-j
            t=tuple(sorted(inds[:l]+(k,)+inds[l+1:]))
            out[t]=out.get(t,0)+val*cross(axes[i],axes[k])[j]
    return out
def Wpars(W):
    return W[()],tuple(W.get((i,),0.)/W[()] for i in D)

# Axial moments for a clipped affine profile, its open strip, a cap, or external data.
def coefficients(a,b):
    if b<1.e-15:
        k=min(1.,max(0.,a))
        return [k,0.,k/3,0.],[float(0<a<1),0.,float(0<a<1)/3,0.]
    x=max(-1.,min(1.,-a/b))
    y=max(-1.,min(1.,(1-a)/b))
    def t(j,z,w):
        return (w**(j+1)-z**(j+1))/(2*(j+1))
    return ([a*t(j,x,y)+b*t(j+1,x,y)+t(j,y,1.) for j in range(4)],
            [t(j,x,y) for j in range(4)])
def tensors(e,a):
    M={():a[0]}
    for i in D:
        M[(i,)]=e[i]*a[1]
        for j in range(i,3):
            M[i,j]=e[i]*e[j]*a[2]+.5*(a[0]-a[2])*((i==j)-e[i]*e[j])
            for k in range(j,3):
                t=e[i]*e[j]*e[k]
                M[i,j,k]=a[3]*t+.5*(a[1]-a[3])*(
                    e[i]*(j==k)+e[j]*(k==i)+e[k]*(i==j)-3*t)
    return M
def raw(theta):
    b=norm(theta[1:])
    e=mul(1/b,theta[1:]) if b else axes[2]
    return [tensors(e,a) for a in coefficients(theta[0],b)]
def moment(P,M):
    return tuple(sum(x*M[tuple(sorted(t+u))] for t,x in P.items()) for u in modes)
def jac(W,M):
    return [moment(prod(W,{j:1.}),M) for j in modes]
def solve(A,b):
    v=[list(row)+[y] for row,y in zip(A,b)]
    for j in range(len(v)):
        k=max(range(j,len(v)),key=lambda r:abs(v[r][j]))
        v[j],v[k]=v[k],v[j]
        v[j]=mul(1/v[j][j],v[j])
        for l in range(len(v)):
            if l!=j:v[l]=diff(v[l],mul(v[l][j],v[j]))
    return tuple(row[-1] for row in v)
full=tensors(axes[2],[1.,0.,1/3,0.])

def polynomial(U,W):
    W0,v=Wpars(W)
    m,x,y,z=mul(1/W0,U)
    j=(x,y,z)
    # C(h)=m-2mh+h^2 and B(h)=h^2-2h^3/3
    a=[m,-2*m,1,0]
    b=[0.,0.,1.,-2/3]
    p=[-dot(j,j)]+[0.]*6
    for i in range(4):
        p[i]+=2*dot(j,v)*b[i]
        for k in range(4):
            p[i+k]+=a[i]*a[k]-dot(v,v)*b[i]*b[k]
    return p
def at(p,x):
    s=0.
    for a in reversed(p):s=s*x+a
    return s
def roots(p):
    # Zeros on [0,1] split by those of the derivative, for finite tests.
    while p and abs(p[-1])<1.e-18:p=p[:-1]
    if len(p)<2:return []
    cuts=[0.]+roots([i*a for i,a in enumerate(p)][1:])+[1.]
    out=[]
    for l,r in zip(cuts,cuts[1:]):
        fl=at(p,l)
        if abs(fl)<1.e-14:out.append(l)
        if fl*at(p,r)<0:
            for _ in range(52):
                h=(l+r)/2
                if fl*at(p,h)>0:l=h
                else:r=h
            out.append((l+r)/2)
    return out
def gap(U,W):
    p=polynomial(U,W)
    return min((at(p,h),h) for h in [0.,1.]+roots([i*a for i,a in enumerate(p)][1:]))
def inside(U,W,tol=4.e-13):
    return -tol<=U[0]<=W[()]+tol and gap(U,W)[0]>=-tol
def closure(U,W):
    w,v=Wpars(W)
    m=U[0]/w
    if m<5.e-14:return tensors(axes[0],[0.]*4)
    if m>1-5.e-14:return full
    T=solve(jac(W,full),U)
    if min(T[0],1-T[0])>=norm(T[1:]):return raw(T)[0]
    g,h=gap(U,W)
    assert g>=-1.e-11,(U,W,g)
    if abs(g)<2.e-12:
        e=diff(mul(1/w,U[1:]),mul(h*h-2*h**3/3,v))
        M=tensors(mul(1/norm(e),e),[(1-(1-2*h)**(k+1))/(2*(k+1)) for k in range(4)])
        if norm(diff(moment(W,M),U))<1.e-10:return M
    for _ in range(75):
        M,V=raw(T)
        err=diff(moment(W,M),U)
        if norm(err)<1.e-12:return M
        correction=solve(jac(W,V),err)
        rate=1.
        while rate>=1.e-10:
            cand=diff(T,mul(rate,correction))
            if norm(diff(moment(W,raw(cand)[0]),U))<norm(err):break
            rate*=.5
        assert rate>=1.e-10
        T=cand
    raise ArithmeticError("closure iteration")
def feasible_factor(U,increment,W):
    if inside(add(U,increment),W):return 1.
    l,r=0.,1.
    for _ in range(32):
        h=(l+r)/2
        if inside(add(U,mul(h,increment)),W,0.):l=h
        else:r=h
    return l
def limiter(low,W,items):
    # items are dictionaries mapping touched cells to their signed increments
    high=low[:]
    counts=[0]*len(low)
    for item in items:
        for i,d in item.items():
            high[i]=add(high[i],d)
            counts[i]+=1
    if all(inside(x,w) for x,w in zip(high,W)):return high,0,1.
    out=low[:]
    num=0
    least=1.
    for item in items:
        # Share one correction coefficient across the face.
        a=min(feasible_factor(low[i],mul(counts[i],d),W[i]) for i,d in item.items())
        if a<1:num+=1
        least=min(least,a)
        for i,d in item.items():
            out[i]=add(out[i],mul(a,d))
    assert all(inside(x,w,3.e-11) for x,w in zip(out,W))
    return out,num,least
def geometry(t,rate=.11,boost=.53,acc=.34):
    # Flat FLRW slices, exponential scale and time-dependent z rapidity.
    a=exp(rate*t)
    rapid=boost+acc*t
    W={():a**3*cosh(rapid),(2,):a**3*sinh(rapid)}
    A=[{(0,):a*a},{(1,):a*a},{():a*a*sinh(rapid),(2,):a*a*cosh(rapid)}]
    B=prod(W,{():-rate,(2,):-acc})
    C=[scale(-acc,prod(W,{(1,):1.})),scale(acc,prod(W,{(0,):1.})),{}]
    return W,A,B,C
def correction(Dt,B,C):
    resid=plus(Dt,scale(3,B))
    Bp=plus(B,{():-moment(resid,full)[0]/3})
    R=plus(Dt,scale(3,Bp),*[rot(i,C[i]) for i in D])
    # Constant parts vanish under T_i, including the trace adjustment.
    r={t:x/(2 if len(t)==1 else 6) for t,x in R.items() if t}
    Cp=[plus(C[i],rot(i,r)) for i in D]
    Z=plus(Dt,scale(3,Bp),*[rot(i,Cp[i]) for i in D])
    assert max(abs(Z.get((),0)+Z.get((i,i),0)) for i in D)<1.e-12
    assert max([abs(x) for t,x in Z.items() if len(set(t))>1 or len(t)==1]+[0])<1.e-12
    return Bp,Cp
def angular_data(C,delta):
    out=[]
    co=(1-delta**2/4)/(1+delta**2/4)
    for i,p in enumerate(C):
        j,k=(i+1)%3,(i+2)%3
        off=tuple(sorted((j,k)))
        z=(p.get((j,j),0)-p.get((k,k),0))/2
        c=plus(p,scale(1/co-1,{(j,j):z,(k,k):-z,off:p.get(off,0)}))
        out.append((c,bound(c)))
    return out
def source(M,angular,delta):
    v=(0.,0.,0.)
    first=moment({():1.},M)[1:]
    for i,(c,a) in enumerate(angular):
        v=add(v,cross(axes[i],moment(c,M)[1:]),
              mul(-.5*delta*a,diff(first,mul(first[i],axes[i]))))
    return (0.,)+v
def flrw_step(states,shape,t,k,delta,geom=geometry):
    # Periodic 3D unit box, energy y in [0,1] with a copied exterior state.
    coords=list(product(*[range(n) for n in shape]))
    ix={v:i for i,v in enumerate(coords)}
    cells=range(len(coords))
    W,W1,Wh=(geom(t+r*k)[0] for r in (0,1,.5))
    D0=scale(1/k,plus(W1,scale(-1,W)))
    D1=scale(1/k,plus(scale(4,Wh),scale(-3,W),scale(-1,W1)))
    D2=scale(.5/k,plus(scale(3,W1),scale(-1,W),scale(-2,Wh)))
    def flow(U,r,dtW,low=False):
        w,A,B,C=geom(t+r*k)
        B,C=correction(dtW,B,C)
        ang=angular_data(C,delta if low else 0.)
        M=[closure(x,w) if inside(x,w) else raw((.5,0,0,0))[0] for x in U]
        actions=[]
        loss=[0.]*len(coords)
        for i,pos in enumerate(coords):
            for j,N in enumerate(shape):
                if j!=3 and N==1:continue
                dest=list(pos)
                dest[j]=(pos[j]+1)%N
                z=ix[tuple(dest)] if j!=3 or pos[j]+1<N else None
                P=A[j] if j!=3 else scale(3*(pos[j]+1)/N,B)
                a=bound(P) if low else 0.
                flux=mul(.5,add(moment(plus(P,{():a}),M[i]),
                                   moment(plus(P,{():-a}),M[z if z is not None else i])))
                item={i:mul(-N*k,flux)}
                loss[i]+=a*N
                if z is not None:
                    item[z]=mul(N*k,flux)
                    loss[z]+=a*N
                actions.append(item)
            actions.append({i:mul(k,source(M[i],ang,delta if low else 0.))})
        if low:
            sine=delta/(1+delta**2/4)
            used=k*(max(loss)+sum(a for _,a in ang)/sine)
            assert used<=W[()]*(1-norm(Wpars(W)[1])),used
        inc=[zero]*len(coords)
        for act in actions:
            for i,d in act.items():inc[i]=add(inc[i],d)
        return inc,actions
    L,items=flow(states,.5,D0,True)
    lo=[add(u,d) for u,d in zip(states,L)]
    assert all(inside(u,W1,2.e-11) for u in lo)
    L0,F0=flow(states,0,D0)
    Y1=[add(u,d) for u,d in zip(states,L0)]
    L1,F1=flow(Y1,1,D1)
    Y2=[add(u,mul(.25,add(p,q))) for u,p,q in zip(states,L0,L1)]
    L2,F2=flow(Y2,.5,D2)
    changes=[{i:diff(mul(1/6,add(f[i],g[i],mul(4,h[i]))),p[i]) for i in p}
             for p,f,g,h in zip(items,F0,F1,F2)]
    Wlist=[W1]*len(coords)
    return limiter(lo,Wlist,changes)

def transport_tests():
    shape=(2,2,2,4)
    t=.7
    dt=.001
    w=geometry(t)[0]
    w1=geometry(t+dt)[0]
    for level in (0.,1.,.42):
        init=mul(level,moment(w,full))
        X,_,_=flrw_step([init]*32,shape,t,dt,.25)
        assert max(norm(diff(y,mul(level,moment(w1,full)))) for y in X)<2.e-12
    print("time-dependent boosted FLRW, 32 cells, full/empty/constant checks passed")
    e=mul(1/sqrt(14),(1.,-3.,2.))
    h=.84
    cap=tensors(e,[(1-(1-2*h)**(k+1))/(2*(k+1)) for k in range(4)])
    M=[full,cap,raw((.2,.41,.22,-.6))[0],raw((0.,0.,0.,0.))[0]]
    U=[moment(w,M[(3*i+i//4)%4]) for i in range(32)]
    X,n,a=flrw_step(U,shape,t,dt,.25)
    assert n>0
    print("moving-frame sharp test, limited items",n,"smallest factor %.6g"%a)
    # Pure spatial streaming with zero energy drift, number changes only through space faces.
    flat=lambda t:geometry(t,0,.2,0)
    U=[moment(flat(0)[0],full) if i%5<2 else zero for i in range(32)]
    X,n,a=flrw_step(U,(4,2,4,1),t,.015,.25,flat)
    err=abs(fsum(y[0] for y in X)-fsum(y[0] for y in U))
    assert n>0 and err<2.e-12
    print("periodic sharp test, limited items",n,"number residual %.3g"%err)


def gauss(a,b,N):
    # One-dimensional test quadrature.
    for i in range(N):
        x=cos(pi*(i+.75)/(N+.5))
        for _ in range(12):
            p,q=1.,x
            for j in range(2,N+1):
                p,q=q,((2*j-1)*x*q-(j-1)*p)/j
            slope=N*(p-x*q)/(1-x*x)
            x-=q/slope
        yield ((a+b+(b-a)*x)*.5,(b-a)/((1-x*x)*slope**2))
def closure_bench():
    cases=[
        ("smooth",lambda u:.42+.35*u+.08*(3*u*u-1)/2,[-1.,1.]),
        ("slab",lambda u:exp(-.2/u) if u>0 else 0.,[-1.,0.,.1,1.]),
        ("opposed",lambda u:float(abs(u)>.75),[-1.,-.75,.75,1.]),
        ("filled cone",lambda u:float(u>.43),[-1.,.43,1.])]
    for name,f,pts in cases:
        err=[]
        for order in (24,48):
            vec=[0.]*4
            for a,b in zip(pts,pts[1:]):
                for u,w in gauss(a,b,order):
                    for j in range(4):vec[j]+=w*f(u)*u**j/2
            T=tensors(axes[2],vec)
            data=[]
            for v in ((0.,0.,0.),(.6,0.,.6)):
                W={():1.,(0,):v[0],(2,):v[2]}
                U=moment(W,T)
                M=closure(U,W)
                assert norm(diff(moment(W,M),U))<1.e-10
                data.extend(abs(T[key]-M[key]) for key in ((2,2),(2,2,2)))
            err.append(data)
        assert norm(diff(*err))<5.e-8
        print("%s |Kzz,Lzzz errors| rest %.8f %.8f oblique %.8f %.8f"%(name,*err[-1]))
    # An observer-frame vector which passes only the outer cone tests.
    assert not inside((.5,.1,0.,.3),{():1.,(0,):.6})
    # Arbitrary oblique clips traversing one or both endpoints.
    W={():1.,(0,):-.34,(1,):.27,(2,):.73}
    tests=0
    for a,b in product([.12,.5,.96],[.36,.79,1.2,3.,10.]):
        M=raw((a,b,-.7*b,.4*b))[0]
        U=moment(W,M)
        model=closure(U,W)
        assert max(abs(model[t]-M[t]) for t in M)<5.e-10
        tests+=1
    print("oblique clipped inversions",tests)

def smooth_wave(N):
    # Periodic z streaming specialization, zero boost, affine interior closure.
    # Exact closed-model traveling wave with flux equal to amplitude / sqrt(3).
    h=1/N
    dt=.25*h
    a=1/sqrt(3)
    def exact(t):
        return [.5+.04*cos(2*pi*((i+.5)*h-t*a)) for i in range(N)]
    u=exact(0)
    def delta(u):
        return [-a*dt*(u[(i+1)%N]-u[i-1])/(2*h) for i in range(N)]
    for _ in range(N):
        d=delta(u)
        v=add(u,d)
        y=add(u,mul(.25,add(d,delta(v))))
        u=add(mul(1/3,u),mul(2/3,add(y,delta(y))))
        for w in [v,y,u]:
            assert max(abs(x-.5) for x in w)*(1+sqrt(3))<.5
    return max(abs(x-y) for x,y in zip(u,exact(.25)))

def coupled(tau,v,weights,rates,j,k,data):
    # Axisymmetric clipped affine inputs, fixed post-streaming W=1+v mu.
    n=len(weights)
    I=range(n)
    nodes=[]
    for alpha,b in data:
        points=sorted(set([-1.,1.]+([x for x in (-alpha/b,(1-alpha)/b) if -1<x<1] if b else [])))
        nodes.append([(w/2,1+v*u,u,min(1.,max(0.,alpha+b*u))) for a,z in zip(points,points[1:]) for u,w in gauss(a,z,32)])
    J0=[sum(w*f for w,W,u,f in q) for q in nodes]
    def run(J):
        matrix=[]
        means=[]
        inputs=[]
        outputs=[]
        # Use total balance plus the W0 multiple of the mean errors as last row.
        scale=sum(weights[i]*(1+tau*(j[i]+k[i])) for i in I)
        balance_row=[weights[h]*(1+tau*(j[h]+k[h])) for h in I]
        for i in I:
            G=j[i]+sum(weights[h]*rates[h][i]*J[h] for h in I)
            L=k[i]+sum(weights[h]*rates[i][h]*(1-J[h]) for h in I)
            r=s=m=z=invalue=rr=ss=0.
            for w,W,u,f in nodes[i]:
                den=W+tau*(G+L)
                F=(W*f+tau*G)/den
                assert -1.e-14<=F<=1+1.e-14
                m+=w*F
                invalue+=w*W*f
                z+=w*W*F
                r+=w*tau*(1-F)/den
                s+=w*tau*F/den
                rr+=w*(W-1)*tau*(1-F)/den
                ss+=w*(W-1)*tau*F/den
            for h in I:
                balance_row[h]+=weights[i]*weights[h]*(rr*rates[h][i]+ss*rates[i][h])
            means.append(m)
            inputs.append(weights[i]*invalue)
            outputs.append(weights[i]*z)
            matrix.append([float(i==h)-weights[h]*(r*rates[h][i]+s*rates[i][h]) for h in I])
        eq=list(diff(J,means))
        eq[-1]=(sum(outputs)-sum(inputs)+sum(weights[i]*(J[i]-means[i]-
            tau*(j[i]*(1-J[i])-k[i]*J[i])) for i in I))/scale
        matrix[-1]=mul(1/scale,balance_row)
        return means,matrix,inputs,outputs,eq
    J=J0[:]
    for step in range(60):
        means,A,ini,out,eq=run(J)
        if norm(eq)<1.e-14:break
        direction=solve(A,mul(-1,eq))
        h=1.
        while h>1.e-11:
            Jt=add(J,mul(h,direction))
            if min(Jt)>=0 and max(Jt)<=1 and norm(run(Jt)[4])<norm(eq):
                break
            h*=.5
        assert h>1.e-11
        J=Jt
    else:raise ArithmeticError("mean iteration")
    residual=tau*sum(weights[i]*weights[h]*(rates[i][h]+rates[h][i])*abs(J[h]-means[h]) for h in I for i in I)
    balance=abs(sum(out)-sum(ini)-tau*sum(weights[i]*(j[i]*(1-means[i])-k[i]*means[i]) for i in I))
    assert balance<=residual+2.e-11
    return means,balance,residual,step

def collision_tests():
    weights=[.25,.5,1.]
    rates=[[.3,2.,.05],[.2,.1,.5],[.7,1.2,.1]]
    zero=[0.]*3
    for tau in (.2,10,10000):
        mean,bal,res,n=coupled(tau,.81,weights,rates,zero,zero,[(1,0),(.4,.7),(0,0)])
        print("Pauli exchange tau=%g J=(%.8f %.8f %.8f) balance %.3g residual %.3g iterations %d"%(tau,*mean,bal,res,n))
        assert bal<1.e-9 and res<1.e-8
    for end in (0.,1.):
        mean,*_=coupled(200.,.67,weights,rates,zero,zero,[(end,0)]*3)
        assert max(abs(x-end) for x in mean)<1.e-12
    p=[.8,.4,.1]
    detailed=[[p[j]*(1-p[i]) for j in range(3)] for i in range(3)]
    mean,*_=coupled(250.,.7,weights,detailed,p,[1-x for x in p],[(x,0) for x in p])
    assert norm(diff(p,mean))<1.e-12
    print("exchange endpoints and detailed balance passed")

def other_tests():
    closure_bench()
    errors=[smooth_wave(n) for n in (20,40,80,160)]
    print("smooth streaming errors",*[format(x,'.8g') for x in errors])
    assert all(3.7<x/y<4.3 for x,y in zip(errors,errors[1:]))
    collision_tests()
def boosted_wave():
    # Homogeneous, energy-independent data. Project the angular advection
    # in the affine interior directly, independently of discrete geometry.
    def rhs(t,x):
        v=sinh(.53+.34*t)/cosh(.53+.34*t)
        db=-(4/15)*v*.34*x[1]/(1-v*v/3)
        return (2*.34*x[1]/3-v*db/3,db)
    def reference(n):
        k=.2/n
        z=(.46,.24)
        for i in range(n):
            t=k*i
            p=rhs(t,z)
            q=rhs(t+k/2,add(z,mul(k/2,p)))
            r=rhs(t+k/2,add(z,mul(k/2,q)))
            s=rhs(t+k,add(z,mul(k,r)))
            z=add(z,mul(k/6,add(p,mul(2,q),mul(2,r),s)))
        return moment(geometry(.2)[0],raw((z[0],0.,0.,z[1]))[0])
    goal=reference(256)
    assert norm(diff(goal,reference(128)))<3.e-13
    err=[]
    for n in (8,16,32,64):
        k=.2/n
        u=[moment(geometry(0)[0],raw((.46,0.,0.,.24))[0])]
        for i in range(n):
            u,count,_=flrw_step(u,(1,1,1,1),i*k,k,.4)
            assert count==0
        err.append(norm(diff(u[0],goal)))
    print("boosted FLRW smooth errors",*[format(x,'.8g') for x in err])
    assert all(3.7<a/b<4.3 for a,b in zip(err,err[1:]))

def particle_hole():
    weights=[.1,.4,1.]
    rates=[[.3,2.,.05],[.2,.1,.5],[.7,1.2,.1]]
    tr=list(zip(*rates))
    emission=[0.,.001,.003]
    absorption=[.05,.004,.002]
    data=[(.1,.4),(.42,-1.6),(.98,.6)]
    holes=[(1-a,-b) for a,b in data]
    for dt in (.1,32.,1000.):
        m,bal,res,_=coupled(dt,.97,weights,rates,emission,absorption,data)
        h,bal2,res2,_=coupled(dt,.97,weights,tr,absorption,emission,holes)
        error=max(abs(x+y-1) for x,y in zip(m,h))
        assert max(bal,res,bal2,res2,error)<2.e-9
        print("particle-hole with sources tau=%g complement error %.3g"%(dt,error))

if __name__=='__main__':
    transport_tests()
    other_tests()
    boosted_wave()
    particle_hole()
