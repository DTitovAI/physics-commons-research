from itertools import product
from math import sqrt
def comps(z): return (z.real,z.imag)
def f(z,case):
    x,y,r=z
    g,k,b,d,h0,s,eps,R,leak=case
    w=x-y
    h=h0-b*r
    u=-k*x.conjugate()*w+eps*y.conjugate()*(h*y-s)
    dr=(1-(r.real/R)**2)*u.real+1j*(1-(r.imag/R)**2)*u.imag if R else u
    return (-h*x+g*w+(r+d)*x+s,-h*y+g*w+s,dr-leak*r)
def flow(z,c,dt,N):
    def add(v,j):return tuple(x+j*dx for x,dx in zip(z,v))
    for _ in range(N):
        a=f(z,c)
        b=f(add(a,.5*dt),c)
        e=f(add(b,.5*dt),c)
        d=f(add(e,dt),c)
        z=add(tuple(i+2*j+2*k+l for i,j,k,l in zip(a,b,e,d)),dt/6)
    return z
def det3(m):
    a,b,c=m
    return sum(a[j]*(b[(j+1)%3]*c[(j+2)%3]-b[(j+2)%3]*c[(j+1)%3]) for j in range(3))
def algebra():
    n=0
    for g,H,k,e,b,u,p in product([1,3],[2,4],[1,3,7],[1,2],[1,2],[1,2],range(-4,6)):
        # real operating point. p I minus the linearization in w,v,q
        A=((p+H,0,-u),(-g,p+H,-b*u),(k*u,-e*H*u,p+e*b*u*u))
        P=p*(p+H)**2+u*u*(k*(p+H)+e*(b*p*(p+H)-g*H))
        assert det3(A)==P
        c2=2*H+e*b*u*u
        c1=H*H+u*u*(k+e*b*H)
        c0=H*u*u*(k-e*g)
        assert P==p**3+c2*p**2+c1*p+c0
        assert (c0>0 and c2*c1>c0)==(k>e*g)
        n+=1
    print("integer characteristic polynomial and stability checks",n)
    n=0
    for z in product([-1,0,1],repeat=6):
        x,y,q=(complex(*z[j:j+2]) for j in (0,2,4))
        h,g=4+1j,1
        w=x-y
        dw=-h*w+q*x
        u=x.conjugate()*w
        assert (w.conjugate()*dw).real-sum(a*b for a,b in zip(comps(q),comps(u)))==-h.real*abs2(w)
        assert (abs2(x+y)-abs2(x-y))/4==(x.conjugate()*y).real
        assert (abs2(x-1j*y)-abs2(x+1j*y))/4==(x.conjugate()*y).imag
        assert y*y*x-x*y*y==x*y*x-x*x*y==0
        c=(g,2,0,q,h,2+1j,0,2,0)
        v=f((x,y,0j),c)
        col=[]
        for dx,dy in [(1,0),(0,1)]:
            z1=f((x+dx,y+dy,0j),c)
            col.append(tuple(z1[j]-v[j] for j in (0,1)))
        (aa,cc),(bb,dd)=col
        assert (aa,bb,cc,dd)==(-h+g+q,-g,g,-h-g)
        assert (aa-dd)**2+4*bb*cc==q*(4*g+q)
        n+=1
    print("Gaussian-integer storage, mixing, ambiguity and two-column tests",n)
def abs2(z):return z.real*z.real+z.imag*z.imag
def ports():
    count=0
    for u,b,eps,d,step in product([1,1+2j],(1,2),(1,2),(0,1j),(1,1j,2-1j)):
        H=4
        z=(u,u,-d)
        c=(1,5,b,d,H-b*d,H*u+step,eps,0,0)
        common=f(z,c)
        aux=(step,step,0)
        assert common[:2]==aux[:2] and common[2]==-eps*u.conjugate()*step
        # The optical components are at most quadratic along either line.
        def slope(direction):
            def at(sign):
                return f(tuple(x+sign*y for x,y in zip(z,direction)),c)[:2]
            return tuple((x-y)/2 for x,y in zip(at(1),at(-1)))
        assert slope(aux)==(-H*step,-H*step)
        assert slope(common)==tuple((-H-eps*abs2(u)*v)*step for v in (1+b,b))
        count+=1
    print("common-pump versus isolated probe controls",count)
def numerics():
    for c in [(1,2,0,.4+.3j,3+.2j,3,0,.8,0),(1,2,.2,.4+.3j,3-.06j,3,.25,0,0),(1,2,0,.4+.3j,3+.2j,3,0,.8,.02)]:
        g,k,b,d,h0,s,eps,R,leak=c
        A=s/(h0+b*d)
        for z in [(0j,0j,0j),(-2+1j,1j,.65-.71j)]:
            u=flow(z,c,.02,4500)
            v=flow(z,c,.01,9000)
            q=u[2]+d
            assert max(abs(i-j)for i,j in zip(u,v)) < 1e-8
            assert max(map(abs,f(u,c)))<1e-8
            if leak:
                assert abs(q)>.001 and sqrt(abs(q*(q+4*g)))>.05
            else:
                assert max(abs(x-t) for x,t in zip(u,(A,A,-d))) < 1e-8
    print("six starts, RK4 steps 0.02 and 0.01, T=90, terminal differences and residuals < 1e-8")
    print("both leaking controls retain gap > 0.05")
if __name__=="__main__":
    assert __debug__
    algebra()
    ports()
    numerics()
    print("finite checks passed")
