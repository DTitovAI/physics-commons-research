"""Exact local and combinatorial tests plus floating-point construction checks."""
from fractions import Fraction as Q
from math import sqrt, hypot
from itertools import combinations, product

def tri(rhs):
    # Constant tridiagonal matrix, exact for Fraction right-hand sides.
    c,d = [],[]
    for j,y in enumerate(rhs):
        p = (15 if j in (0,len(rhs)-1) else 14) - (c[-1] if j else 0)
        c.append(Q(1)/p if isinstance(y,Q) else 1.0/p)
        d.append((y + (d[-1] if j else 0))/p)
    for i in range(len(rhs)-2,-1,-1):
        d[i] += c[i]*d[i+1]
    return d

def signs(n):
    g = lambda i:(i-1)*(n-2-i)
    I = range(2,n-1)
    # U=-b/sqrt(3)
    U = dict(zip(I,tri([Q(2*(g(i)+g(i-1))) for i in I])))
    for i in I:
        assert 0 < U[i] <= Q(g(i)+g(i-1),3)
        assert U[i] == U[n-i]
    f = {i:-g(i) for i in range(1,n-1)}
    f[1],f[n-2] = U[2]/2,U[n-2]/2
    for i in range(2,n-2):
        assert f[i+1]+f[i-1]-2*f[i] >= 2
    a2 = Q(f[2],2)+(U[2]+U[3])/4
    assert f[1] > 0 > a2
    assert f[1]-a2+f[1]-f[2] > 0
    return U

def inventory(n):
    # Full periodic membership and neighbor test in oblique integer coordinates.
    put = lambda i: i % n in (n-1,0,1)
    rows = {(i,j):{k for k,x in enumerate((i,j,i+j)) if put(x)}
            for i in range(n) for j in range(n) if any(map(put,(i,j,i+j)))}
    edges,opened = set(),set()
    for p,k in rows.items():
        i,j = p
        for x,y in [(1,0),(0,1),(-1,1)]:
            q = ((i+x)%n,(j+y)%n)
            if q in rows:
                (edges if k & rows[q] else opened).add(frozenset((p,q)))
    rot = lambda p: (-p[1]%n,(p[0]+p[1])%n)
    p,q=(1,2),(2,1)
    required = set()
    for j in range(6):
        required.add(frozenset((p,q)))
        p,q=rot(p),rot(q)
    assert len(required)==6 and opened==required
    assert sum(len(k)>1 for k in rows.values())==13
    adj={p:set() for p in rows}
    triangles=0
    for i,j in rows:
        pts=[(i,j),((i+1)%n,j),(i,(j+1)%n)]
        if all(frozenset(pair) in edges for pair in combinations(pts,2)):
            triangles+=1
            for p,q in combinations(pts,2):
                adj[p].add(q)
                adj[q].add(p)
    seen,stack=set(),[(0,0)]
    while stack:
        p=stack.pop()
        if p not in seen:
            seen.add(p)
            stack.extend(adj[p]-seen)
    assert seen==rows.keys() and triangles<=len(rows)<=9*n
    return len(rows),triangles

def root_simplex(k):
    # Gram of the simplex divided by 2R^2.
    g=[[Q(int(i==j))-Q(1,k+1) for j in range(k+1)] for i in range(k+1)]
    assert all(sum(row)==0 for row in g)
    for i,j in combinations(range(k+1),2):
        assert g[i][i]+g[j][j]-2*g[i][j]==2
    assert Q(1,4)<Q(1,3)+Q(k,2*k+2)<1
    if k<=5:
        for z in product(range(-1,3),repeat=k+1):
            if sum(z)==1:
                assert (sum(t*t for t in z)==1)==(max(z)==1 and min(z)==0)

def geometry(n,eps,r):
    # Solve each spoke pair by a formula obtained by squaring the distances.
    h=sqrt(3)/2
    x=[0.]
    for a,b in zip(r,r[1:]):
        x.append(x[-1]+a+b)
    top=[]
    for i in range(n):
        a,b=r[i:i+2]
        H=h
        if 2<=i<=n-3:
            H-=eps*(i-1)*(n-2-i)
        for _ in range(12):
            s=(a+b)/2*(sqrt(1+H*H/(a*b))-1)
            X=x[i]+a+(a-b)*s/(a+b)
            if i==1:
                H=X/sqrt(3)
            if i==n-2:
                H=(x[-1]-X)/sqrt(3)
        top.append((X,H,s))
    errors=[hypot(X-Y,H-K)-s-t for (X,H,s),(Y,K,t) in zip(top,top[1:])]
    return x,top,errors

def numerical(n):
    eps=0.01/(n*n)
    r=[0.5]*(n+1)
    for _ in range(18):
        x,top,errors=geometry(n,eps,r)
        if max(map(abs,errors))<5e-14:
            break
        delta=tri([-4*y for y in errors[1:-1]])
        for i,t in enumerate(delta,2):
            r[i]+=t
    assert max(map(abs,errors))<1e-12 and min(r)>0.45
    assert max(abs(a-b) for a,b in zip(r,r[::-1]))<1e-12
    for i,(X,H,s) in enumerate(top):
        assert x[i]<X<x[i+1] and 0.45<s<0.55
        for j in (i,i+1):
            assert abs(hypot(X-x[j],H)-s-r[j])<1e-12
    X,H,s=top[2]
    gap=X-sqrt(3)*H-2*s
    assert gap>0
    slopes=[(K-H)/(Y-X) for (X,H,s),(Y,K,t) in zip(top,top[1:])]
    # The sign would reverse if a chain bent toward the hole.
    assert min(slopes[i]-slopes[i-1] for i in range(2,n-2))>eps
    # Assemble all centers by the three strip directions. Test periodic images.
    L=x[n]
    h=sqrt(3)/2
    pos={}
    def store(i,j,X,Y,s):
        for _ in range(3):
            a,b=i//n,j//n
            val=(X-L*(a+b/2),Y-L*h*b,s)
            key=i%n,j%n
            if key in pos:
                assert max(abs(t-u) for t,u in zip(val,pos[key]))<1e-11
            pos[key]=val
            i,j=-i-j,i
            X,Y=-0.5*X-h*Y,h*X-0.5*Y
    for i,(X,H,s) in enumerate(top):
        store(i,0,x[i],0,r[i])
        store(i,1,X,H,s)
        store(i+1,-1,X,-H,s)
    assert len(pos)==inventory(n)[0]
    for (X,Y,s),(U,V,t) in combinations(pos.values(),2):
        for a,b in product(range(-1,2),repeat=2):
            assert hypot(X-U+L*(a+b/2),Y-V+L*h*b)>=s+t-1e-11
    return gap

def satellites(n,k):
    # Horizontal upper faces and lower faces suffice by rotation through 120 degrees.
    eps=0.01/(n*n)
    r=[0.5]*(n+1)
    for _ in range(18):
        x,top,errors=geometry(n,eps,r)
        if max(map(abs,errors))<5e-14:
            break
        for i,t in enumerate(tri([-4*y for y in errors[1:-1]]),2):
            r[i]+=t
    bottom=[(X,-H,s) for X,H,s in top]
    B=[(X,0,t) for X,t in zip(x,r)]
    R=max(r+[s for X,H,s in top])
    rho2=2*R**2*k/(k+1)
    faces=[(B[i],B[i+1],top[i]) for i in range(n)]
    lo=bottom+[(bottom[0][0]+x[-1],*bottom[0][1:])]
    faces.extend((lo[i],lo[i+1],B[i+1]) for i in range(n))
    for vs in faces:
        X=sum(a for a,b,r in vs)/3
        Y=sum(b for a,b,r in vs)/3
        s=sqrt(1/3+rho2)-0.5
        for _ in range(8):
            res=[((a-X)**2+(b-Y)**2+rho2-(r+s)**2)/2 for a,b,r in vs]
            if max(map(abs,res))<1e-14:
                break
            mat=[[a-X,b-Y,r+s,t] for (a,b,r),t in zip(vs,res)]
            for j in range(3):
                a=mat[j][j]
                mat[j]=[x/a for x in mat[j]]
                for i in range(3):
                    if i!=j:
                        mat[i]=[x-mat[i][j]*y for x,y in zip(mat[i],mat[j])]
            X+=mat[0][-1]
            Y+=mat[1][-1]
            s+=mat[2][-1]
        assert max(map(abs,res))<1e-12 and 0<s<R
        for (a,b,_),(c,d,_) in zip(vs,vs[1:]+vs[:1]):
            assert (c-a)*(Y-b)-(d-b)*(X-a)>0

if __name__=='__main__':
    assert __debug__
    for n in list(range(12,81))+[128,257,512]:
        signs(n)
    print("Exact height, joint clearance derivative and radius sign tests: 72 sizes")
    for n in range(12,51):
        inventory(n)
    print("Periodic contacts, six opened edges and upward triangles: N=12..50")
    for k in range(2,41):
        root_simplex(k)
    print("Normal simplex and strict satellite size bounds: k=2..40")
    for n in (12,17,32,51):
        gap=numerical(n)
        print("N=%d, base orbits=%d, upward triangles=%d, joint gap %.6g" %
              (n,*inventory(n),gap))
    print("Numerical planar tangencies and periodic nonoverlap within 1e-11: OK")
    for n in (12,17,32):
        for k in (2,3,4,7,40):
            satellites(n,k)
    print("Numerical satellite equations and interior tests: 15 cases passed")
