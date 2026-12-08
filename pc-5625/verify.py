"""Finite, exact checks for PC-5625. Python 3.9+, no packages. See proof.md."""
from itertools import product
import sys

if not __debug__:
    sys.exit("Enable assertions.")
def dot(a,b):
    return sum(t*b.get(k,0) for k,t in a.items())

def add(a,b,c,m):
    for k,v in b.items():
        w=(a.get(k,0)+c*v)%m
        if w: a[k]=w
        elif k in a: del a[k]

def rank_log(rows,p):
    """log_p of subgroup size in a free Z/(p^2) space, without row division by p."""
    q=p*p
    basis={}
    for row in rows:
        r=dict(row)
        for k in basis:
            if k in r: add(r,basis[k],-r[k],q)
        k=next((k for k,z in r.items() if z%p),None)
        if k is None: continue
        inv=pow(r[k],-1,q)
        basis[k]={j:v*inv%q for j,v in r.items()}
    extra={}
    for row in rows:
        r=dict(row)
        for k in basis:
            if k in r: add(r,basis[k],-r[k],q)
        assert all(v%p==0 for v in r.values())
        r={k:v//p for k,v in r.items()}
        for k in extra:
            if k in r: add(r,extra[k],-r[k],p)
        if r:
            k=next(iter(r))
            inv=pow(r[k],-1,p)
            extra[k]={j:v*inv%p for j,v in r.items()}
    return 2*len(basis)+len(extra)

def test(p,L,layers,flavors):
    # Transverse periodic quotient, P=t in one flavor, P=[[t,1],[0,2+t^2]] in two.
    q=p*p
    d=layers*flavors
    def col(i):
        k,f=divmod(i,flavors)
        if not f: return {((k+1)%layers)*flavors:1}
        return {k*flavors:1,i:2,((k+2)%layers)*flavors+1:1}
    P=[col(i) for i in range(d)]
    Pt=[{j:c[i] for j,c in enumerate(P) if i in c} for i in range(d)]
    def e(x,y,b):return (x%L,y%L,b)
    def J(h):
        x,y,b=h
        if not b:return e(x+1,y,1),-1
        return e(x,y+1,0),1
    def star(x,y):
        return [(e(x,y,0),1),(e(x,y,1),1),(e(x-1,y,0),-1),(e(x,y-1,1),-1)]
    def face(x,y):
        return [(e(x,y,0),1),(e(x+1,y,1),1),(e(x,y+1,0),-1),(e(x,y,1),-1)]
    def tensor(chain,u,scale=1):
        out={}
        for edge,s in chain:
            for j,r in u.items():add(out,{(edge,j):r},s*scale,q)
        return out
    # (Z,X) exponents ignore central phases. comm is the exponent of UV/(VU).
    def comm(a,b):return (dot(a[0],b[1])-dot(b[0],a[1]))%q
    def combine(terms):
        z,x={},{}
        for (a,b),s in terms:
            add(z,a,s,q)
            add(x,b,s,q)
        return z,x
    def F(x,y,i):return {},tensor(star(x,y),{i:p})
    def G(x,y,i):return tensor(face(x,y),{i:1}),tensor(star(x,y),P[i])
    def C(h,i):return tensor([(h,1)],{i:p}),tensor([J(h)],Pt[i],-p)
    def hop(h,a,c):
        x,y,b=h
        u={}
        for i,v in a.items():add(u,P[i],v,q)
        return combine([((tensor([(h,1)],a),tensor([J(e(x-1,y-1,b))],u)),1),
                        (({},tensor([J(h)],c,p)),1)])
    vertices=list(product(range(L),range(L),range(d)))
    Cs=[C(e(x,y,b),i) for x,y,i in vertices for b in [0,1]]
    stabs=Cs+[F(*v) for v in vertices]+[G(*v) for v in vertices]
    for m,u in enumerate(stabs):
        for v in stabs[:m]: assert comm(u,v)==0
    rows=[{(b,k):w for b,a in enumerate(row) for k,w in a.items()} for row in stabs]
    ground=4*L*L*d-rank_log(rows,p)
    assert ground==2*d
    for x,y,i in vertices:
        u=combine([(C(h,i),s) for h,s in face(x,y)])
        v=combine([(G(x,y,i),p)]+[(F(x,y,j),-c) for j,c in P[i].items()]+
                  [(F(x+1,y+1,j),-c) for j,c in Pt[i].items()])
        assert u==v
    samples=[({i:1},{}) for i in range(d)]+[({},{i:1}) for i in range(d)]
    samples.extend([({0:a,1:b},{1:c,0:f}) for a,b,c,f in product(range(p),repeat=4)])
    for a,c in samples:
        def H(x,y,b):return hop(e(x,y,b),a,c)
        def R(path):return combine([(H(*h),s) for h,s in path])
        U=H(0,0,0)
        assert all(comm(v,U)==0 for v in Cs)
        for x,y,j in vertices:
            f=int((x,y)==(1,0))-int((x,y)==(0,0))
            g=int((x,y)==(0,L-1))-int((x,y)==(L-1,L-1))
            assert comm(F(x,y,j),U)==(p*f*a.get(j,0))%q
            assert comm(G(x,y,j),U)==(f*(dot(P[j],a)+p*c.get(j,0))+g*dot(Pt[j],a))%q
        for x,y in [(0,0),(1,1)]:
            loop=R(face(x,y))
            assert loop==combine([(G(x,y,j),s) for j,s in a.items()]+
                                 [(F(x+1,y+1,j),s) for j,s in c.items()])
        # Three outgoing arms E,W,N. U_E U_W^* U_N vs U_N U_W^* U_E.
        E=U
        W=combine([(H(-1,0,0),-1)])
        N=H(0,0,1)
        phase=(-comm(E,W)+comm(E,N)-comm(W,N))%q
        want=(sum(v*dot(a,P[i]) for i,v in a.items())+p*dot(a,c))%q
        assert phase==want,(a,c,phase,want)
    print(f"p={p}, torus={L}x{L}, layers={layers}, flavors={flavors}, "
          f"commuting pairs={len(stabs)*(len(stabs)-1)//2}, log_p(GSD)={ground}, ribbons={len(samples)}")

def exact():
    # Enumerate the whole 3-layer quotient for P=t, including all carries.
    for p in [2,3]:
        q=p*p
        labels=list(product(range(p),repeat=6))
        def v(a):return tuple(x%p for x in a)
        def gram(a):return tuple(a[(i-1)%3]+a[(i+1)%3] for i in range(3))
        def spin(a,c):return sum(a[i]*(a[(i-1)%3]+p*c[i]) for i in range(3))%q
        def plus(x,y):
            u=[x[i]+y[i] for i in range(3)]
            g=gram([z//p for z in u])
            return v(u)+v([x[i+3]+y[i+3]+g[i] for i in range(3)])
        def Q(x):return spin(x[:3],x[3:])
        def B(x,y):
            g=gram(x[:3])
            return sum(g[i]*y[i]+p*(x[i]*y[i+3]+x[i+3]*y[i]) for i in range(3))%q
        val={x:Q(x) for x in labels}
        basis=[a for a in labels if sum(a)==1]
        for x in labels:
            assert (not any(B(x,y) for y in basis))==(not any(x))
            for y in labels:
                assert (val[plus(x,y)]-val[x]-val[y]-B(x,y))%q==0
        print(f"P=t, p={p}, all {len(labels)**2} ordered pairs: fusion, polarization and trivial radical OK")
if __name__=='__main__':
    for params in [(2,4,3,1),(3,3,4,1),(5,3,3,1),(2,3,3,2),(3,3,5,2)]:test(*params)
    exact()
