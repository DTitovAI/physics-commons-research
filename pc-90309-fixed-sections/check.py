"""Exact tests for the reversal-fixed pencil. Python 3 with SymPy, no data files."""
import sympy as sp
from sympy import symbols, Rational as F, expand, Poly, Matrix
r, lam = symbols("r lambda")

def forms(c, B, M, N):
    l, k = (1+c)/2, (1-c)/2
    L, R = B*l-r, r-l
    alpha, beta = 4*(B*c-1)/(c*(B-1)), 4*(B-c)/(c*(B-1))
    gamma = c*(B-c)*(B*c-1)
    D = 2*c*(B+1)*r-(1+c)*(B*c+r*r)
    C = 2*(2*r/c-1-B)*L*R-M*R+N*L
    J = M*(B-1)-2*L*(r/c-1)**2
    Q = D*(M/alpha*(r-1)*(B*c-r)-N/beta*(B-r)*(r-c)) + \
        k*k*(B-1)*r*(B*(1+c)-(B+1)*r)*(r-c)*(B*c-r)
    E = M*D-B*B*k*k*alpha*(r-c)**2
    U = E-alpha*(r-c)**2*(B-r)*(B*c-r)
    V = (1+c)*D*E-gamma*U
    return C, J, Q, E, U, V, D

def identities():
    c,B,M,N,u,X,Y = symbols("c B M N u X Y")
    i,j,l,k = (1+u)/2,(1-u)/2,(1+c)/2,(1-c)/2
    L,R = B*l-r,r-l
    a,b = 4*(B*c-1)/(c*(B-1)),4*(B-c)/(c*(B-1))
    gamma = c*(B-c)*(B*c-1)
    C,J,Q,E,U,V,D = forms(c,B,M,N)
    def zero(arg):
        assert sp.cancel(arg) == 0
    A = a*(r-c)**2
    H = b*(B*c-r)**2
    zero((1+c)*D-gamma+((1+c)*r-c*(1+B))**2)
    zero(L**2-B**2*k**2-(B-r)*(B*c-r))
    zero(R**2-k**2-(r-1)*(r-c))
    m1 = (L-B*k*u)*X/(1-u*u)
    m2 = (R+k*u)*Y/(1-u*u)
    x = (1+B+i*(m1-m2))/2
    h = B+i*(B*m1-m2)
    xp,hp = x.subs(u,-u),h.subs(u,-u)
    f = L*X-R*Y-4*r/c+2*(1+B)
    g = B*(B-l*r/c)*X+(1-l*r/c)*Y-2*r*(1+B)/c+4*B
    zero(i*xp+j*x-r/c-f/4)
    zero(i*i*hp-j*j*h-r/c*(i*xp-j*x)-u*g/4)
    zero(L*(1-l*r/c)+R*B*(B-l*r/c)-(B-1)*D/(2*c))
    for p in f,g:
        zero(p.subs({X:A/D,Y:H/D}))
    height=(r-c)**2*(B*c-r)**2*((1+c)*D-gamma*u*u)/(c**2*(1-u)**2*D**2)
    zero((h-x*x).subs({X:A/D,Y:H/D})-height)
    zero((1-u*u)*M*D-A*(L**2-B**2*k**2*u*u)-(U-E*u*u))
    cross=E*H*(r-1)*(r-c)-(N*D-k*k*H)*A*(B-r)*(B*c-r)
    zero(cross-a*b*(r-c)*(B*c-r)*Q)
    zero(((1+B+(M/L-N/R)/2)/2-r/c)*4*L*R+C)
    zero(D.subs(r,1)-(1-c)*(B*c-1))
    zero(D.subs(r,B*c)-B*c*(1-c)*(B*c-1))
    print("Exact identities for the reduction and height passed")

def positive(p,h):
    p=Poly(p,r,domain=sp.QQ).monic()
    n=p.degree()
    col=Matrix([-p.nth(j) for j in range(n)])
    T=Matrix.eye(n)[:,1:].row_join(col)
    H=sp.zeros(n)
    for a in Poly(h,r,domain=sp.QQ).all_coeffs():
        H=H*T+a*sp.eye(n)
    moments=[]
    for _ in range(2*n-1):
        moments.append(H.trace())
        H=H*T
    G=Matrix(n,n,lambda i,j:moments[i+j])
    return all(G[:k,:k].det()>0 for k in range(1,n+1))

def by_isolation(p,h):
    # Cross-check against isolated roots and signs, without companion traces.
    p=Poly(p,r,domain=sp.QQ)
    h=Poly(h,r,domain=sp.QQ)
    if p.gcd(p.diff()).degree() or p.gcd(h).degree():
        return False
    boxes=p.intervals(eps=F(1,10**9))
    if len(boxes)!=p.degree():
        return False
    for (lo,hi),_ in boxes:
        while lo<hi and h.count_roots(lo,hi):
            lo,hi=p.refine_root(lo,hi,steps=3)
        if h.eval(lo)<=0:
            return False
    return True

def pencil(c,B,m,expected):
    print("Pencil c, B, m:",c,B,m)
    l=(1+c)/2
    C,J,Q,E,U,V,D=[expand(p) for p in forms(c,B,m*c*c,lam*c*c)]
    assert Poly(C,r).degree()==3 and not C.coeff(r,3).has(lam)
    assert not C.subs(r,l).equals(0) and not C.subs(r,B*l).equals(0)
    cuts = dict(dC=sp.discriminant(C,r),dQ=sp.discriminant(Q,r),
                lcQ=Q.coeff(r,4),CJ=sp.resultant(C,J,r),
                QU=sp.resultant(Q,U,r),QV=sp.resultant(Q,V,r))
    zeros=[]
    for key,p in cuts.items():
        P=Poly(p,lam,domain=sp.QQ)
        assert not P.is_zero and P.eval(0)!=0
        boxes=[(x,y) for (x,y),m in P.intervals(eps=F(1,10**11)) if y>0]
        assert P.count_roots(0,sp.oo)==len(boxes)
        for x,y in boxes:
            assert x>0 and P.count_roots(x,y)==1
            zeros.append((x,y,key))
    zeros.sort()
    assert all(t[1]<v[0] for t,v in zip(zeros,zeros[1:]))
    print("All positive cuts in order (decimal labels only)")
    for x,y,key in zeros:
        print(key,"[",x,",",y,"]", "%.9f"%float((x+y)/2))
    def profile(t):
        c0,q0=C.subs(lam,t),Q.subs(lam,t)
        tests=((c0,(r-l)*(B*l-r)),(c0,J),(q0,D),(q0,U*V))
        signs=[positive(f,h) for f,h in tests]
        assert signs==[by_isolation(f,h) for f,h in tests]
        return ''.join(str(int(v)) for v in signs)
    starts=[sp.S.Zero]+[y for x,y,label in zeros]
    ends=[x for x,y,label in zeros]+[starts[-1]+2]
    samples=[(x+y)/2 for x,y in zip(starts,ends)]
    verdicts=[profile(t) for t in samples]
    print("Chambers, from zero to infinity, left to right")
    print(" ".join(verdicts))
    intervals=[(zeros[k-1],zeros[k]) for k,v in enumerate(verdicts) if v=="1111"]
    assert verdicts[0]!="1111" and verdicts[-1]!="1111"
    print("Surviving intervals")
    for left,right in intervals:
        print(left[-1],"%.9f"%float(left[0]),right[-1],"%.9f"%float(right[0]))
    assert len(intervals)==len(expected)
    for pair,(a,b) in zip(intervals,expected):
        for (x,y,label),(key,t) in zip(pair,(a,b)):
            assert label==key and F(t,100000)<x<=y<F(t+1,100000)
    if m==33:
        assert profile(F(21,5))=="1111"
    else:
        for sample,ok in zip([584,610,700,750,770],[True,False,True,False,True]):
            assert (profile(F(sample,100))=="1111")==ok
    print("Verified",len(intervals),"components")

def routes():
    # The list runs through the three distinct intervals. Units here are m,n.
    t=sp.Symbol("t")
    a,b=F(431,5),F(2154,25)
    h=F(17241,200)
    nodes=[(a,F(584,100)),(b,F(584,100)),(b,F(655,100)),(a,F(655,100)),
           (a,F(7)),(h,F(7)),(h,F(77,10)),(a,F(77,10))]
    def lerp(l,r):
        return (1-t)*l+t*r
    def certify(label,c,B,M,N):
        C,J,Q,E,U,V,D=forms(c,B,M,N)
        C,J,Q,U,V=[sp.fraction(sp.cancel(p))[0] for p in (C,J,Q,U,V)]
        cuts=[sp.discriminant(C,r),sp.discriminant(Q,r),
              Poly(Q,r).LC(),sp.resultant(C,J,r),
              sp.resultant(Q,U,r),sp.resultant(Q,V,r)]
        def bcheck(p):
            # Bernstein coefficients on [0,1] from power basis
            A=Poly(p,t,domain=sp.QQ)
            assert A.eval(0)*A.eval(1)>0
            d=int(A.degree())
            a=[A.nth(i)/sp.binomial(d,i) for i in range(d+1)]
            v=[sum(sp.binomial(j,i)*a[i] for i in range(j+1)) for j in range(d+1)]
            def sign(b,depth):
                assert depth<32 and b[0]*b[-1]>0
                if all(x*b[0]>0 for x in b):return depth
                u=[b[0]]
                v=[b[-1]]
                while len(b)>1:
                    b=[(i+j)/2 for i,j in zip(b,b[1:])]
                    u.append(b[0])
                    v.append(b[-1])
                return max(sign(u,depth+1),sign(v[::-1],depth+1))
            return (d,sign(v,0))
        print(label,[bcheck(p) for p in cuts])
    c=F(2,5)
    for j,((m,n),(mp,np)) in enumerate(zip(nodes,nodes[1:])):
        certify("segment "+str(j+1),c,F(5),lerp(m,mp)*c*c,lerp(n,np)*c*c)
    cp=F(25,59)
    certify("path to H",lerp(c,cp),lerp(F(5),F(205,59)),
            lerp(a*c*c,33*cp**2)-2*t*(1-t),
            lerp(7*c*c,F(21,5)*cp**2)+t*(1-t)/10)

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    identities()
    pencil(F(25,59),F(205,59),33,[(("dQ",403777),("QU",458088))])
    pencil(F(2,5),F(5),F(431,5),[(("QU",583864),("QV",584185)),
                                (("QV",654027),("CJ",738172)),
                                (("CJ",764846),("QU",781856))])
    routes()
