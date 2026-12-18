"""Exact rational tests for noise, flags, and the activated six-qubit example."""
from fractions import Fraction as F
from itertools import product

def channel():
    cases=0
    for d in range(2,13):
        for k in range(1,20):
            p=F(k,20)
            q=(p+1)/2
            h=1-q
            # Integrate the overlap density after the substitution y=1-x.
            mass=h**(d-1)
            transverse=h**d/d
            axial=mass-(d-1)*transverse
            assert axial==mass*(q+h/d)
            assert transverse==mass*h/d
            eta=d*q*mass
            assert 0<eta<1 and eta<d*(1-p)**(d-1)
            assert q*(p/q)==p
            assert q*(1-p/q)+1-q==1-p
            assert 1-eta+eta==1
            cases+=1
    print("exact Haar moment and thinning cases",cases)

def add(v,w):return tuple(x+y for x,y in zip(v,w))
def scale(s,v):return tuple(s*x for x in v)
def dep(v,p):return (v[0],p*v[1],p*v[2])
def projector(x,z):return (F(1,2),x*F(1,2),z*F(1,2))
def determinant(v):return v[0]**2-v[1]**2-v[2]**2
def total(lst):
    a=(0,0,0)
    for v in lst:a=add(a,v)
    return a

def overlap_stress():
    # The two rays sqrt(r)|0> +/- sqrt(1-r)|1> both hit a cap at |0>.
    # Weights t=1/(2r) and a residual |1> effect give exact completeness.
    q=F(9,10)
    r=F(19,20)
    t=1/(2*r)
    residual=2-1/r
    assert 2*r*t==1 and 2*(1-r)*t+residual==1 and residual>=0
    assert r>q and 2*t>1 and 2*t*q<1
    print("overlap stress: naive mass",2*t,"corrected mass",2*t*q)

def finite_test():
    # Coefficients of I,X,Z. Use a square in a real qubit plane for this test.
    I=(1,0,0)
    q=F(9,10)
    p=q/2
    eta=2*q*(1-q)
    axes=[(1,0),(-1,0),(0,1),(0,-1)]
    assert 2*(2*q-1)**2>1 # disjoint caps in the Bloch sphere
    G=[scale(2*(1-q),dep(projector(*a),q)) for a in axes]
    G.append(add(I,scale(-1,total(G))))
    assert all(determinant(g)>=0 and g[0]>=0 for g in G) and total(G)==I
    # A genuine 3-outcome rank-one POVM and a different law in the vacuum.
    vecs=[(1,0),(F(-3,5),F(4,5)),(F(-3,5),F(-4,5))]
    alpha=[F(3,4),F(5,8),F(5,8)]
    vac=[F(1,7),F(2,7),F(4,7)]
    E=[scale(t,projector(*a)) for t,a in zip(alpha,vecs)]
    assert total(E)==I
    response=[]
    for t,(x,z) in zip(alpha,vecs):
        a,b=p*x/q,p*z/q
        rest=(1-abs(a)-abs(b))/4
        w=[rest+max(F(0),v) for v in (a,-a,b,-b)]
        assert sum(w)==1 and min(w)>=0
        response.append([q*t*u for u in w]+[0])
    for col in zip(*response):
        assert 0<=sum(col)<=1
    for e,r,v in zip(E,response,vac):
        live=total(scale(a,g) for a,g in zip(r,G))
        assert live==scale(eta,dep(e,p))
        mixed=total(scale(a+(1-sum(col))*v,g) for a,col,g in zip(r,zip(*response),G))
        assert mixed==add(live,scale((1-eta)*v,I))
    # GHZ, two simultaneous parent sites. Test positivity at the third site.
    def ghz(u,v):
        a,x,z=u
        b,y,w=v
        return ((a*b+z*w)/2,x*y/2,(a*w+z*b)/2)
    conditional=[ghz(u,v) for u,v in product(G,repeat=2)]
    assert all(h[0]>=0 and determinant(h)>=0 for h in conditional)
    assert total(conditional)==(F(1,2),0,0)
    print("finite real-plane example: 5 effects, 3 live outcomes, 25 positive conditional operators")

def werner():
    # Eqs. (15), (17), (18) of Liang--Masanes--Rosset. Index order I,X,Y,Z.
    R=[[F(x,9) for x in row] for row in [[9,3,3,3]]+[[1,-1,3,-1]]*3]
    bell=[(1,x,-x*z,z) for x,z in product([-1,1],repeat=2)]
    for pt in [False,True]:
        transpose=[1,1,-1 if pt else 1,1]
        eig=[sum(R[i][j]*l[i]*r[j]*transpose[i]*transpose[j]
                 for i,j in product(range(4),repeat=2))/16
                 for l,r in product(bell,repeat=2)]
        assert min(eig)>=0 and sum(eig)==1
        print("partial transpose",pt,"precursor spectrum",
              [(str(x),eig.count(x)) for x in sorted(set(eig))])
    u=F(7,10)
    p=F(49,50)
    q=F(99,100)
    assert 2*u*u<1
    # Alice depolarizes two qubits together, so only the global identity survives replacement.
    M=[[R[i][j]*(1 if i==j==0 else p) for j in range(4)] for i in range(4)]
    c=[M[0][j]-u*sum(M[i][j] for i in range(1,4)) for j in range(4)]
    assert c[0]==1-p*u/3 and c[1]==c[3]==p*(1+u)/3
    eta=4*q*(1-q)**3
    prob=eta*c[0]/16
    score2=8*(c[1]/c[0])**2
    assert prob>0 and score2>4
    print("Werner",u,"live",p,"cap",q,"efficiency",eta,
          "joint success",prob,"CHSH squared",score2)

def robustness():
    for n,k in product(range(1,41),range(1,13)):
        margin=F(k,6)
        p=1-margin/(16*n)
        assert p**n>=1-margin/16
        assert (margin+6)*p**n-6>=margin/2>0
    print("positive margin stress cases",40*12)

if __name__=='__main__':
    channel()
    overlap_stress()
    finite_test()
    werner()
    robustness()
