"""High-gradient exclusion for any sector multiple point in the half-plane."""
from boxes import *
def forms(d,m=0):
    ids=[(l,i) for l in range(m,d+1) for i in range(0,1+(d-l)//2)]
    n=len(ids)
    A,Z=arb_mat(n,n),arb_mat(n,n)
    H=None
    for l in range(m,d+1):
        s=(d-l)//2+1
        h=inner_coords(l,s)
        D=arb_mat(s,s)
        for j in range(s):D[j,j]=l+2*j
        r=h*D*h.inv()
        v=arb_mat([[1]*s])*h.inv()
        b=r.transpose()*r-(v*r).transpose()*(v*r)/(v*v.transpose())[0,0]
        for i in range(s):
            for j in range(s):
                a=ids.index((l,i))
                t=l+2*i
                A[a,ids.index((l,j))]=b[i,j]+(t*(t+3) if i==j else 0)
        if H is not None:
            z=inner_coords(l,H.nrows())*H.inv()*(arb(l*l-m*m)/(4*l*l-1)).sqrt()
            for i in range(s):
                for j in range(H.nrows()):
                    a=ids.index((l,i)); b=ids.index((l-1,j))
                    Z[a,b]=Z[b,a]=z[i,j]
        H=h
    ind=[i for i,(l,j) in enumerate(ids) if l+2*j<d]
    X=arb_mat([[Z[i,j] for j in range(n)] for i in ind])
    Y=arb_mat([[int(i==j) for j in range(n)]for i in ind])
    return A,X,Y

def two_lower(M):
    n=M.nrows()
    h=np.array([[float(v.mid()) for v in row] for row in M.tolist()])
    l,V=np.linalg.eigh(h)
    C=arb_mat(V.tolist())
    G=C.transpose()*C
    H=C.transpose()*M*C
    # Rational shift proposals. Prove positivity on all columns, then on all but one.
    values=[]
    for r in (0,1):
        t=F(int(100*l[r])-2,100)
        assert 0<t<200
        B=H-G*rat(t)
        for i in range(r,n):
            assert B[i,i]>sum(abs(B[i,j]) for j in range(r,n) if i!=j)
        values.append(t)
    return sum(values)/2

def certify(m,cap=F(37,2),limit=F(240),c=625,steps=24):
    with ctx.workprec(350):
        A,X,Y=forms(12,m)
    samples=[]
    for j in range(steps+1):
        W=X-Y*rat(F(j,steps))
        samples.append(two_lower(A+(W.transpose()*W)*c))
    lower=min(samples)-F(c,4*steps**2)
    print('sector',m,'grid bound',min(samples),'interpolated',lower,flush=True)
    assert lower>cap and (lower-cap)**2*limit**2>c*c*cap
if __name__=='__main__':
    assert __debug__
    for m in (0,1,2):certify(m)
