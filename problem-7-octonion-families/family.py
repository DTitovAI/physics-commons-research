"""Exact rank test for three independent angle invariants in the octonion construction."""
from certify import Q,prod,tr,add,scale,eye,table,quat,norm,eval_system,approximate_inverse,Path,json
PAIRS=[(2,6),(0,1),(0,3)]

def gram(x):
    R=quat(x[:3],False)
    L=quat(x[3:6],True)
    d=[]
    for e in (1,-1):
        real=add(eye(4,Q**2),scale(e,prod(R,L)),-1)
        imag=scale(Q,add(R,scale(e,L)))
        d+=list(zip(tr(real),tr(imag)))
    def dot(a,b):
        return sum(i*j for i,j in zip(a,b))
    out=[]
    for i,j in PAIRS:
        a,b=d[i]
        c,f=d[j]
        re=dot(a,c)+dot(b,f)
        im=dot(a,f)-dot(b,c)
        num=re**2+im**2
        den=(dot(a,a)+dot(b,b))*(dot(c,c)+dot(f,f))
        out.append((num,den))
    return out

def slope(vals):
    # centered nine-point formula times 840, for degree at most eight
    return sum(c*v for c,v in zip([3,-32,168,-672,0,672,-168,32,-3],vals))

def main():
    x=json.loads(Path(__file__).with_name('center.json').read_text())
    assert len(x)==95
    # Matrices have common denominator Q^7, except the last three rows.
    M=[r for r in eval_system(x)[2]]
    from certify import construction,residual,VARS
    S=[x[i:i+8] for i in range(31,95,8)]
    J=eval_system(x)[1]
    inserted=[residual(construction(x,k),S) for k in (7,18,23)]
    cols=list(tr(J))
    for j,col in zip((7,18,23),inserted):
        cols.insert(j,col)
    rows=[list(r) for r in tr(cols)]
    assert len(cols)==95
    center=gram(x)
    angles=[[0]*95 for _ in PAIRS]
    for j in range(6):
        samples=[]
        for a in range(-4,5):
            y=x[:]
            y[j]+=a*Q
            samples.append(gram(y))
        for k,(n,d) in enumerate(center):
            assert d>0
            dn,dd=(slope(t) for t in zip(*(v[k] for v in samples)))
            assert dn%840==dd%840==0
            angles[k][j]=(d*dn-n*dd)//840
    # W = D grad N - N grad D in units Q^-16.
    rows.extend(angles)
    assert len(rows)==95 and all(len(r)==95 for r in rows)
    # Unify denominators to Q^16. Decimal inverse is just a proposal.
    A=[([v*Q**9 for v in row] if i<92 else row) for i,row in enumerate(rows)]
    from decimal import Decimal,localcontext
    # approximate_inverse assumes denominator Q^7. Rounding may only
    # affect the proposal. The integer check uses the original A.
    B=approximate_inverse([[v//Q**9 for v in row] for row in A])
    defect=norm(add(eye(95,Q**17),prod(B,A),-1))
    assert 4*defect<Q**17
    lipschitz=max(42*65552*16**5,2*8*15*(2**20)**2)
    assert 4*norm(B)*lipschitz<Q*10**36
    print('extended square matrix size',len(A))
    print('preconditioner norm below',norm(B)//Q+1)
    print('independent invariant pairs',PAIRS)
    print('invariant values at center, scaled by 10^9 and rounded down', [n*10**9//d for n,d in center])
    print('defect and perturbation both below 1/4')
if __name__=='__main__':main()
