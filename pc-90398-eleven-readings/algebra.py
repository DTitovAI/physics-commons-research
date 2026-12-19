"""Two exact checks of the polynomial implication. No input files other than moments.py."""
from moments import *
M=forms()
alpha=s.Rational(21087,25327)
beta=(-788029*A+2014920*U)/67842
Z,J=s.symbols("Z J")
rels=(A*H-2*V*L+B*R, A*T-2*V*H+B*L, 6*(R*H-L**2)+A*(A*B-V**2),
      3*(R*T-L*H)+V*(A*B-V**2), 6*(L*T-H**2)+B*(A*B-V**2))

def direct():
    # Independent of signs and the interpolation grid in moments.py.
    # Multiply every [136] center by 46 and sum all 24 signed powers.
    x,y,b,c,d=s.symbols("x y b c d")
    variables=x,y,b,c,d
    poly=lambda expr:s.Poly(expr,*variables,domain=s.QQ)
    p=[x,y,-x-y]
    q=[b,c,d]
    mean=sum(a*a for a in q)/3
    centered=[a*a-mean for a in q]
    subs=dict(zip(gens,evals(p,centered)))
    subs.update({U:mean,W:b*c*d})
    assert poly((T-3*W**2+3*U**3-3*U*B/2).xreplace(subs)).is_zero
    for eq in rels:assert poly(eq.xreplace(subs)).is_zero
    accum={k:poly(0) for k in M}
    for a in permutations((1,3,6)):
        for i,j in product((-1,1),repeat=2):
            e=(i,j,i*j)
            shift=poly(sum(a[l]*a[l]*p[l]+(18//a[l])*e[l]*q[l] for l in range(3)))
            power=shift
            for k in range(2,10):
                power*=shift
                accum[k]+=power
    for k,v in M.items():
        assert poly((24*v).xreplace(subs))==accum[k]
    print('Direct 24-center polynomial expansion verified for orders 2 through 9.')
    print('Five polar identities and the signed-product identity verified in five independent entries.')

def split(f,odd):
    p=s.Poly(f.xreplace({V:V+Z,R:R+alpha*Z,H:H+beta*Z}),Z)
    return s.expand(sum(c*J**(j//2) for (j,),c in p.terms() if j%2==odd))
def projective(eqs,label):
    eqs=[s.expand(e) for e in eqs if e!=0]
    assert all(e.free_symbols<={A,U} for e in eqs)
    degrees=[s.Poly(e,A,U).total_degree() for e in eqs]
    assert all(i+j==d for e,d in zip(eqs,degrees) for i,j in s.Poly(e,A,U).monoms())
    for w,t in [(A,U),(U,A)]:
        polys=[s.Poly(e.subs(t,1),w,domain=s.QQ) for e in eqs]
        g=polys[0]
        for p in polys[1:]:g=g.gcd(p)
        assert g.degree()==0
        # A separate modular test on the normalized primitive integers.
        mods=[s.Poly(p.clear_denoms(convert=True)[1].primitive()[1].as_expr(),w,modulus=10007) for p in polys]
        assert all(f.degree()==g0.degree() for f,g0 in zip(mods,polys))
        gm=mods[0]
        for p in mods[1:]:gm=gm.gcd(p)
        assert gm.degree()==0
    print(label, 'degrees',degrees,'gcd 1 in both charts over Q and mod 10007')
def eliminate():
    assert s.expand(M[2]-1009*A/3-369*U)==0
    assert s.expand(M[3]-25327*R/3+7029*V-1944*W)==0
    assert s.expand(M[4]-1018081*A**2/6-744642*A*U-20547*B+97974*L-195777*U**2)==0
    assert s.expand(M[5]-(127774715*A/18+31152210*U)*R+(11820435*A+10825110*U)*V+508815*H-(6538320*A+2391120*U)*W)==0
    for k in (2,3,4,5):assert split(M[k],1)==0
    assert M[2].coeff(A)!=0 and M[3].coeff(R)!=0 and M[4].coeff(L)!=0 and M[5].coeff(H)!=0
    odd=lambda f:split(f,1)
    even=lambda f:split(f,0)
    s1,s2,s3,s4,s5=map(odd,rels)
    m6,m7,m8,m9=[odd(M[k]) for k in range(6,10)]
    rules=[(T,3*W**2-3*U**3+3*U*B/2)]
    def sub(f):
        for x,v in rules:f=f.subs(x,v)
        return s.expand(f)
    for f,x in ((s1,L),(m7,B),(s2,H),(m6,R),(s4,J)):
        f=sub(f)
        assert f.coeff(x).is_Rational and f.coeff(x)!=0 and f.diff(x,2)==0
        rules.append((x,-f.subs(x,0)/f.coeff(x)))
        assert sub(f)==0
    for expr in (L-(A*beta+B*alpha)/2,H+beta*V,
                 R+15*(55205678519*V-34180508736*W)/1304981366749,
                 J-3*(alpha*T-beta*L)-A*B+3*V**2):
        assert sub(expr)==0
    print('Printed low moments and midpoint substitutions verified.')
    print('Constant pivots verified for L, B, H, R and J.')
    rows=list(map(sub,(s3,s5,m8)))
    mat=s.Matrix([[f.coeff(x) for x in (V,W)] for f in rows])
    assert all(s.expand(x)==0 for x in mat*s.Matrix([V,W])-s.Matrix(rows))
    minors=[mat.extract(i,[0,1]).det() for i in [(0,1),(0,2),(1,2)]]
    projective(minors,'Row minors')
    last=[sub(f).subs({V:0,W:0}) for f in (even(rels[1]),m9)]
    assert s.Poly(last[0],A,U).total_degree()==4
    projective(last,'Final pair')
    print('Control without order nine leaves a nonconstant homogeneous quartic in the last test.')
if __name__=='__main__':
    direct()
    eliminate()
