"""Exact, finite checks of the character transitions. No third-party dependencies."""
from itertools import product

O=(0,0)
def plus(x,y):
    return (x[0]+y[0],x[1]+y[1])
def neg(x):
    return (-x[0],-x[1])
def A(v,n=1):
    a,b=v
    for _ in range(abs(n)):
        a,b=(2*a+b,a+b) if n>0 else (a-b,2*b-a)
    return a,b
def clean(x):
    return tuple(x[:next((i for i in range(len(x),0,-1) if x[i-1]!=O),0)])
def step(state,branch):
    # One nonzero output Fourier integral at v, equal to input character p.
    if state is None:
        return None
    p,v=state
    if branch=='B':
        if len(v)>1:
            return None
        w=A(v[0],-1)
        out=[O]+list(p)+[O,O]
        for i in (1,2):
            out[i]=plus(out[i],A(w,2))
        return clean(out),(w,)
    if len(p)>2:
        return None
    p0,p1=(p+(O,O))[:2]
    w=neg(A(p1,-1))
    t=A(plus(p0,neg(p1)))
    return clean([O,t,t]),(w,)+v
def go(state,word):
    for letter in word:
        state=step(state,letter)
    return state
def main():
    k=(1,0)
    b=[plus(A(v,2),A(v,3)) for v in (k,(0,1))]
    assert b[0][0]*b[1][1]-b[0][1]*b[1][0]==5
    # The integration coefficient need not permute a grid of order five.
    for p in [2,3,5,7]:
        image={tuple(z%p for z in plus(A(v,2),A(v,3))) for v in product(range(p),repeat=2)}
        assert len(image)==(5 if p==5 else p*p)
    print("Haar coefficient determinant 5. Grid of order 5 is exceptional.")
    witness=((neg(plus(A(k,2),A(k,3))),neg(A(k,3))),(A(k,2),))
    assert go(witness,'BBC') is not None and go(witness,'BBBC') is None
    assert go(((O,O,k),(O,k)),'B') is None and go(((O,O,k),(O,k)),'C') is None
    atoms=[witness]
    for p0,p1,p2,w in product((O,k,(0,1),(-1,2)),repeat=4):
        for v in [(w,),(w,k)]:
            if clean(v):
                atoms.append((clean((p0,p1,p2)),v))
    for e in atoms:
        assert go(e,'CB') is None and go(e,'BBBC') is None
        for n in range(3,10):
            terms=[go(e,s) for s in product('BC',repeat=n)]
            assert sum(t is not None for t in terms)<=4
            projected=[t for t in terms if t is not None and len(t[1])<=n-2]
            only=go(e,'B'*n)
            assert projected==([] if only is None else [only])
    print("atoms",len(atoms),"powers 3..9. BC=0, CB^3=0, CB^2 witness, finite projections OK")
    # Independent check of the accumulated phase in (1).
    a=[(j*j-3,2*j+1) for j in range(17)]
    for n in range(1,14):
        x=(7,-2)
        y=x
        for j in range(n,0,-1):
            y=A(plus(y,A(plus(a[j],a[j+1]))))
        rhs=A(x,n)
        for j in range(1,n+1):
            rhs=plus(rhs,A(plus(a[j],a[j+1]),j+1))
        assert y==rhs
    print("Direct affine composition and displacement sum agree for n=1..13")
if __name__=='__main__':
    main()
