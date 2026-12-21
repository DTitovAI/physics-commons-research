"""Exact checks of some algebraic steps, no numerical claim about infinite limits."""
from fractions import Fraction as F

def norm2(v):
    return sum(int(z.real)**2+int(z.imag)**2 for z in v)
def apply(v,p):
    # antiunitary involutions in permuted real bases
    return [v[i].conjugate() for i in p]
def polygon(L):
    # vertices 0,...,L, normalized sum on the first L
    p2=list(range(L+1))
    p3=list(range(L+1))
    for k in range(L):
        p=p3 if k%2==0 else p2
        p[k],p[k+1]=k+1,k
    v=[1]*L+[0]
    numbers=[]
    for p in (p2,p3):
        assert [p[p[i]] for i in range(L+1)]==list(range(L+1))
        y=apply(v,p)
        d=F(norm2([x-z for x,z in zip(v,y)]),L)
        numbers.append(d)
        assert d<=F(4,L)
    assert sorted(numbers)==[0,F(2,L)]
    # pair descent for arbitrary two positive indices, use an extended chain
    for a0 in range(L):
        for b0 in range(a0+1,L):
            a,b=a0,b0
            while a:
                b+=-1 if a%2==b%2 else 1
                a-=1
            assert 0<b<=2*L
    return numbers

def weights():
    # Equal-measure cells. Some sectors have zero incident variance.
    profiles=[[4,0,0,0],[2,2,0,0],[0,0,4,0]]
    for s in [1,2,3]:
        D=[sum(p[i] for p in profiles[:s]) for i in range(4)]
        assert sum(F(x,4*s) for x in D)==1
        for i,x in enumerate(D):
            if x:assert sum(F(p[i],x) for p in profiles[:s])==1
        print('incoming',s,'D',D,'mean correction energy 1')
def two_projections():
    c=F(1,4)
    # P+Q for two lines with cosine c has trace 2 and determinant 1-c^2
    for root in [1-c,1+c]:
        assert root*root-2*root+1-c*c==0
    assert 2*(1+c)<3
    print('overlap',c,'sum eigenvalues',1-c,1+c,'conjugation obstruction gap',3-2*(1+c))
if __name__=='__main__':
    weights()
    two_projections()
    for L in [1,2,3,4,7,8,63,64,127]:
        v=polygon(L)
        print('chain',L,'squared residuals',*(str(d) for d in v))
    for k in range(301):
        B=F(k,200)
        assert F(4,3)*B*B-2*B+F(3,4)==(4*B-3)**2/12
    print('equalizer square identity on rational grid OK')
