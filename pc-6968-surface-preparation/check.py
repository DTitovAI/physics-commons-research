"""Small algebraic controls for the pressure and surface tests. Python 3 + NumPy."""
from itertools import combinations,product
from math import exp, isclose, log, cosh
from fractions import Fraction as F
import numpy as np

def switching():
    # The small M cases avoid saturation so both switch sectors are visible.
    count=0
    for M,beta in product((.5,3.,100000.),(0.,1e-6,.4,4.)):
        for s,sp,t in product((-1,1),repeat=3):
            V=2*s+.5*s*sp*t
            direct=0.
            for z in (-1,1):
                H=-s-M*z+s*z-.5*((1-z)/2)*s*sp*t
                assert H==-M*z-(1-z)*V/2
                direct+=exp(-beta*(H+M))
            q=exp(-2*M*beta)
            reduced=(1+q)*(1+q/(1+q)*(exp(beta*V)-1))
            assert isclose(direct,reduced,rel_tol=1e-12)
            count+=1
    delta=F(1,501)
    rho=F(1,10000)
    assert F(3,2*100000-3)<rho
    assert (1-delta)**(-501)<3
    assert 3*rho/(1-12*500*rho)==F(3,4000)<delta
    # Erasing a negative top check in the least favorable field.
    for s,t,w in product((-1,1),(-1,1),(0,1)):
        field=1+.5*w*s*t
        assert exp(-2*4*field)<=exp(-4)
    print('Switch trace identities:',count,' polymer constants and removal ratios OK')

def basis(cols):
    B={}
    for i,x in enumerate(cols):
        y=1<<i
        while x:
            k=x.bit_length()-1
            if k not in B:
                B[k]=(x,y)
                break
            a,b=B[k]
            x^=a
            y^=b
    def solve(x):
        y=0
        while x:
            k=x.bit_length()-1
            if k not in B:return None
            a,b=B[k]
            x^=a
            y^=b
        return y
    return len(B),solve

def xor_sum(cells):
    z=0
    for a in cells:z^=a
    return z

def dot(x,y):return (x&y).bit_count()%2

def torus(L):
    # Build the cubical boundary matrices over F_2. All directions zero based.
    cells={k:[(x,a) for x in product(range(L),repeat=4)
              for a in combinations(range(4),k)] for k in range(5)}
    ix={k:{v:i for i,v in enumerate(c)} for k,c in cells.items()}
    def bd(k,cell):
        x,a=cell
        z=0
        for i in a:
            b=tuple(j for j in a if j!=i)
            y=list(x)
            y[i]=(y[i]+1)%L
            z^=1<<ix[k-1][x,b]
            z^=1<<ix[k-1][tuple(y),b]
        return z
    d={k:[bd(k,c) for c in cells[k]] for k in range(1,5)}
    def transpose(cols,n):
        rows=[0]*n
        for j,col in enumerate(cols):
            while col:
                i=(col&-col).bit_length()-1
                rows[i]|=1<<j
                col&=col-1
        return rows
    def apply(columns,vector):
        return xor_sum(x for i,x in enumerate(columns) if (vector>>i)&1)
    for k in range(2,5):
        assert all(apply(d[k-1],c)==0 for c in d[k])
    A=transpose(d[2],len(cells[1]))
    B=d[3]
    assert all(x.bit_count()==6 for x in A+B)
    assert all(dot(a,b)==0 for a in A for b in B)
    sx=d[2]
    sz=transpose(B,len(cells[2]))
    rank_a,fill_a=basis(sx)
    rank_b,fill_b=basis(sz)
    assert rank_a==rank_b==3*(L**4-1)
    assert len(cells[2])-rank_a-rank_b==6
    def membranes(x_side,h):
        return xor_sum(1<<i for i,(x,a) in enumerate(cells[2])
                       if a==(0,1) and (x[:2] if x_side else x[2:])==(h,0))
    Z=[membranes(False,h) for h in (0,L//2)]
    X=[membranes(True,h) for h in (0,L//2)]
    assert all(dot(x,z)==1 for x in X for z in Z)
    assert all(dot(a,z)==0 for a in A for z in Z)
    assert all(dot(b,x)==0 for b in B for x in X)
    # A translate-pair product is a product of checks.
    tests=0
    rng=np.random.default_rng(6968+L)
    for reps,rows,syn,fill in ((X,A,sx,fill_a),(Z,B,sz,fill_b)):
        diff=reps[0]^reps[1]
        _,coeff=basis(rows)
        group=coeff(diff)
        assert group is not None and coeff(reps[0]) is None
        for _ in range(40):
            errors=int.from_bytes(rng.bytes((len(syn)+7)//8),"little")&((1<<len(syn))-1)
            syndrome=apply(syn,errors)
            correction=fill(syndrome)
            assert correction is not None and apply(syn,correction)==syndrome
            assert dot(syndrome,group)==dot(diff,correction)==dot(diff,errors)
            tests+=1
    # A winding loop alone is not an admissible removal.
    def loop(y):
        return xor_sum(1<<ix[1][(x,y,0,0),(0,)] for x in range(L))
    assert fill_a(loop(0)) is None and fill_a(loop(1)) is None
    assert fill_a(loop(0)^loop(1)) is not None
    print(f'L={L}: {len(cells[2])} plaquettes, check ranks {rank_a},{rank_b}, 6 logical qubits, {tests} dressing parities OK')

def readout():
    X=np.array([[0,1],[1,0]])
    Z=np.diag([1,-1])
    test=(2*np.eye(4)+np.kron(X,X)+np.kron(Z,Z))/4
    bell=np.array([1.,0,0,1])/np.sqrt(2)
    assert isclose(bell@test@bell,1)
    corr=np.diag([.5,0,0,.5])
    assert np.trace(corr@test)==.75
    # Averaged one-site means vanish, but the pair correlation survives.
    assert np.trace(corr@np.kron(Z,np.eye(2)))==0
    assert np.trace(corr@np.kron(Z,Z))==1
    rng=np.random.default_rng(14)
    for _ in range(256):
        x=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
        v=np.kron(x[0],x[1])
        v/=np.linalg.norm(v)
        assert (v.conj()@test@v).real<=.75+1e-12
    assert F(3,4)**32<F(1,9000)
    q=8*exp(-4)
    L=32768
    b=L**4*q**(L//128)/(1-q)
    xi=2*(b+b/(1-b))
    assert L*xi<1e-180 and L/2-2*(5*(L//128)+10)>L/3
    print('Single pair classical saturation 0.75, Bell pass 1.00; 32 separated tests: classical pass <= %.9f'%(.75**32))
    print('At L=32768, log10(L xi_L) = %.2f'%(log(L*xi)/log(10)))

if __name__=='__main__':
    switching()
    torus(2)
    torus(3)
    readout()
