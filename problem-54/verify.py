"""Exact finite checks and construction of a unit-ball equality example."""
from itertools import product, combinations, permutations
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
import json
import sympy as S

def cone():
    t = S.symbols('s')
    types = Counter()
    for d in set(permutations([2,0,0,0])) | set(permutations([-1,1,1,1])):
        edges = [(i,j) for i,j in combinations(range(4),2) if d[i]+d[j]]
        assert len(edges)==3
        for signs in product([-1,1],repeat=3):
            H = S.diag(*d)/2
            for (i,j),sign in zip(edges,signs):
                H[i,j] = H[j,i] = S.Rational(sign*(d[i]+d[j]),4)
            assert H.trace()==1
            key = tuple(sorted(int(2*x) for x,m in H.eigenvals().items() for _ in range(m)))
            assert key in ((-1,0,0,3),(-1,-1,2,2))
            types[key] += 1
            diff = (S.eye(4)+t*H).det()-((1+t)*(1-t/2))**2
            assert S.expand(diff) in (0,S.expand(t**3*(2-t)/4))
    assert sum(types.values())==64
    print('Trace-one candidates, spectra times two:',sorted(types.items()))
    assert (2*F(7,5)*F(4,5))**2 > 5
    assert S.expand((1-t/4)*(1+t)*(1-t/2)-1-t*(2-5*t+t**2)/8)==0
    D = (1+t)*(1-t/2)
    assert S.expand((1+t/4)**2-D-9*t**2/16)==0
    assert S.expand(2*D-t*S.diff(D,t))==2+t/2
    assert F(11,10)**2/(F(7,5)*F(4,5))==F(121,112)
    print('Determinant, endpoint and monotonicity identities passed')

def holes():
    # The eight even corners give four opposite pairs. Check the facet normals
    # in double-centered coordinates y=2(x-center). Each signed sum of axes
    # has either one entry of modulus two or four odd-parity signs.
    axes = [v for v in product([-1,1],repeat=4) if v[0]==1 and sum(x==1 for x in v)%2==0]
    for flip in [1,-1]:
        U = S.Matrix(axes)*S.diag(flip,1,1,1)/2
        assert U*U.T==S.eye(4)
        normals = {tuple(S.Matrix([v])*U) for v in product([-1,1],repeat=4)}
        expected = {v for v in product([-1,1],repeat=4) if (-1)**sum(x==1 for x in v)==-flip}
        expected |= {tuple((a if j==k else 0) for j in range(4)) for a in (-2,2) for k in range(4)}
        assert normals==expected
    print('Both cube parities: all 16 cross-polytope facet normals passed')

def planar():
    # F(n) = n*tan(pi/n)/(2*sqrt(3)).
    pi_low,rt_high = F(314159,100000),F(173206,100000)
    assert rt_high**2>3
    # Machin formula with alternating series, to keep the pi bound explicit.
    def atan_sum(q,n):
        return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
    assert 16*atan_sum(5,6)-4*atan_sum(239,3) > pi_low
    bounds = {3:F(3,2),4:F(115,100),5:F(1048,1000),6:F(1),7:F(97,100),8:F(95,100),9:F(9,10)}
    assert 4/rt_high/2 > bounds[4]
    rt5 = F(223607,100000)
    assert rt5**2>5 and 25*(5-2*rt5)>12*bounds[5]**2
    for n in [7,8]:
        x = pi_low/n
        assert n*(x+x**3/3+2*x**5/15)/(2*rt_high) > bounds[n]
    assert pi_low/(2*rt_high) > bounds[9]
    for n,f in bounds.items():
        target = F(6-n,30)
        if n<6:
            assert F(9,10)*(f-1)>target
        if n>6:
            assert f-1>=target   # n >= 9 uses strict F > 9/10
        assert f/2-F(121,252)>target
    print('Planar inequalities passed for n=3,...,8 and the n>=9 tail')

def example():
    # Columns are the horizontal basis. The last two coordinates are in
    # the triangular-lattice index-three sublattice, before rescaling.
    D = S.Matrix([[1,0,0,0],[-1,1,0,0],[0,-1,1,1],[0,0,-1,1]])
    K = S.Matrix([[1,-1],[1,2]])
    H = S.Matrix([[1,S.Rational(1,2)],[S.Rational(1,2),1]])
    gram = S.diag(2*D.T*D,2*K.T*H*K)
    shifts = [(S.zeros(4,1),S.zeros(2,1)),(S.eye(4)[:,0],S.eye(2)[:,0]),
              (S.ones(4,1)/2,S.eye(2)[:,1])]
    rows = []
    for u,v in shifts:
        x = (D.inv()*u).col_join(K.inv()*v)
        assert all((6*j).is_integer for j in x)
        rows.append([int(6*j)%6 for j in x])
    assert gram.det()==192*len(rows)**2
    assert [2*x%6 for x in rows[1]] not in rows
    obj = dict(format='periodic-gram-v1',gram=[list(map(int,r)) for r in gram.tolist()],
               gram_den=1,motif=rows,motif_den=6)
    print('Unit-ball control: 3 cosets, determinant',gram.det(),', not a lattice')
    return obj

if __name__=='__main__':
    import sys
    cone()
    holes()
    planar()
    obj = example()
    path = Path(__file__).parent/'submission'/'packing.json'
    if sys.argv[1:]==['--write']:
        path.write_text(json.dumps(obj,indent=2)+'\n')
    assert json.loads(path.read_text())==obj
    print('Reconstructed packing matches submission/packing.json')
