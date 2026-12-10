"""Replay exact certificates with Python and SymPy, without a numerical solver."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import sympy as s
from sympy.polys.domains import ZZ_I as Z
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring

from face_scalar import check as bernstein_check, numerators


def conjugate(x):
    return Z(x.x, -x.y)


def strictly_positive(h):
    # Fraction-free elimination on a Hermitian matrix. The pivots are its
    # leading principal determinants. The previous pivot divides exactly.
    n = len(h)
    assert all(h[i][j] == conjugate(h[j][i]) for i in range(n) for j in range(n))
    prev = 1
    for k in range(n):
        pivot = h[k][k]
        assert pivot.y == 0 and pivot.x > 0
        for i in range(k+1,n):
            for j in range(k+1,n):
                a = pivot*h[i][j]-h[i][k]*h[k][j]
                x,rx = divmod(a.x,prev)
                y,ry = divmod(a.y,prev)
                assert rx == ry == 0
                h[i][j] = Z(x,y)
        prev = pivot.x


def commutator(p):
    A = [[sum(p[3*i+b][3*j+b] for b in range(3)) for j in range(3)] for i in range(3)]
    B = [[sum(p[3*i+k][3*i+l] for i in range(3)) for l in range(3)] for k in range(3)]
    C = [[sum(p[3*i+k][3*j+l]*B[l][k] for k in range(3) for l in range(3))
          for j in range(3)] for i in range(3)]
    return [[sum(A[i][k]*C[k][j]-C[i][k]*A[k][j] for k in range(3))
             for j in range(3)] for i in range(3)]


def check_row(row,den):
    v = [[Z(*x) for x in line] for line in row["columns"]]
    assert len(v) == 9 and all(len(line) == 4 for line in v)
    cols = DomainMatrix(v,(9,4),Z)
    h = DomainMatrix([[conjugate(v[i][j]) for i in range(9)] for j in range(4)],(4,9),Z)
    adj,d = (h*cols).adj_det()
    assert d.y == 0 and d.x > 0
    mat = cols*adj*h
    assert mat*mat == mat.scalarmul(d)
    p = mat.to_list()
    assert sum(p[i][i] for i in range(9)) == 4*d
    assert any(x != Z.zero for line in commutator(p) for x in line)
    weights = row["coefficients"]
    assert all(len(line)==3 and sum(line)==den and min(line)>=0 for line in weights)
    assert all(weights[i][i]==0 for i in range(3))
    t = Fraction(row["t"])
    assert t >= Fraction(4,3)
    r = [[t.numerator*p[i][j]+(t.denominator*d if i==j else 0)
          for j in range(9)] for i in range(9)]
    for j,k in combinations(range(3),2):
        order = [(a,b) for b in (j,k) for a in range(3)]
        for pt in (False,True):
            block = []
            for a,b in order:
                line = []
                for c,e in order:
                    weight = weights[b][j+k-b] if b==e else den
                    u,vv = (e,b) if pt else (b,e)
                    line.append(weight*r[3*a+u][3*c+vv])
                block.append(line)
            strictly_positive(block)
    purities = []
    for alice in (True,False):
        local = [[sum(p[3*i+k][3*j+k] if alice else p[3*k+i][3*k+j]
                      for k in range(3)) for j in range(3)] for i in range(3)]
        tr_square = sum(local[i][j]*local[j][i] for i in range(3) for j in range(3))
        assert tr_square.y == 0
        purities.append(Fraction(int(tr_square.x),int(d.x)**2))
    return tuple(sorted(purities))


def identities():
    eye = s.eye(3)
    planes = []
    for i,j in combinations(range(3),2):
        for z in (1,-1,s.I,-s.I):
            u = eye[:,i]+z*eye[:,j]
            planes.append(eye-u*u.H/2)
    assert sum(planes,s.zeros(3))==8*eye
    for i in range(3):
        for j in range(3):
            unit = eye[:,i]*eye[:,j].T
            assert sum((q*unit*q for q in planes),s.zeros(3))==5*unit+unit.trace()*eye
    t,v,d,a = s.symbols("t v d a",real=True)
    phi = lambda x:16*x**2-8*x-9
    cross = 16*t*v-4*(t+v)-9
    actual = 8*(9+4*t+4*v+t*v*(4-d**2/2))-(9+4*t)*(9+4*v)
    assert s.expand(actual-cross+4*t*v*d**2)==0
    assert s.expand((9+4*t)*phi(v)-(9+4*v)*cross-160*v*(v-t))==0
    assert s.expand(cross**2-phi(t)*phi(v)-160*(v-t)**2)==0
    four = -5+t*(12-8*a)
    assert s.expand(four.subs(a,0)**2-15*phi(t)-(160-96*t**2))==0
    end = (1+s.sqrt(17))/4
    assert s.simplify(phi(end)-7)==0
    assert bool(end<s.sqrt(s.Rational(5,3))) and bool(end<s.Rational(4,3))
    threshold = (5/end-s.Rational(5,2))/8
    assert s.simplify(threshold-(5*s.sqrt(17)-15)/32)==0
    norms = {}
    for v0 in (s.Rational(4,3),s.Rational(3,2),2,4):
        radius = s.sqrt((cross.subs({t:end,v:v0})-s.sqrt(7*phi(v0)))/(4*end*v0))
        norms[str(v0)] = float(radius)
    e = [eye[:,i] for i in range(3)]
    pairs = [(e[0],e[0]-e[1]),(e[0]-e[1],e[2]),(e[2],e[1]-e[2]),
             (e[1]-e[2],e[0]),(s.ones(3,1),s.ones(3,1))]
    vv = [s.kronecker_product(x,y) for x,y in pairs]
    gram = s.Matrix.hstack(*vv)
    assert (gram.H*gram).is_diagonal()
    tiles = s.eye(9)-sum((z*z.H/(z.H*z)[0] for z in vv),s.zeros(9))
    assert tiles**2==tiles and s.Matrix(commutator(tiles.tolist())).norm()==s.Rational(5,36)
    idx = [0,1,4,6,8]
    vec = s.zeros(9,1)
    for i,c in zip(idx,[1,1,3,3*s.I,1]):
        vec[i]=c
    core = s.diag(*(int(i in idx) for i in range(9)))-vec*vec.H/21
    assert core**2==core and core.trace()==4
    pt = s.Matrix(9,9,lambda i,j:core[3*(i//3)+j%3,3*(j//3)+i%3])
    z = s.eye(9)[:,3]+s.I*s.eye(9)[:,7]
    assert (z.H*pt*z)[0]/2 == -s.Rational(3,7)
    assert any(x!=0 for line in commutator(core.tolist()) for x in line)
    return {"eta2_threshold":float(threshold),"projector_radii":norms,
            "Tiles_full_state_trace_radius":float(9*(1-end/4)/((9+4*end)*12))}


def polynomial_crosscheck():
    # Build the unscaled formula independently in SymPy's number-field
    # arithmetic and compare every monomial to the integer replay.
    field = s.QQ.algebraic_field(s.sqrt(17))
    rr,s1,s2,u,b = ring("s1,s2,u,b",field)
    omega = rr(field.from_sympy((1+s.sqrt(17))/2))
    half = rr(field.from_sympy(s.Rational(1,2)))
    t = omega*half
    k = t*half
    h1,h2 = (1+s1)*half,(1+s2)*half
    z1,z2 = u*b,u*(1-b)
    a1,a2 = 1+t*h1,1+t*h2
    b1,b2 = 1+t*(1-h1),1+t*(1-h2)
    w1,w2 = h1*(1-h1)*(1-z1), h2*(1-h2)*(1-z2)
    den = (1+t)*b1*b2
    cap = (1-z1-z2)*b1*b2+(1+t)*(z1*b2+z2*b1)
    e = h1*(1-h1)*z1*a2+h2*(1-h2)*z2*a1
    g = (1-k*k)*(den*a1*a2-t*t*cap*e)-t*t*cap*a1*a2*(w1+w2)
    f = g*g-(2*k*t*t*cap*a1*a2)**2*w1*w2
    for got,expected in zip(numerators(),(2**19*g,2**38*f)):
        assert got.keys()==expected.keys()
        for exponent,(x,y) in got.items():
            assert expected[exponent]==(rr(x)+y*omega).get((0,0,0,0),field.zero)
    return [len(g),len(f)]


def sharp_examples():
    eye = s.eye(9)
    a,b = (3*eye[:,2]+4*eye[:,6])/5,(4*eye[:,5]+3*eye[:,7])/5
    bell = (3*eye[:,0]+4*eye[:,1]-4*eye[:,3]+3*eye[:,4])/(5*s.sqrt(2))
    singlet = (eye[:,1]-eye[:,3])/s.sqrt(2)
    corner = eye[:,8]*eye[:,8].T
    single = s.diag(*(int(i in (2,5,6,7)) for i in range(9)))
    for extra in (a*a.T+b*b.T+corner,single-a*a.T):
        p = bell*bell.T+extra
        assert p*p==p and p.trace()==4
        assert any(x!=0 for line in commutator(p.tolist()) for x in line)
    t = s.symbols("t",real=True)
    anti = [(eye[:,3*i+j]-eye[:,3*j+i])/s.sqrt(2) for i,j in combinations(range(3),2)]
    w = (eye[:,2]+eye[:,6])/s.sqrt(2)
    def pt(mat):
        return s.Matrix(9,9,lambda i,j:mat[3*(i//3)+j%3,3*(j//3)+i%3])
    pos = pt(eye+t*(sum((v*v.T for v in anti),s.zeros(9))+corner))
    basis = s.Matrix.hstack((eye[:,0]+eye[:,4])/s.sqrt(2),eye[:,8])
    assert s.expand((basis.T*pos*basis).det()-(1+t/2-t*t))==0
    neg = pt(eye+t*(singlet*singlet.T+single-w*w.T)).extract([0,4,8],[0,4,8])
    assert neg == s.Matrix([[1,-t/2,-t/2],[-t/2,1,0],[-t/2,0,1]])
    return True


if __name__=="__main__":
    data = json.loads(Path(__file__).with_name("certificates.json").read_text())
    counts = Counter()
    distinct = set()
    local_orbits = set()
    for row in data["records"]:
        assert row["id"] not in distinct
        distinct.add(row["id"])
        pair = check_row(row,data["denominator"])
        assert pair not in local_orbits
        local_orbits.add(pair)
        counts[row["t"]] += 1
    assert counts=={"2":235,"3/2":8,"4/3":5}
    print(json.dumps({"sympy":s.__version__,"arithmetic":"exact",
                      "verified_projectors":sum(counts.values()),"at_t":counts,
                      "distinct_local_orbits":len(local_orbits),
                      "supporting_identities":identities(),"sharp_examples":sharp_examples(),
                      "number_field_crosscheck_monomials":polynomial_crosscheck(),
                      "all_mixed_corners":bernstein_check()},indent=2))
