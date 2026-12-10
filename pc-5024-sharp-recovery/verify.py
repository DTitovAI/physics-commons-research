"""Independent finite optical controls and direct rational Maxwell solves."""
from itertools import product
import json
import sympy as sp
from sympy.polys.domains import QQ, QQ_I
from sympy.polys.matrices import DomainMatrix


def check_multiports():
    # A real partial isometry with three illuminated ports, and one with six.
    directions = sp.Matrix([[1,1,0],[1,-1,0],[1,0,1],[1,0,-1],[0,1,1],[0,1,-1]])
    cuboct = directions * directions.T / 4
    trine = sp.eye(3) - sp.ones(3)/3
    result = {}
    for name,projector in [("trine",trine),("six_axes",cuboct)]:
        n = projector.rows
        rank = projector.rank()
        assert projector.T == projector and projector**2 == projector
        vector_feasible = sp.Rational(n,rank)*projector
        assert vector_feasible.diagonal() == sp.ones(1,n)
        assert sp.trace(projector*vector_feasible)/n == 1
        # The identity is a normalized dual upper bound since I - projector is a projection.
        signs = list(product((-1,1),repeat=n))
        powers = [(sp.Matrix(s).T * projector * sp.Matrix(s))[0]/n for s in signs]
        result[name] = {"physical":str(max(powers)), "relaxation":"1", "patterns":len(signs)}
    assert result["trine"]["physical"]=="8/9"
    # Four equally spaced undirected axes in the plane.
    angles=[sp.pi*j/4 for j in range(4)]
    planar=sp.Matrix([[sp.cos(a-b)/2 for b in angles] for a in angles])
    assert sp.simplify(planar*planar-planar)==sp.zeros(4)
    values={sp.simplify((sp.Matrix(s).T*planar*sp.Matrix(s))[0]/4) for s in product((-1,1),repeat=4)}
    exact=(2+sp.sqrt(2))/4
    assert exact in values and all(sp.simplify(exact-v).is_nonnegative for v in values)
    result["four_planar_axes"]={"physical":"(2+sqrt(2))/4","relaxation":"1","patterns":16}
    # Boundary law for a unit incident field with normalized purely imaginary admittance.
    for sign in (-1,1):
        e=2/(1+sp.I*sign)
        assert sp.simplify((e-1) + sp.I*sign)==0
    return result

def independent_slab_checks():
    # Direct complex-rational solution of seven simultaneous field equations.
    # No continuants, transition polynomial or prescribed optimizing mask is used to solve them.
    q=QQ_I.dtype(QQ(63,65),QQ(16,65))
    s=QQ_I.dtype(QQ(0),QQ(-32,65))
    a=QQ_I.convert(QQ(4,65))
    minus_one=QQ_I.convert(-1)
    source=DomainMatrix([[s]]+[[QQ_I.zero] for _ in range(6)],(7,1),QQ_I)
    tests=[("2",120),("3",60),("17/5",56),("4",28),("21/5",14),("5",7),("6",99)]
    checked=[]
    for contrast,sharp in tests:
        perm=QQ.convert(sp.Rational(contrast))
        values=[]
        for mask in range(128):
            rows=[]
            for j in range(7):
                eps=QQ_I.dtype(perm if mask & (1<<j) else QQ.one, QQ(1,20))
                diag=QQ_I.convert(2)-a*eps-(q if j in (0,6) else QQ_I.zero)
                rows.append([diag if k==j else minus_one if abs(k-j)==1 else QQ_I.zero for k in range(7)])
            m=DomainMatrix(rows,(7,7),QQ_I)
            e=(m.inv()*source).to_list()[0][0]
            refl=e-QQ_I.one
            values.append(refl.x*refl.x+refl.y*refl.y)
        winners=[i for i,v in enumerate(values) if v==max(values)]
        assert winners==[sharp],(contrast,winners)
        checked.append({"permittivity":contrast,"unique_mask":sharp})
    return checked

if __name__=="__main__":
    print(json.dumps({"multiports":check_multiports(),
                      "independent_direct_slab_solves":7*128,
                      "slab_controls":independent_slab_checks()},indent=2))
