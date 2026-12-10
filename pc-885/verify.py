"""Check an exact qutrit example and compare adaptive hidden paths with Born paths."""
import json
import numpy as np
import sympy as sp


def exact_qutrit():
    p = sp.Matrix([1, 0, 0])
    q = sp.Matrix([sp.Rational(4, 5), sp.Rational(3, 5), 0])
    v = sp.Matrix([2/sp.sqrt(5), 2/(3*sp.sqrt(5)), sp.Rational(1, 3)])
    assert v.dot(v) == 1
    proj = sp.eye(3) - v*v.T
    pos = sp.Matrix([2, -1, 0])
    helstrom = pos*pos.T / 5
    outcomes = []
    for name, measurement in [('orthogonalizing', proj), ('Helstrom', helstrom)]:
        row = []
        for mat in [measurement, sp.eye(3)-measurement]:
            a, b = mat*p, mat*q
            aa, bb, ab = a.dot(a), b.dot(b), a.dot(b)
            cap = sp.simplify((aa+bb-sp.sqrt((aa+bb)**2-4*ab**2))/2)
            row.append(tuple(map(sp.simplify, (aa, bb, ab, cap))))
        outcomes.append((name, row))
    assert outcomes[0][1] == [(sp.Rational(1,5), sp.Rational(1,5), 0, 0),
                              (sp.Rational(4,5), sp.Rational(4,5), sp.Rational(4,5), sp.Rational(4,5))]
    assert [z[3] for z in outcomes[1][1]] == [sp.Rational(1,5)]*2
    assert sp.simplify(1-sp.sqrt(1-p.dot(q)**2)) == sp.Rational(2,5)
    h0,d=sp.Rational(2,5),3
    radius=h0/(4*(d+1))
    assert (h0-2*radius)/(2*d)>radius
    assert (h0-2*radius)*radius**(4*(d-1))/2 == sp.Rational(7,40**9)
    return {k: [list(map(str, row)) for row in rows] for k, rows in outcomes}


def rank_one_reset():
    """Postselect the first basis ray, reprepare its hidden law, then discriminate."""
    p = sp.Matrix([1, 0, 0])
    q = sp.Matrix([sp.Rational(4, 5), sp.Rational(3, 5), 0])
    postselection = p * p.T
    v = sp.Matrix([2, -1, 0])
    effect = v * v.T / 5
    shared = sp.Rational(2, 5)
    # The two Helstrom outcomes each receive shared mass 1/5.
    outcomes = (effect, sp.eye(3) - effect)
    canonical_probabilities = []
    for outcome in outcomes:
        common_response = sp.Rational(1, 5) / shared
        left_response = (p.dot(outcome * p) - sp.Rational(1, 5)) / (1 - shared)
        canonical_probabilities.append(shared * common_response + (1 - shared) * left_response)
    joint = []
    for state in (p, q):
        first = state.dot(postselection * state)
        observed = [first * probability for probability in canonical_probabilities]
        born = [(outcome * postselection * state).norm() ** 2 for outcome in outcomes]
        assert observed == born
        joint.append(list(map(str, observed)))
    return joint


def tr(x):
    return float(x.trace().real)


def capacity(a, b):
    norm = np.abs(np.linalg.eigvalsh(a-b)).sum()
    h = (tr(a)+tr(b)-norm)/2
    assert -5e-13 <= h <= min(tr(a), tr(b)) + 5e-13
    return min(max(h, 0.0), tr(a), tr(b))


def unitary(n, rng):
    g = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
    return np.linalg.qr(g)[0]


def instrument(d, kind, rng):
    if kind == 0:
        basis = unitary(d, rng)
        p = basis[:, :2] @ basis[:, :2].conj().T
        return [[p], [np.eye(d)-p]]
    # The isometry includes both the outcome and an unobserved Kraus index.
    iso = unitary(4*d, rng)[:, :d].reshape(4, d, d)
    return [[iso[0], iso[1]], [iso[2], iso[3]]]


def children(tup, measurement):
    a, b, s = tup
    def apply(ops, state):
        return sum(k @ state @ k.conj().T for k in ops)
    pairs = [(apply(ops, a), apply(ops, b)) for ops in measurement]
    caps = [capacity(x,y) for x,y in pairs]
    assert sum(caps) + 2e-12 >= s
    return [(x, y, s*c/sum(caps) if sum(caps)>0 else 0.) for (x,y), c in zip(pairs,caps)]


def masses(tup):
    a,b,s = tup
    return np.array([s, tr(a)-s, tr(b)-s])


def adaptive_tree(d, seed, depth):
    rng = np.random.default_rng(seed)
    u = unitary(d, rng)
    p, q = u[:,0], (4*u[:,0]+3*u[:,1])/5
    a, b = np.outer(p,p.conj()), np.outer(q,q.conj())
    start = (a,b,capacity(a,b))
    # Separately track each preparation's distribution on the three tags.
    hidden = np.array([[start[2],1-start[2],0.], [start[2],0.,1-start[2]]])
    max_error = 0.
    leaves = 0
    total = np.zeros(2)
    def visit(tup, distribution, effects, level):
        nonlocal max_error, leaves, total
        if level == depth:
            # effects holds Kraus products, independent of the subnormalized
            # density matrices and all mass/probability bookkeeping.
            born = np.array([sum(np.linalg.norm(k @ v)**2 for k in effects) for v in (p,q)])
            observed = distribution.sum(axis=1)
            max_error = max(max_error, np.max(np.abs(observed-born)))
            total += observed
            leaves += 1
            return
        measurement = instrument(d, (level + int(rng.integers(2))) % 2, rng)
        kids = children(tup, measurement)
        den = masses(tup)
        rows = []
        for child in kids:
            numer = masses(child)
            probs = np.divide(numer, den, out=np.zeros(3), where=den>0)
            assert np.all(probs>=-2e-10) and np.all(probs<=1+2e-10)
            rows.append(probs)
        assert np.allclose(sum(rows)[den>0], 1.)
        for child, ops, probs in zip(kids, measurement, rows):
            visit(child, distribution*probs, [k @ f for k in ops for f in effects], level+1)
    visit(start, hidden, [np.eye(d)], 0)
    assert max_error < 2e-12 and np.max(np.abs(total-1)) < 2e-12
    return leaves, float(max_error)


def patch_tree():
    rng = np.random.default_rng(3885)
    p, q = np.array([1.,0.,0.]), np.array([.8,.6,0.])
    e2 = np.array([0.,0.,1.j])
    vectors = [p,q,(p+e2/30)/np.sqrt(1+1/900),(q-e2/40)/np.sqrt(1+1/1600)]
    matrices = [np.outer(v,v.conj()) for v in vectors]
    eta = 1/20
    shared_initial = capacity(matrices[0],matrices[1])-3*eta
    assert abs(shared_initial-1/4)<1e-14
    for r in matrices:
        assert min(np.linalg.norm(r-matrices[i],ord=2) for i in [0,1]) < eta
    errors = []
    def visit(a,b,y,rs,s,tagweights,paths,depth):
        if depth==5:
            independent = np.array([sum(np.linalg.norm(k@v)**2 for k in paths) for v in vectors])
            errors.extend(abs(independent-tagweights.sum(axis=1)))
            return
        measurement=instrument(3,int(rng.integers(2)),rng)
        def apply(ops,x):
            return sum(k@x@k.conj().T for k in ops)
        children=[]
        for ops in measurement:
            aa,bb,yy=(apply(ops,x) for x in (a,b,y))
            rr=[apply(ops,x) for x in rs]
            cap=max(0.,capacity(aa,bb)-eta*tr(yy))
            assert cap <= min(map(tr,rr))+2e-12
            children.append((aa,bb,yy,rr,cap,ops))
        denom=sum(v[4] for v in children)
        assert denom+2e-12>=max(0.,capacity(a,b)-eta*tr(y))
        current=np.array([[s,tr(x)-s] for x in rs])
        for aa,bb,yy,rr,cap,ops in children:
            next_s = s*cap/denom if denom else 0.
            nei=np.array([[next_s,tr(x)-next_s] for x in rr])
            response=np.divide(nei,current,out=np.zeros_like(nei),where=current>0)
            assert response.min()>=-2e-12 and response.max()<=1+2e-12
            visit(aa,bb,yy,rr,next_s,tagweights*response,[k@f for k in ops for f in paths],depth+1)
    init=np.array([[shared_initial,1-shared_initial] for _ in vectors])
    visit(matrices[0],matrices[1],np.eye(3),matrices,shared_initial,init,[np.eye(3)],0)
    assert max(errors)<2e-12
    return {'shared_mass_within_one_patch':'1/4','inputs':len(vectors),'input_leaf_pairs':len(errors),
            'max_absolute_probability_error':float(max(errors))}


if __name__ == '__main__':
    exact = exact_qutrit()
    runs = [adaptive_tree(d, 100*d+s, 5) for d in (3,4,6) for s in range(5)]
    print(json.dumps({'exact_qutrit':exact, 'initial_shared_mass':'2/5',
                      'rank_one_reset_joint_probabilities':rank_one_reset(),
                      'adaptive_trees':len(runs), 'leaves_compared_for_both_inputs':sum(n for n,_ in runs),
                      'max_absolute_probability_error':max(e for _,e in runs),
                      'neighborhood_test':patch_tree()}, indent=2))
