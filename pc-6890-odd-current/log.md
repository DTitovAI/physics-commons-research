# Testing a free-diffusion precision bound on a circle

[PC-6890](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6890) · Work started 17 December 2026 UTC.

The target is a single odd velocity power. A counterexample must use a fixed potential, one position weight and a nonzero stationary current. The observation-time limit is taken first. Stop at a rigorous strict violation with all parameters finite, or at an explicit obstacle to the passage from equilibrium to nonzero force.

First comparison. Use units of mass and thermal energy one. For the cosine potential the Hamiltonian derivative at fixed mechanical energy sends a periodic primitive of the oscillatory part of a current to that part of the current. For $-v^3\cos x$ its complement is exactly displacement velocity. The equilibrium variance cost of the derivative should be order friction and that of displacement at least order inverse friction. A test is the odd invariant supported on rotating orbits. Preserve the covariance with displacement before comparing ratios. The second target is a positive, even constant, weight if the weak-friction comparison can be made exact.

## Fixed-friction step

Direct substitution gave $AF=-v^3\cos x-v$. Forward and backward martingales bound its covariance seminorm by $2\sqrt{\gamma}$. The test above the barrier gives a displacement seminorm larger than $1/(48\sqrt{\gamma})$. Applying a triangle inequality to the whole covariance would be wasteful. Removing the projection along displacement first gives an excess bounded by $(12/113)^2$ at $\gamma=0.001$. A stationary response proof was added because continuity alone at zero force would leave a zero denominator.

## Constant weight

A periodic primitive of the cubic minus a fixed multiple of velocity cannot give the same cancellation when the position weight is one. Its mean at fixed rotating energy depends on that energy. Instead take the distance to Hamiltonian derivatives in the dual of the velocity derivative norm. The lower test then requires density across the barrier. The vertical trace forces zero boundary data there and the inverse weight grows at infinity, giving the required derivative density. The resulting exponential tail transform sends the cubic to $2(E+1)$. Tilting the exponential by inverse orbit speed integral bounds its variance, and a separate moment comparison covers the remaining odd powers.

## Verification

The comparison in [review.md](review.md) includes the distinction between a single power and a nonlinear combination. The computation `python3 -IB check.py` gives the free constants $1,11/9,449/225$ and the signed-current upper bound $12913/12769$. Changing the force sign in the algebraic test gives 352 mismatches. For amplitude two the finer quadrature of the limiting expression gives about 1.0527673. The run `lake env lean Bounds.lean` checks real scalar lemmas only. No independent review has been received. The source acquisition records, mathematical checkpoints and successive files are in [trace.jsonl](trace.jsonl).
