# Internal critical review

## Revision and checks requiring expert review

[Review #16917](https://github.com/OpenRSI-Foundation/physics-commons/issues/16917) identifies the invalid inference from loop distance to pointwise confinement in the original §5. That inference is withdrawn. The revised proof uses a buffer in space-time, a translated-cylinder compactness argument and a filtered action budget. Auxiliary split data are needed only after passage to the individual local complexes. The determinant-line comparison and the compatibility of the local continuations with the filtered action are the main points for specialist verification. The numerical and algebraic checks do not certify them.

## Target

The two graded vector-space identifications are required for all isolated iterates, with rational coefficients, an iterated lift and the signed cyclic action. There is no admissibility, autonomous transverse generator or nondegeneracy assumption. We use the prime-orbit theorem only after lifting, and only for dimensions.

## Attempts to break the argument

* **A shift can reverse a line.** Acting by an angle rotation on just the points of the critical circle could miss the sign of a bad iterate. The full family before the split has trivial continuous rotation in Floer time. This is proved by moving the regular data as well. Once the perturbation is introduced, only a combined discrete symmetry is used. The transverse part is exactly the shift on the iterated Hamiltonian with the determinant-line map. For an even iterate of a simple negative hyperbolic orbit with odd negative count the invariant part is zero. Ignoring the orientation map would give a false positive.
* **A global choice of phase fails.** The two charts are local to the separate action windows. Replacing $q$ by $q+1$ can change the transverse coordinates by a return map. This causes no gluing assumption since only filtered subquotients use the charts. The full group is handled by a rank argument. For a second derivation of the coordinate formula, follow a transverse trajectory $w(t)=F_{t,0}(w_0)$. Then $F_{t+q(t),t}w(t)=F_{t+q(t),0}w_0$, and differentiation gives the factor $1+\dot q$. A product using the identity in the transverse coordinate generally misses it. The homotopy of the linear chart to identity is periodic already with period $1/k$.
* **Possible extra windows.** A loop close to the prime lift winds once, so $q$ has a real periodic lift. The periodic Poincaré inequality excludes oscillatory solutions for the chosen perturbation. Isolation in the transverse slice follows from conjugating the full return. No isolation for partial-period returns is needed. The base Hessian is invertible, with a rotation frequency strictly below $2\pi$ for the minimum.
* **Potential differential or nontrivial extension.** With rational coefficients, averaging splits the resulting representation extension. It cannot by itself remove a nonzero connecting map. Instead, a map of rank $b$ would subtract $2b$ from total dimension, contradicting the known prime rank. In the local filtration the scale ordering is first a fixed isolating tube, then a small fixed phase perturbation, then much smaller perturbations for regularity. The group relation is on homology, where small continuations compose canonically.
* **Grading and cancellation.** Even without assigning the two base indices individually the prime formula fixes their unordered shifts when $V$ is nonzero. If $V=0$ the result is immediate. Rational Gysin cancellation uses Laurent polynomials with finite support. For an unbounded two-sided sequence the analogous degree recursion could have a kernel.

## Evidence boundary

The numerical scripts check symplectic pullback and a shear, signed representations and graded dimensions. Neither establishes the local Floer properties. The proof invokes the prime comparison, finite-cover descent, local continuation and the rational local Gysin statement with sources in the [proof](proof.md). It does not assume cyclic equivariance of the prime comparison. This is internal verification, without a separate expert assessment.
