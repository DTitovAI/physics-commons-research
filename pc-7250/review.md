# PC-7250 · internal attempts to falsify the construction

## Exact target

The [disk question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007250/) asks for abstract simplicity with the fixed hemisphere invariant. A smaller subgroup defined by imposing the bound at all compression factors would defeat this counterexample by definition. The formula preceding Proposition 4.1 of [CGHMSS](https://arxiv.org/pdf/2206.10749) imposes the single sequence in the question. Its §2.2.4, equation (12), independently gives the sampling formula used here after $x=(1+z)/2$. The equator contributes zero, and the order $k+1$ has $k$ points. The sphere group in the same paper uses a different sequence.

## Second check of the obstruction

One can bypass normal-subgroup structure when detecting failure of commutator membership. By CGHMSS Lemma 2.10 the homogeneous quasimorphism $p=k f_k$ on the disk has defect at most 2, uniformly in $k$. By conjugacy invariance and oddness on inverses,
$|p(aba^{-1}b^{-1})|\le2$.
A product of $l\ge1$ commutators therefore has $|p|\le4l-2$. The compressed product has the **same** bound with that $l$, since the compression is a homomorphism. Equation (4) of the [proof](proof.md) violates every such bound for any nonzero sequence. This check uses only map invariants. It does not assume a special representation of a commutator by radial factors.

## Failure modes

1. Making a whole block at one width without separating cutoff orders could leave $r^2$ unresolved contributions at one original order. The recursion assigns a separate cutoff before choosing the next width. Its explicit integer version gives a strict gap even at an old endpoint.
2. A rational shrink can create resonances on the original grid. At factor $1/2$ the center $2/n$ is already on the order-$n$ grid. The second check exhibits this. The chosen irrational factor permits a nonzero integer numerator in the avoidance bound.
3. Very large derivatives do not give uniform convergence of rotation angles. Radii are preserved, so the diameter of the disk containing the tail bounds the displacement of both the forward and inverse maps. Oscillation of the Hamiltonian controls the separate Hofer requirement. The generators vanish in the outer collar, so all their integrals are taken with a common compact normalization.
4. Diagonal passage in $k$ could invalidate a continuity argument. First pass to the limit for each fixed $k$ in (1). Apply the estimates to the resulting grid sums. The proof takes no limit in a family of continuity constants.
5. The sum over earlier blocks on the compressed grid is bounded in absolute value term by term before amplitudes enter. Thus negative coordinates, a very small isolated nonzero coordinate and arbitrary bounded tails cannot cancel its detection along its own subsequence.

## Reproduction and limits

[Integer checks](check.py) propagate the sufficient inequalities through 14 bumps, with the third block ending at a cutoff of 2,987,841 bits. [Direct checks](crosscheck.py) compare distances by squaring and use a separate compact polynomial for finite quadratures. See [output](checks.txt). The polynomial is a test function only. The proof uses the smooth convolution in the appendix. These programs do not evaluate a general Floer selector or exhaust the recursion. The mathematical inputs and infinite construction are checked by argument. No independent verification is implied.
