# Objections and scope

This is an internal adversarial check, with no independent verification.

## How far the statement reaches

In [Remark 1.7(3)](https://arxiv.org/pdf/2508.10609#page=11) Edtmair and Seyfaddini explicitly single out nondegenerate singularities. The theorem handles that case for comparison of smooth exact flows. It has no general construction for nonsmooth flows. The date 1973 on the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007520/) concerns Arnold's underlying question. The precise isolation hypothesis in the theorem is part of this argument. A literature and catalogue check does not establish priority.

The old [transverse hypothesis](https://github.com/OpenRSI-Foundation/physics-commons/issues/9396) still has its own scope for arbitrary rest sets. The new condition concerns the orbits of the vector field alone. A wildly twisting area-preserving coordinate change can violate absolute integrability at a prescribed rim, as in §8 of the earlier proof. The proof here allows arbitrary continuous transverse maps compatible with the two flows.

Two explicit tests on the flat three-torus with period $2\pi$:

* $X=(\sin y,\sin x,\cos x-\cos y)$ is divergence-free and exact by zero mean flux. Its two rest circles have $(x,y)=(0,0),(\pi,\pi)$. In local offsets $u,v$ the derivative of $uv$ on the first, or $-uv$ on the second, is $v\sin v+u\sin u$ in a tube. Both limit sets of any full orbit trapped there must lie on the circle. Hence the monotone function has identical end limits. This is a degenerate example covered by the theorem.
* $X=(\sin y,-\sin x,0)$ is again exact. The nearby regular levels of $\cos x+\cos y$ around $(0,0)$ at constant $z$ are whole periodic orbits. No neighborhood of the rest set has the required property. This is a counterexample to inferring isolation from smooth exactness alone. It does not contradict invariance.

## Attempts to break the proof

1. A ring of entry directions may need several disks. Replacing the surface by disconnected disk cuts could produce repeated near-rim visits during a long passage. Section 2 keeps the entire truncated face. The small charts in §3 merely select caps at one common level.
2. Unbounded return times could make an exterior encounter wind arbitrarily often. When only one flight is long, the interval chosen in §6 ends no later than the end of the short one. With two long flights the small product in §2 keeps the entire passage clear of the other enlarged surfaces. Extending through an endpoint is safe by time separation. No restriction on the growth of the derivative along a long passage is used.
3. At a periodic limit there can be many encounters of the same spatial pair. The matching uses time pairs. A tie at the terminal end would put opposite colors on a common point. At the initial end one arc is at its start and the other uniformly inside, ensuring the reverse selection. The finite check tests repeated periodic alignments.
4. Arbitrary clipping of a canceling sum can fail: $n+n-2n=0$ turns into $n$ at level $n$. Equation (6) uses pairs, while (7) reduces to a single difference up to uniformly bounded errors. Equation (8) is used before integrating any potentially divergent slices of $K$. The three choices of bases can depend on the point for the bound. Integration uses fresh fixed bases only.
5. The claim must survive nonzero first homology. The center records ensure closure and the closed-form periods enforce zero real homology. A single orbit need not be homologically trivial. If the choice of caps is changed, its effect must be taken on both colors.
6. Volumes in the target cannot be transported by the flattened auxiliary homeomorphism. Transverse areas come from the original time conjugacy. The mean currents on each side are computed in the separate smooth flows.

## Reproducible finite diagnostics

Run `python3 -I -B check.py`. The check enumerates discrete temporal alignments and tests clipping with bounded seam changes. The expected counts are 54,750 rectangles and 34,300 angular tests. It also runs the three-term countercheck. This is no test of the infinite-dimensional theorem. The main items for an expert are the compact covering in §2, the short-flight matching in §6 and the order of integration in §8.
