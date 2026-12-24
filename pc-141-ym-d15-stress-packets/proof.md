# A separated traceless stress test for YM-D15

**Scope.** This is a conditional partial result on the additional interaction test of [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/). It gives a specified observable, a Maxwell comparison, an independent conventional leading coefficient calculation and controlled errors on a single measured hierarchy. The assumptions include a positive trace amplitude and the one-loop limit. There is no derivation of asymptotic freedom from bare lattice dynamics here.

## Theorem

In four Euclidean dimensions take smooth compact symmetric traceless tensor tests in strictly positive time. Let $B_r$ be the reflected, dimensionless two-point form of the translation-normalized stress at scale $r$ and $B_M$ the free Maxwell counterpart. Let $Kv$ be the trace-free symmetric derivative of a compact positive-time vector field. All normalizations and the matched hypotheses are given in [1](1-inputs.md) and [2](2-packet.md). Use $u=g_X(r)$, $b=11C_{\mathfrak g}/(48\pi^2)$, $a=12b^2\dim\mathfrak g/\pi^4$ and $d=\dim\mathfrak g$.

1. **Exact free classification.** The Maxwell form vanishes on a test precisely if it is $Kv$. The vector $v$ is unique and can be taken with support in the closed convex hull of the test's support. This part only uses the free theory.
2. **Signal on that kernel.** Under the single-refinement assumptions,
$$
 B_r(Kv,Kw)=a u^4 Q(v,w)+O(u^5),\qquad
 Q(v,w)=\frac1{16}\int
 \frac{\overline{\mathrm{div}\,v(x)}\,\mathrm{div}\,w(y)}{|y-Rx|^8}\,d^4x\,d^4y.
$$
Here $R$ reflects time. The coefficient form is strictly positive modulo divergence-free vectors. Those remaining null directions vanish exactly against every stress test, at every scale. The measured inputs are traceless. A Ward identity recovers the anomaly channel without inserting a separate trace observable.
3. **A named packet and a second coefficient.** Choose $v=e\phi$ with $\phi$ the normalized radius-$1/8$ bump centered at time $1/2$ in [2](2-packet.md). For $H(r)=\operatorname{Re} B_r(Kv,Kv)/Q(v,v)$, one has
$$
 H(r)=a u^4+O(u^5),\qquad
 H(2r)-H(r)=4ab(\log 2)u^6+O(u^7).
$$
Both left sides vanish identically for the free stress. For the matched test $H>0$ eventually. Two consequences independent of overall normalization are
$$
 \frac{H(2r)}{H(r)}-1=\frac{2\log 2}{\log(1/r)}
 +O\big((\log(1/r))^{-3/2}\big),\qquad
 \frac{H(r)[H(4r)-2H(2r)+H(r)]}{[H(2r)-H(r)]^2}=\frac32+O(u).
$$
The ratios require nonzero denominators and are not assigned values in the free theory.
4. **Stability.** With the same-run Maxwell stress limit, on each fixed finite test space the real quadratic form splits, up to two-sided constants, into order one, order $u^4$, and exact zero according to the above kernels. The mixed block is $O(u^4)$. Optimizing over the order-one directions can subtract only $O(u^8)$ from the quadratic form of a fixed packet in the free kernel.

## Proof and boundaries

[1. One hierarchy](1-inputs.md) proves the required compact kernel estimate from the measured frame and a single leading trace limit. [2. The packet](2-packet.md) proves the Ward reduction, an explicit lower bound and the separate anomaly and Wick calculation. [3. Scale differences](3-steps.md) uses geometric telescoping and gives all fixed higher differences, including a counterexample to using the leading limit alone. [4. Maxwell kernel](4-maxwell.md) proves the compact-support converse by the spin-two spectral projector. [5. Stability](5-stability.md) proves strict positivity, the mixed bound and the finite-dimensional estimate. See [audit](audit.md) for overlap and remaining issues.

This distinguishes the standard Maxwell translation stress in the indicated comparison. It does not exclude arbitrary generalized free sectors, prove scattering, characterize a unique field algebra or settle the full identification and mass gap problems. The new mathematical claim is the conditional test and its classification, scale estimates and stability. Classical stress identities, the anomaly normalization and the one-loop coefficient are background.
