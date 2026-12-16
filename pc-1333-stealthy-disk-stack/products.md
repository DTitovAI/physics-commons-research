# Exponential attenuation including the mean

## 1. Typical growth

Write $A$ for the normalized transfer in [transfer.md](transfer.md) and use the two-sided full shift with the fair product measure on the two occupied symbols. It is ergodic, fully supported and has local product structure. We use [Backes, Brown and Butler, Proposition 4.1 and Theorem 4.2](https://arxiv.org/abs/1507.08978) in the following form. For a continuous $SL(2,\mathbb R)$ cocycle with continuous invariant stable and unstable holonomies, vanishing of both exponents implies that every invariant probability over this base on the projective extension is both an s-state and a u-state. This means its fibre probabilities are preserved along the respective local holonomies almost everywhere. A probability having both properties admits a continuous disintegration preserved along both holonomies. The hypotheses on the transfer and holonomies were checked in Section 4 of the reduction.

Such a simultaneous state is impossible even without an exponent hypothesis. By full support its continuous disintegration is equivariant everywhere. Its value at the constant sequence is then invariant under $A_0$. Transport by the unstable holonomy to the one-defect sequence and by the stable holonomy back also preserves that value. For eventual rather than immediate agreement, iterate into local agreement and use equivariance. Hence that probability would be invariant under the loop $L$, contrary to [the defect calculation](defect.md).

An invariant projective extension exists by averaging iterates of a probability over the base on the compact bundle. The two exponents are opposite by determinant one. The invariance principle thus forces the top exponent $\lambda>0$. Almost sure convergence of normalized log norms follows from the subadditive ergodic theorem. The finite-tail comparison in the reduction and formula (5) there give the typical limit (1) in [proof.md](proof.md). In particular the normalization has no effect on the full slab with vacuum leads.

## 2. Conditional direction laws on past histories

Here we give the additional estimate needed for the mean. Write $\xi=(\ldots,\omega_{-1},\omega_0)$ for the past including the current symbol. Let $r(\xi)$ extend it by zeros and let
$$
 C(\omega)=H^u_{\omega,r(\xi)},\qquad
 B(\omega)=C(\sigma\omega)A(\omega)C(\omega)^{-1}.
$$
The matrices $C,C^{-1}$ are uniformly bounded and continuous. In these coordinates local unstable holonomies are identities by their composition law. If two sequences agree through index 1, the originals and their shifts share pasts. Holonomy equivariance therefore gives identical $B$. Thus $B$ is a continuous function $B(\xi,i)$ of the past and the next bit $i$.

Consider the Feller chain on the compact space of pasts and projective directions. Draw a fresh fair bit $i$, append it to the past, and move $l$ to $B(\xi,i)l$. Every stationary law for this chain has the prescribed past marginal, since all finite final segments are refreshed after sufficiently many steps. Adjoining independent future bits yields an invariant probability on the two-sided bundle. Its fibre law depends only on the past and therefore gives a u-state for $A$ on returning to the original coordinates.

We verify that every such law has strictly positive mean log stretch. For Bernoulli almost every sequence there are unstable and stable Oseledets lines $l^+,l^-$ carrying exponents $\lambda$ and $-\lambda$. Every invariant projective extension is a constant convex combination of their graphs. Indeed every line other than $l^-$ approaches the forward image of $l^+$ in projective distance under iteration, by the exponential ratio of the two stretches. Apply invariance and bounded convergence to distance from the pair of lines. The conditional weights are constant by ergodicity.

The $l^-$ graph is an s-state. Along the stable holonomy a forward contracting vector remains contracting by equivariance and uniform boundedness of the endpoint holonomies. The $l^+$ graph is a u-state by backward contraction. These give the respective almost-everywhere disintegrations. In local product coordinates one can choose a regular representative on almost every plaque and extend by the continuous holonomy there, assigning the remaining null family by transport from an arbitrary reference on each plaque. If a u-state gave positive weight to the stable graph, subtracting its unstable component would make the stable graph a u-state too. This would yield the impossible simultaneous state. Thus only the unstable graph occurs. In the $C$ coordinates its mean log stretch is still $\lambda$ by bounded conjugacy and the ergodic theorem (or by telescoping and dominated convergence).

## 3. Exponential estimate for the mean

Fix $k,d$ as in the theorem. We may keep $s\in[-1,1]$ and the aspect as additional frozen compact coordinates of the chain. The arguments for positive exponents and absence of a simultaneous state include the endpoints $s=\pm1$ since they use only scaled transfers. Continuity of the chain in these parameters follows from the weighted construction. Let $g$ be the conditional expectation over the next bit of the logarithm of the norm of $B(\xi,i)v$ for a unit representative of the current direction. This is a bounded continuous function. Every stationary probability on the enlarged space has strictly positive integral of $g$, by disintegrating over the frozen parameters and the preceding section. Compactness gives a positive minimum.

It follows that for some common block length $m$ the expected sum of log stretches in $m$ steps is bounded below by a positive constant for **every** starting state. Otherwise, starting from bad states for lengths increasing to infinity would give averaged time-marginals with a stationary limit and integral below half the minimum. The sum $S_m$ is bounded in absolute value by a constant times $m$. Taylor expansion with bounded remainder therefore gives $q\in(0,1)$ and $\theta<1$ with
$$
 \sup_{\text{starts}}\mathbb E\,e^{-q S_m}\le\theta .
$$
Iterate on blocks by conditioning and bound the leftover steps. For any fixed starting direction in the past coordinates the resulting inverse moment bounds the inverse moment of the operator norm from above. The bounded changes of coordinates at the endpoints and the vacuum-tail comparison therefore imply
$$
                 \mathbb E_\omega\|T\|^{-q}\le C e^{-cN}.
$$
In formula (5) of [transfer.md](transfer.md), $\|P T P^{-1}\|_F\ge \tau\|T\|$. Since $\mathcal T_N\le1$, we obtain
$$
 \mathbb E_\omega\mathcal T_N
 \le 2^q(1-s^2)^{-q/2} C e^{-cN}.
$$
This prefactor is integrable in incidence angle because $q<1$. This argument handles rare high-transmission samples without interchanging the length limit with the small-contrast expansion. The positive constants may deteriorate as $k$ or $|d|$ tends to zero.
