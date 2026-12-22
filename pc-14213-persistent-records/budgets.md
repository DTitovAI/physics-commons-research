# Unequal sequential budgets and a shared last bit

This supplement extends the two-error calculation in [#4242](https://github.com/OpenRSI-Foundation/physics-commons/issues/4242) to any length. It is independent of the alternating two-family lower bound in [Theorem 1](proof.md).

## Theorem 2

Use the setting of §1 of the main proof with each early event a separate family. Assume upper error budgets $q_i$ tested **on the sequential prefix ensemble** including all earlier events. Let
$$
 M(q)=\max_{\mu}\frac{\left(\sum_{\alpha}\sqrt{\mu_\alpha}\right)^2-1}{2}
$$
over probability laws on $m$ bits with $\Pr_\mu(\alpha_i=1)\le q_i$. With a binary final test the worst discrepancy $F$ satisfies
$$
 \left(\tfrac12+2^{-\lfloor(m+1)/2\rfloor}\right)M(q)\le F\le M(q).
$$
Both inequalities remain valid with **additional** isolated-event budgets of the same sizes. For one or two early bits this gives equality. For longer strings it gives a uniform factor of two and a necessary and sufficient convergence test, without asserting the factor is optimal. In this theorem the errors are means and the joint prefix family need not be exactly decoherent.

The upper bound is (5) of the main proof. By persistence the marginal error probabilities of its law $\mu$ are precisely the sequential errors. We give a single chronological realization for every such law, arbitrary correlations allowed.

## Construction

Use $N=2^m$, computational coordinates $(r,k)$ with $r$ an $m$-bit readout and $k$ one shared final bit. With $h_{m+1}=k$ set
$$
 s(h,k)=(-1)^{\sum_{i=1}^m h_i h_{i+1}},\qquad
 w_h=\frac1{\sqrt{2N}}\sum_{r,k}s(h,k)\sqrt{\mu_{h\oplus r}}\,|r,k\rangle,
 \qquad \psi=\sum_h w_h .
$$
The last event reads $k$. The earlier readouts are the respective $r_i$.

For prefix $x$ let $v_x=\sum_{h\text{ extends }x}w_h$. In each fixed sector of $r_1,\ldots,r_{j-1}$, the two spans of the depth-$j$ prefix vectors grouped by bit $j$ are orthogonal. Expand any cross inner product in that sector. For each pair of completions $h,g$ let $\ell\ge j$ be the last disagreement. If $\ell=m$, flip $k$. Otherwise flip the common bit $h_{\ell+1}=g_{\ell+1}$ and the bit $r_{\ell+1}$ together. This is a fixed-point-free involution preserving the two error strings, the two prefixes and the sector. The sign product reverses, since the preceding bits differ and all bits after $\ell$ agree. The case $\ell=m$ uses the same sign change. Thus the inner product vanishes.

Project onto the first span (bit zero) within each sector and use its orthogonal complement for bit one. These projectors commute with all earlier readouts and split each $v_x$ of length $j-1$ into $v_{x0},v_{x1}$. Recursing from the empty prefix proves chronological realizability. Orthogonal splitting gives $\|\psi\|^2=\sum_h\|w_h\|^2=1$. To obtain disjoint redundant copies, duplicate the readout labels by a final isometry on computational basis vectors, retaining the original registers. Pullbacks of the copy readouts on initialized registers give exactly the same tests. On the extended space the controlled bit flips for a bit commute with all subsequent measurement projectors in the original frame because those commute with its computational readout. A fresh terminal bank can be written likewise.

The sequential error law is $\mu$ by construction. For the isolated test at $j$ the branch for outcome $b$ is $\sum_{h:h_j=b}w_h$ by completeness. In the sum of its two wrong-label squared norms, off-diagonal terms have $h_j=g_j\ne r_j$. Pair them by the same last-disagreement involution, now allowing $\ell<j$. If $\ell+1=j$ it flips the common label and the record together. This is why the sum over both labels is important. Only diagonal terms remain, giving exactly the $j$-th error marginal.

## A single coarse event

Choose $(h,k)$ precisely when $s(h,k)=+1$. For fixed distinct errors $\alpha,\beta$ put $h=r\oplus\alpha$, $g=r\oplus\beta$ and average over uniform $r,k$. The sign product has zero mean by the same flip, since the last disagreement is fixed. Each sign has mean $a=2^{-\lfloor(m+1)/2\rfloor}$ by the path recursion of the main proof on $m+1$ bits. Thus both are positive with probability $(1+2a)/4$. Their unordered contribution to the discrepancy is twice this fraction times $\sqrt{\mu_\alpha\mu_\beta}$. Summation and maximization give the claim.

An isolated error by itself need not equal the sequential error in a general experiment. Equality here is a property of this construction. Theorem 1 treats a common isolated budget without making that substitution.
