# Internal attempt to falsify the result

This is an internal proof audit. No expert verdict is claimed.

- **Question and quantifiers.** The conjecture following Lemma 2 is about the fixed triple, not all triples in prime dimension. A vector from a putative fourth basis would be a common unbiased vector. The proof excludes such a vector with completely arbitrary phases.
- **Which entry is exceptional?** The original seed includes zero among the squares. Its Fourier transform has a different assignment at zero. The value there is $\tau$ before division by $\sqrt p$. The nonzero frequencies give $\tau(1+\epsilon\tau\chi)/(1-\tau)$. The corrected zero sign in $D$ is negative. The character sign is immaterial. Conjugating the hypothetical vector interchanges the signs of the Fourier frequencies, so the pair of reciprocal equations really uses $D$ and $D^{-1}$ together.
- **Field changes.** A conjugate in a complex solution need not map to a conjugate in a local field. Only reciprocal polynomial equations are transported. Algebraic solvability is necessary even for a transcendental complex witness. The cyclotomic product gives valuation $2(p-1)$ for $p$ with the chosen scale. The leading Fourier-product factor is $-1$, as required.
- **Potential cancellation.** The quotient has zero divisors. Integrality of the interpolated inputs follows from two incompatible orders for *nonzero* reductions. Reversal has a single nonzero entry per degree, so cancellation at the reversed first degree cannot occur. In the final quadratic only a unit is canceled. Its constant coefficient squares to $-3$ after taking the derivative at the reduced root.
- **Boundary test.** At $p=3$ the reduced polynomial is not separable. In the phase convention with positive Gauss sign the seed multiplier relative to its zeroth entry has cube-root exponents $(0,1,0)$. Taking $x$ with exponents $(0,2,2)$ passes both flatness tests. A proof claiming the exclusion there would fail.
- **Novelty check.** The earlier [PC-11817 proof, §1.1](https://github.com/hmyuuu/OP/blob/ece0b923af60d4e549d4e59c96146a5e656d3033/problems/PC-011817-weyl-heisenberg-unextendibility/proof.md) already gives the integral interpolation mechanism. We claim the multiplier argument and conclusion for the fixed prime-dimensional triple. [The 2017 paper](https://arxiv.org/abs/1611.08962) reports 7 and 11. No matching proof was located in the checked material. This is a limited literature comparison.

## Second derivation of the last obstruction by finite differences

This checks the sign and the use of the nilpotent quotient without multiplying the two reduced polynomials. Retain only integrality from the interpolation lemma. In the local field let $G=U_+x/s^m$, $H=U_-y/s^m$. Each has an integral scaled interpolant. For $0\le r\le m$ put $G_r=\overline{(\Delta^r G)(0)/s^r}$ with the ordinary forward difference in the integer frequency, and define $H_r$ analogously. These quantities are well defined. A shifted difference starting at $i$ with $i+r\le m$ gives the same residue, since the degree-$r$ term gives a constant difference and higher terms carry a factor of $s$. The product rule on residues is therefore the usual binomial convolution.

Replacing $x$ by $Dx$ adds $-e$ to $G_0$ since all $x_j$ reduce to 1 and the character sum vanishes. The changes in $G_r$ for $r>0$ vanish because each summand has a factor $(\zeta^j-1)^r$ of valuation at least $2r$ before division by $s^r$, and $(D_j-1)/s^m$ is integral. The reciprocal substitution adds $e$ to $H_0$ and changes no higher residue, by the same argument with negative frequencies.

Subtract the product rules before and after substitution. Then $G_0-H_0=e$ and $G_r=H_r$ for $1\le r\le m$. We have $G_0 H_0=-1$, so $(G_0+H_0)^2=-3$. For $p>3$, induction using the product rule for the constant $GH$ now gives $G_r=H_r=0$ for every positive $r$. But
$$
 G_m=\overline{\sum_j x_j\big((\zeta^j-1)/s^2\big)^m}=\sum_{j\in\mathbb F_p} j^m=-1 .
$$
This contradiction also shows why omitting the exceptional zero-coordinate change would destroy the argument.
