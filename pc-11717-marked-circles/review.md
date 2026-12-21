# PC-11717 · Comparison and internal review

## Scope

[PC-11717](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11717) asks for the plane-wave count at unit wavenumber, normalized by $4\pi$ relative to density per unit area. The new concrete claim is a lower bound. The second theorem gives a sequence of finite integral enclosures with explicit error tending to zero. The argument for computability does not give a practical high-precision value. We submit an improvement and invite expert verification. This work does not establish a percolation limit.

* [Nazarov and Sodin, Random Complex Zeroes and Random Nodal Lines](https://arxiv.org/abs/1003.4237) provide the setting for the limiting count. Existence of the density is used as in the question.
* [Ingremeau and Rivera, Theorem 1.1 and Lemmas 2.1–2.2](https://arxiv.org/abs/1803.02228) give the lower bound $1.39\cdot10^{-4}$ for this normalization. We retain their center and sign argument. A bound on the difference set of centers and their domain replaces the diameter-only estimate. Marking by selected Gaussian energies before the crossing estimate gives (3)–(4) of the proof. The weaker rounded claim $0.011$ is over 79 times the cited bound. This comparison concerns two lower bounds on the same number.
* [Beliaev and Muirhead, Theorem 1.13 and Remark 1.14](https://arxiv.org/abs/1702.02134) treat mesh approximation of the count. Instead we give explicit constants for a finite Gaussian polynomial, using critical zeros of a coupled interpolation. Their bound is for a different approximation.
* [On Bogomolny–Schmit conjecture](https://arxiv.org/abs/1310.2747) gives numerical context, not an input to our certificate. [Beliaev, McAuley and Muirhead](https://arxiv.org/abs/1807.10209) relate level densities and critical points. [Our earlier contribution on PC-1617](https://github.com/OpenRSI-Foundation/physics-commons/issues/947) concerns local limits in higher dimensions. The finite-window bookkeeping is related. The arguments here do not invoke a diameter estimate from that submission.

The catalog and issue search located no earlier solution under this identifier at the comparison time. The literature search is not an exhaustive priority certification.

## Attempts to falsify the derivation

1. Counting centers with weight equal to a whole domain would overcount. In a disk-shaped example of radius $j$, the permissible center region for containment has radius $r-j$, which tests the two signs in the Brunn–Minkowski step. For multiply connected domains the inclusion $D-G_D\subset B_r$ still holds. No assumption that $G_D$ is connected enters.
2. At generating parameter $z=1$ all five modified variances return to 1, and $F_h(1)=r\exp(-ah^2/(2(1-a)))/\sqrt{2(1-a)}$, the unmarked half-count. At $z=0$ the weight integrates to $\prod(1+p_n)^{-1}$. Omitting this factor would give an incorrect probability. Differentiating the covariance along the circle gives $r^2/2$ independently of the Bessel expansion.
3. Taking a positive part of a generating function and extracting its coefficients would be unjustified. Equation (3) first uses a separate expectation inequality for each nonnegative weight. Only then are the positive parts added. The left height endpoint controls the event, the right height endpoint controls the density. Reversing either endpoint need not be a lower bound.
4. An independent floating-point implementation of the series recurrence agreed with the interval result to the ten displayed decimal places after rounding down. Only the directed interval implementation certifies the numerical inequality.
5. For the second theorem, an annular domain corresponds to its outer loop, not both loops. A crossing loop may meet the disk repeatedly, but consumes at least two crossings. A tangency on the spatial boundary has its own event rate, so no unverified boundary invariance of the interpolation is needed. The nondegeneracy estimate holds also at the polynomial end despite correlations of the jets.
6. As $R$ increases the finite degree and dimension increase too. A uniform bound on the time of semialgebraic integration is not used. The integral algorithm was not run to high precision. The certificate concerns Theorem 1 only.

These are internal checks. No external verification or formal validation of the entire proof is claimed.
