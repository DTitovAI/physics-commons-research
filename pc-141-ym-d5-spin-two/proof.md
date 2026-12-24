# Four diagonal probes of timelike spin two in the three-dimensional Wilson problem

[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-D5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D5/) · Conditional partial result

## Theorem

In one centered component assume [the separated tensor and spectral inputs](1-inputs.md). Let $A_i$ be the covariance of the same diagonal plaquette label in two disjoint radial tests with centers separated along $(0,1,2)/\sqrt5$. Let $G$ use the sum of those labels at each end. Then
$$
5 A_1+\tfrac{50}3 A_2+\tfrac{25}3 A_3-\tfrac72 G
$$
equals the same tests applied to the positive Yukawa mixture with mass measure $\rho_2$, the total timelike transverse traceless spectral weight of the associated tensor. No trace, null or contact contribution survives. A positive reading with nonnegative tests suffices for nonzero timelike spin two.

Assume also the diagonal smeared short-distance estimate in part 1. Then
$$
\rho_2((0,M])\sim\frac{3M^5}{320\pi b^2},\qquad
\rho_0((0,M])\sim\frac{3M^5}{160\pi b^2}.
$$
Here $\rho_0$ counts trace squares. With logarithmic input error of any fixed positive exponent, each count divided by $M^5$ has error $O(1/\log\log M)$. In particular each channel occurs in every sufficiently high mass window of relative width $w\to0$ with $w\log\log M\to\infty$.

The associated tensor pair has a conserved extension of Fourier growth at most cubic. Its parity-even conserved ambiguity at fixed separated data has one real parameter, fixed by a prescribed compatible mixed trace. The separately traceless conserved spin-two part is unique in that class. A local fourth-derivative insertion isolates it on the spectrum. The insertion inherits uniform separated mixed estimates when the underlying tensor estimates hold.

## Proof and dependencies

1. [Inputs](1-inputs.md) fix the scale convention and the component assumptions.
2. [Projection](2-projection.md) proves the covariance identity by shell decomposition and exact angular quadrature, then sandwiches pointwise kernels between separated averages.
3. [Mass windows](3-windows.md) proves the quantitative implication using positive integration of one-sided polynomials. The proof permits atoms.
4. [Contacts and local probe](4-contacts.md) constructs the extension, classifies its freedom and bounds mixed moments under an additional hypothesis.
5. [Comparison](5-comparison.md) identifies the known perturbative normalization, the different hypotheses used in earlier work and the outstanding Wilson steps.

The proof establishes an implication. The common Wilson limit, its reconstruction, the ultraviolet input on that limit, the identification of the translation-normalized stress and the Ward identities for all words remain open here. There is no conclusion on a mass gap.
