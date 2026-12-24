# YM-E5 · Part 3, control. Exact ambiguity with a local translation charge

**Finite-data obstruction.** Prescribe any finite nonempty list of distinct positive time separations and any $\mu>0$. There exist two four-dimensional positive-metric Wightman theories of finitely many independent real free scalars with their actual conserved canonical stress tensors and local translation charges. They have equal numbers of fields. The two connected reflected readings $G_{12,12}$ and $G_{00,00}$ at zero spatial displacement agree simultaneously at every prescribed time. One theory has full energy gap $\mu$ and the other has gap zero. Their restrictions to the data used in [parts 1](1-edge.md) and [2](2-comparison.md) agree exactly on that list.

This is an obstruction to a deduction using only these readings and general field/charge axioms. This construction uses free scalar theories only. The assertion leaves open a finite argument that genuinely uses the gauge dynamics. It strengthens the *type of example* compared with the arbitrary conserved two-point weights in [Rubtsov, short-interval section](https://github.com/rgbeast/ym-e10/blob/ec5668bc8151bb25fd819328c6562914b4fa2aa6/phase.tex).

## Single-field formula

Take the canonically normalized Klein–Gordon field of mass $M\ge0$. Its Wick-ordered stress tensor has signature $+---$ and is
$$
 T_{ab}=:\partial_a\phi\,\partial_b\phi:
 -\tfrac12 g_{ab}:\big(\partial^c\phi\,\partial_c\phi-M^2\phi^2\big): .
$$
Conservation follows from the field equation. On the common finite-particle smooth domain its spatial momentum charge acts by the translation derivative, by the canonical equal-time commutator with $\phi$ and its conjugate momentum. Equivalently integrate the free field creation and annihilation expansion in space to get the second-quantized momentum. For a compactly localized field word the complement of the admissible spatial cutoff commutes at each time of the smearing by spacelike locality. Thus inserting that cutoff does not change the commutator. Time smearing with integral one preserves it. This verifies the local charge at the level of matrix elements, also for a finite sum of independent sectors. The field list includes the scalar generators so cyclicity concerns the full Fock space. The massless sector has no additional normalizable zero-energy vector.

Let $C=C_M(t)$ be the free Euclidean scalar propagator at temporal separation $t>0$ and zero spatial displacement, and put $g=-C'/t$. For $M>0$, with $z=Mt$,
$$
 C=\frac1{4\pi^2}\int_M^\infty e^{-tE}\sqrt{E^2-M^2}\,dE
   =\frac{M}{4\pi^2 t}K_1(z),\qquad
 g=\frac{M^2}{4\pi^2 t^2}K_2(z).
$$
At $M=0$ these are $1/(4\pi^2t^2)$ and $1/(2\pi^2t^4)$. These formulas follow by radial integration of the free shell and [the integral representations of modified Bessel functions](https://dlmf.nist.gov/10.32). Also $C''=M^2 C+3g$ by the radial field equation.

Write $S_M=G_{12,12}$ and $B_M=G_{00,00}$ for one field. Wick contraction gives
$$
 S_M=g^2,\qquad
 B_M=\tfrac12\left((C'')^2+3g^2+M^4 C^2-2M^2(C')^2\right).
$$
Indeed distinct transverse derivatives have zero cross contraction. In the Euclidean normal component the time derivative square has opposite sign to the spatial and mass squares. The two mixed time-derivative and mass contractions both count, producing the displayed minus sign. The overall Wick sign of the normal component disappears at the two ends. Thus
$$
 B_M/S_M=x^2+3x+6-z^2,\qquad x=M^2 C/g=zK_1(z)/K_2(z).
$$
At zero mass the ratio is 6. The construction uses the canonical stress without an improvement term. The [large-argument expansion](https://dlmf.nist.gov/10.40) gives
$$
 x=z-\tfrac32+\frac{15}{8z}-\frac{15}{8z^2}+O(z^{-3}),\quad
 B_M/S_M=\tfrac{15}{2}-\frac{15}{4z}+O(z^{-2}),\quad
 S_M(t)\sim \frac{M^3}{32\pi^3t^5}e^{-2Mt}.
$$
The first correction to the ratio matters because two components are matched.

## Exact realization of the two lists

For $N$ distinct times $0<t_1<\cdots<t_N$ let $v(M)$ collect the $2N$ readings $(S_M(t_i),B_M(t_i))$. No nonzero linear combination of the components is identically zero on $M>\mu$. Indeed, take the earliest time with nonzero coefficient pair. After division by $S_M$ at this time, terms from all later times are exponentially small as $M\to\infty$. At the first time, the constant term and the nonzero $1/M$ correction force both coefficients to vanish, a contradiction. The derivative vectors $v'(M)$ therefore span $\mathbb R^{2N}$ there. An annihilator would make its linear combination constant, hence zero by the decay at infinity.

Choose $2N$ masses $M_i>\mu$ with linearly independent derivatives. The map $\Phi(M_1,\ldots,M_{2N})=\sum_i v(M_i)$ has invertible derivative there. For every sufficiently large integer $k$, the inverse function theorem supplies $M_i'>\mu$ such that
$$
 \Phi(M')=\Phi(M)+\frac{v(\mu)-v(0)}{k}.
$$
Use one field of mass $\mu$ plus $k$ copies of each $M_i$ in the first theory, and one massless field plus $k$ copies of each $M_i'$ in the second. The connected readings add by independence and the two lists are equal. The two spectra have the claimed different gaps. All coefficients multiplying the canonical fields in the total tensor are fixed at one. The integer multiplicities avoid fractional rescaling of any charge.

The construction depends on the finite list. A single pair cannot match an infinite set of times with an interior accumulation point while retaining those different gaps. Analytic uniqueness and the preceding edge comparison forbid that conclusion.

