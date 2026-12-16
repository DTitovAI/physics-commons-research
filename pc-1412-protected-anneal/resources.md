# Resources and a necessary control caveat

## Finding the block without a good-code oracle

Build an independent ordered list of $r+1$ binary vectors. The first $r$ span $C_X$ and all span $D$. Derandomize the uniform list one vector at a time by minimizing the conditional expectation of the total number of nonzero words of weight at most $m/12$ in $D$ and $C_X^\perp$, counted with multiplicity. With an independent prefix of length $l$ spanning $U$, a fixed word is in $D$ with probability one if in $U$ and otherwise with probability
$$
 (2^{r+1}-2^l)/(2^m-2^l).
$$
For $l\le r$, membership in $C_X^\perp$ has probability zero unless the prefix is orthogonal to the word. In the latter case it has probability
$$
 \prod_{j=l}^{r-1}(2^{m-1}-2^j)/(2^m-2^j).
$$
At length $r+1$ test orthogonality to the first $r$ directly. These formulas follow by counting the remaining independent choices. The minimum over next vectors never exceeds the previous conditional expectation, initially less than one, and the final count is integral. Direct enumeration takes $O({\rm poly}(m)4^m)$ bit operations including exact arithmetic. This is a pure version of the binary nested-code construction, cf. [Calderbank and Shor](https://arxiv.org/abs/quant-ph/9512032).

Enumerate all $4^m$ Paulis, ignoring phases, and retain a minimum representative per syndrome for both stages. The two tables each have at most $2^m$ entries. Enumerating $D$ suffices to decode a final block. No efficient large-distance decoding hypothesis is hidden here.

## Scaling and what the hardware must do

For fixed $b,k,\kappa_+/\kappa$ and $64ep$ bounded away from one, all the tails in (1) become at most $\delta$ in sum with $\zeta\le\delta/4$ by taking an odd $m$ above a sufficiently large constant times $1+\log(n(1+\kappa T)/\delta)$. To absorb the prefactor $m$ use $m e^{-m/128}\le (256/e)e^{-m/256}$. The constants are large. This construction establishes existence and scaling.

* The $nm$ count is for system spins. Preparation is concurrent, with extra time $(\log256)/a$. Running the ideal schedule takes time $T$. Readout is one simultaneous computational measurement followed by classical processing. The bath and the engineered reservoirs are resources assumed available. There is no circuit gate time or filter bandwidth bound built into the model.
* For $M_H$ logical terms one needs $M_H$ lifted terms of weight at most $km$ with unchanged individual norms and $3nm$ simultaneous jump channels of weight at most $m$, with two programs. Nominal rates can all be constant on enabled sectors. The syndrome tables and all lifted basis matrices can be computed in $\mathrm{poly}(m)2^{O(km)}$ operations per term, with polynomial-precision arithmetic for any specified coefficient accuracy. Equivalently a dense Pauli description has at most $4^{km}$ coefficients per Hamiltonian term and $4^m$ per jump. Each jump must be realized as **one coherent operator**. Making each summand a separate reservoir would change the dynamics.
* The logical schedule is input data. For schedules specified on a finite common mesh by piecewise-linear coefficients, use the same mesh for all lifted terms. Include a switch for preparation. This gives a polynomial specification whenever the input description, $n$, $1+\kappa T$ and $1/\delta$ are polynomial in the size parameter. More general prescribed functions require the corresponding input controls. The result is conditional on the success probability of the ideal schedule. There is no polynomial bound asserted on the ideal time to solve an optimization problem.

## Synthesis precision

For clarity measure time in $1/\kappa$ and rescale generator rates accordingly, including jumps in units of $\sqrt\kappa$. Let $N_H,N_J$ be the total Pauli coefficient slots for Hamiltonians and engineered jumps, respectively, and $R$ the duration in these units. If an absolute uniform complex coefficient error is at most $\xi$ on each slot, the extra integrated diamond error is at most
$$
 2R\xi\big[N_H+(2\sqrt{\kappa_+/\kappa}+1)N_J\big]
$$
when $4^m\xi\le1$ for each jump's expansion. Indeed Hamiltonian commutators cost twice the norm difference and
$$
 \|\mathcal D[L]-\mathcal D[L']\|_\diamond
 \le 2(\|L\|+\|L'\|)\|L-L'\|
$$
by expanding products one factor at a time, also after extension by any ancilla. Work with Hermitian Hamiltonian coefficients. This bound can be used with uniform errors of a programmed waveform or interpolation on the specified mesh. It gives inverse-polynomial absolute precision, hence logarithmically many fractional bits in the polynomial regime, in addition to the input dynamic range. The exact switched model can alternatively tolerate a short imperfect switch if its integrated generator error fits this budget. Local errors covered by (2) and allowed enabled-rate deviations need no such increasing precision.

## Two obstruction tests

Every physical Pauli supported on at most $m/12$ spins compresses to a scalar on the code. Either it changes a check or it centralizes all checks and is scalar by purity. By linearity a sum of such terms cannot implement a nontrivial Hamiltonian by exact compression to this fixed code. This is a limitation of the direct lift, not a lower bound against gadgets or varying codes.

Even a very weak uncontrolled **logical** Hamiltonian can defeat a constant tolerance. On one qubit in an ideal idle interval of length $T$, the lifted perturbation $(\pi/4T)\widehat Y$ rotates logical plus to a computational basis state, changing the uniform measurement law by $1/2$. In the absence of other noise and starting in the code this takes place entirely at zero syndrome, where cooling is silent. The same effect can be inserted before a diagonal final measurement. Protecting the collective controls themselves against a fixed strength of arbitrary correlated error would require a different argument.

## Flexibility of the cooling controls

The demand for one coherent operator per jump does **not** require coherence between different input syndromes. For a given site and Pauli one may replace (3) by separate jumps
$$
 J_\alpha=P_i\sum_s d_{\alpha,s}(t)\Pi_s,\qquad
 \sum_\alpha |d_{\alpha,s}(t)|^2=\kappa_{iP}(s,t)
$$
with the right side zero when disabled. This includes full syndrome resolution by the engineered reservoir and arbitrary uncontrolled phases on the enabled amplitudes. One may use up to $2^m$ channels per site and Pauli for complete resolution. For each group, $\sum_\alpha J_\alpha^\dagger J_\alpha\le\kappa_+ I$. Its moment drift is exactly the same because the output syndrome translation is injective. The low-column test applies separately to each jump. For the high-column estimate write $\mathcal J v=\sum_\alpha J_\alpha v\otimes|\alpha\rangle$. Then
$$
 \left\|\sum_\alpha J_\alpha^\dagger O J_\alpha\right\|
 =\|\mathcal J^\dagger (O\otimes I)\mathcal J\|
 \le \kappa_+\|O\|,
$$
and the summed anticommutator costs at most the same. Thus the $3m\kappa_+$ bound per block still holds for the grouped adjoint contributions. This is different from splitting the Pauli expansion within a syndrome projector, which can destroy the selection rule.
