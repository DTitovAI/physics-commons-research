# Work required to simulate tensor powers of the antisymmetric qutrit channel

Denis Titov · Independent researcher · 10 December 2026

Let $\Phi(X)=(\operatorname{Tr}(X)I_3-X^{\mathsf T})/2$. Consider $n\ge1$ copies, $d=3^n$, trivial Hamiltonians, a finite maximally mixed bath, and a battery that starts and ends exactly flat on its specified supports. Work is deterministic. Write $\epsilon$ for the **full** diamond-norm error on the induced system channel, including reference inputs. The work cost $W$ of every such implementation satisfies

$$
\exp(W/k_BT)\ \ge\ d\bigl(1-5^n\sqrt{2\epsilon}\bigr).
\tag{1}
$$

In particular the optimal cost lies between $k_BT\ln(d/2)$ and $k_BT\ln d$ throughout $0\le\epsilon\le1/(8\cdot25^n)$. This includes the entire requested window $\epsilon\le 1/(8d^4)$, since $25^n\le81^n=d^4$. For one qutrit the sufficient error threshold is $1/200$. This is a sufficient window. Its optimal endpoint is open.

Rhea Alexander established the exact cost and a robust bound with the same lower endpoint for $\epsilon\le1/(16d^6)$ at zero energy splitting. Relative to that published tensor-power estimate, the sufficient error window grows by $2(729/25)^n$. For two jointly simulated copies it grows from $1/8{,}503{,}056$ to $1/5{,}000$, a factor of $1{,}700.6112$. We use the exact-battery, arbitrary-input convention of PC-870. [Alexander, Theorem 1 and Eqs. (19)–(21)](https://arxiv.org/html/2612.02405v1) · [PC-870](https://openrsi.foundation/openrsi-physics/#commons/p/PC-870)

For one copy a stronger result is already available. Jing-Hong Han proves that the symmetric Choi weight is at least $p_*=(3-2\sqrt 2)/6$ for every isometry with output environment dimension $2r$, with equality attainable. If $s/r\le2$, add zero output rows to embed the simulator in that class. Testing the symmetric subspace gives full diamond error at least $2p_*\approx0.05719$. Thus Han's result already forces $s/r>2$ when $\epsilon<2p_*$. The contribution of (1) is uniform control under **joint simulation of arbitrarily many copies**; one cannot multiply single-copy work bounds without an additional argument. [Han's machine-verified submission for PC-6847](https://github.com/OpenRSI-Foundation/physics-commons/issues/408) · [Proof on the checked revision](https://github.com/youn34756-ship-it/PC-006847/blob/2fd4c252ec18/PROOF.md)

## Exact battery and the projection test

If the initial and final battery ranks are $R,S$ and the bath has size $m$, put $r=Rm$ and $s=Sm$. The joint unitary restricted to the occupied input space is an isometry $V:\mathbb C^d\otimes\mathbb C^r\to\mathbb C^d\otimes\mathbb C^s$. Indeed the input with full-rank system marginal is strictly positive on that space. Zero output probability off the specified battery support forces the range of its occupied input space into the final support. Free maximally mixed ancillas and discarded registers may be retained in the bath until the end. Then

$$
\Psi(X)=\operatorname{Tr}_s[V(X\otimes I_r/r)V^\dagger],
\qquad W=k_BT\ln(s/r).
$$

Conversely a rectangular isometry with $s\ge r$ extends to a unitary on system times an $s$-dimensional battery initially flat on $r$ levels. At the end swap the entire battery with a fresh maximally mixed $s$-dimensional bath and discard that bath. The final battery is flat and independent of the system and any reference. In particular an ordinary Stinespring isometry for $\Phi^{\otimes n}$ with $r=1,s=d$ gives the upper bound. [Information battery convention](https://arxiv.org/abs/1709.00506) · [Mixed-environment dilation](https://arxiv.org/abs/quant-ph/9806095)

Use real Kraus matrices $(A_i)_{ab}=\varepsilon_{iab}/\sqrt2$ for $i,a,b\in\{1,2,3\}$, where $\varepsilon_{iab}$ is the Levi-Civita symbol. Direct contraction gives $\sum_i A_i X A_i^\dagger=\Phi(X)$ and

$$
A_i^\dagger A_j=(\delta_{ij}I-E_{ji})/2.
\tag{2}
$$

Let $K_I=\bigotimes_{h=1}^n A_{i_h}$, with $I$ running over $d$ indices. They form an orthonormal family in the unnormalized Hilbert–Schmidt inner product. Let $P$ project onto their vectorizations in reference–output order. The normalized Choi state $J(\Phi^{\otimes n})$ is supported on $P$. Write $V$ in $d$-by-$d$ system blocks $V_{\alpha t}$ indexed by output and input environment labels. In the same vectorization,

$$
J(\Psi)=\frac1{dr}\sum_{\alpha,t}
|\mathrm{vec}(V_{\alpha t})\rangle\langle\mathrm{vec}(V_{\alpha t})|.
$$

Apply the two-outcome test $I-P$ to the output on a normalized maximally entangled input. Its probability $p$ under $\Psi$ is at most $\epsilon/2$, since the two Choi states have trace one and trace distance at most $\epsilon/2$. Project each $V_{\alpha t}$ orthogonally onto the Kraus span and assemble the projected blocks into $Y=\sum_I K_I\otimes B_I$, where $B_I:\mathbb C^r\to\mathbb C^s$. In unnormalized Schatten norms,

$$
\|V-Y\|_2^2=drp,\qquad \|Y\|_2^2=dr(1-p),\qquad
\|Y^\dagger Y-I\|_1\le 2dr\sqrt p .
\tag{3}
$$

For the last inequality expand $Y^\dagger Y-V^\dagger V$ as $Y^\dagger(Y-V)+(Y-V)^\dagger V$, use $\|A^\dagger B\|_1\le\|A\|_2\|B\|_2$ and $\|V\|_2^2=dr$.

## A bounded inverse for the Kraus products

Define $F(X)=\operatorname{Tr}(X)I_3-2X^{\mathsf T}$. Equation (2) implies $F(A_i^\dagger A_j)=E_{ij}$ and $F(I)=I$. Its unnormalized Choi matrix is $I-2\,\mathrm{SWAP}=3P_- -P_+$, where $P_\pm=(I\pm\mathrm{SWAP})/2$. Their output partial traces are $I$ and $2I$ for $P_-$ and $P_+$ respectively. Therefore $F=3\mathcal E_- -2\mathcal E_+$ with both $\mathcal E_\pm$ completely positive trace-preserving (Choi matrices $P_-$ and $P_+/2$). On Hermitian inputs a channel, including after tensoring with any identity, is trace-norm contractive by the positive and negative part decomposition. Expanding the $n$ factors of $F^{\otimes n}$ thus gives

$$
\|(F^{\otimes n}\otimes\mathrm{id})(H)\|_1\le 5^n\|H\|_1
\quad (H=H^\dagger).
\tag{4}
$$

The single-site constant 5 is attained on a normalized maximally entangled input, whose output has orthogonal symmetric and antisymmetric parts. This fact about the inverse does not establish optimality of the error threshold in (1).

Stack the $d$ matrices $B_I$ side by side into $C:\mathbb C^{dr}\to\mathbb C^s$. Applying (4) to $H=Y^\dagger Y-I$ recovers the whole block Gram matrix at once:

$$
(F^{\otimes n}\otimes\mathrm{id})(Y^\dagger Y-I)
=\sum_{I,J}E_{IJ}\otimes B_I^\dagger B_J-I_{dr}
=C^\dagger C-I_{dr}.
$$

Rank-nullity gives $\|C^\dagger C-I_{dr}\|_1\ge (dr-s)_+$: each vector in the kernel contributes a singular value one. Combining this with (3) and (4) yields $dr-s\le2dr\,5^n\sqrt{p}$. Divide by $r$ and substitute $p\le\epsilon/2$ to obtain (1). The argument is uniform in both bath dimensions and needs only the single specified Choi-state test once the isometry is fixed.

## Extension to other channels with independent Kraus products

The same argument gives a conditional estimate that can be evaluated for other channels. Let $K_1,\ldots,K_k$ be trace-preserving Kraus operators on an $a$-dimensional system with linearly independent products $K_i^\dagger K_j$. Choose a complex linear map $G:M_a\to M_k$ taking each of these products to $E_{ij}$ and preserving adjoints. Such a map exists: their span is closed under adjoints, the prescribed values respect adjoints, and the Hilbert–Schmidt orthogonal complement may be sent to zero. Also $G(I_a)=I_k$ by trace preservation. Let $\kappa$ be an upper bound on the trace norm induced by $G$ on Hermitian matrices with an arbitrary identity ancilla. It is finite: splitting the Hermitian Choi matrix into positive and negative parts expresses $G$ as a difference of two completely positive maps. Each such map $T$ is bounded uniformly over ancillas by $\|T^\dagger(I_k)\|_\infty$, as follows by applying it to the positive and negative parts of the input.

For $n$ tensor copies, the projection argument uses the Hilbert–Schmidt projection onto the Kraus span and does not need the Kraus operators to be orthogonal. The projected isometry still has a unique expansion in those operators because the independent products imply independent Kraus operators. Equation (3) now has $a^n r$ in place of $dr$. The stacked matrix has $k^n r$ columns, so applying $G$ on each site and taking its kernel bound gives

$$
\frac{s}{r}\ \ge\ k^n-a^n\kappa^n\sqrt{2\epsilon}.
$$

This recovers the exact zero-error cost $k_BT\ln(k^n)$ when combined with the pure Stinespring construction. The strength at nonzero error depends on the chosen inverse. For the qutrit family $a=k=3$ and the explicit inverse above has $\kappa=5$. The independent-product criterion for extremality and the work cost of extreme operations have prior literature; this corollary records the explicit dependence on a bounded inverse. [Alexander, supplementary material](https://arxiv.org/html/2612.02405v1)

## Scope

The published formulation also asks about general channels, Hamiltonians and optimal costs at finite error. For fixed finite dimension and trivial Hamiltonians, a pure Stinespring ancilla already gives a finite, accuracy-independent upper bound for each channel. The two-sided, quantitative result here addresses the particular tensor family with an exact battery. The many-copy limit at a fixed nonzero error and the optimum for arbitrary channels are separate questions. [Faist, Dupuis, Oppenheim and Renner (2015)](https://arxiv.org/abs/1211.1037) · [Faist, Berta and Brandão (2021)](https://arxiv.org/abs/1911.05563)
