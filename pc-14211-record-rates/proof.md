# When bath entropy determines redundancy at large pointer entropy

## 1. Answer and scope

[PC-14211](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14211) asks for conditions under which a mixed environment reduces redundancy by the unused fraction of the one-site entropy capacity. The proposed scaling is in [Zurek, §4.2.3, equations (4.33c–d)](https://arxiv.org/pdf/2208.09019#page=67). [Zwolak, Quan and Zurek, §V](https://arxiv.org/pdf/0911.4307) study non-ideal environments, in particular a qubit with a regime of nearly linear behaviour. We keep the information deficit fixed and send the pointer entropy to infinity.

Here is a class of interactions with an exact criterion. It includes noncommuting conditional records. We also give conditions on fixed arrays, a fully deterministic realization, and a counterexample to inferring the formula from the pure calibration and the bath entropy alone.

Use natural logarithms. Let $d=d_E\ge2$ be fixed, $B=\log d$, and let the two initial one-site states be $\rho_0=|e_0\rangle\langle e_0|$ and $\rho_h=\operatorname{diag}(\lambda_i)$ with entropy $0<h<B$. In the notation below $\rho$ is either one, $h_\rho=S(\rho)$, and $S$ denotes von Neumann entropy. Each bath starts in $\rho^{\otimes N}$ independently of the system. Use the same unitary for the two experiments,
$$
 U=\sum_s |s\rangle\langle s|\otimes\bigotimes_{k=1}^N U_{ks}.
$$
The initial system state can have coherences. Its diagonal $p_s>0$ on $D$ labels has entropy $H\to\infty$. Assume $\log D\le K H$ for a fixed $K$ and $N/H\to\infty$. Fix $0<\delta<1$ and set $c=1-\delta$. A typical fragment is a uniformly random subset of the specified size. Use a random ordering to couple the sizes and take the first crossing of $cH$ by the quantum mutual information. Results hold in probability and for the threshold of the fragment mean.

### Theorem

Assign the sites finitely many types $j$, with frequencies tending to $\alpha_j$. At a type $j$ site use a distribution $\nu_j$ of unitaries. Draw a column $(U_{ks})_s$ with these identical marginals and **pairwise** independence across labels. Columns at distinct sites are independent. Freeze the resulting array. For each bath define
$$
 \sigma_j(\rho)=\int U\rho U^\dagger\,d\nu_j(U),\qquad
 r_\rho=\sum_j\alpha_j[S(\sigma_j(\rho))-h_\rho].
$$
Assume both rates are positive. Put
$$
 L_H(u)=\sum_s p_s\min\{\log(1/p_s),u\},\qquad
 L_H(t_H H)=cH.
$$
Then
$$
 \frac{m_\delta(\rho)}{H}=\frac{t_H}{r_\rho}+o(1),\qquad
 \frac{R_\delta(h)}{R_\delta(0)}\longrightarrow\frac{r_{\rho_h}}{r_{\rho_0}}. \tag{1}
$$
The assertions hold jointly for both inputs with probability tending to one over the interaction and fragment, equivalently with vanishing failure probability for typical fragments of typical fixed arrays. The same formulas hold for the deterministic family in §6.

Thus within this class the requested law holds **if and only if**
$$
 r_{\rho_h}=(1-h/B)r_{\rho_0}.                                      \tag{2}
$$
The extra pure calibration in the question is equivalent to $t_H\to r_{\rho_0}/B$. In particular, for a single type with pure average $I/d$, under that calibration the test is exactly
$$
 \sum_i\lambda_i M_i=I/d,\qquad
 M_i=\int U|e_i\rangle\langle e_i|U^\dagger\,d\nu(U).
$$
Indeed entropy is maximal only at $I/d$. In this balanced single-type case the positivity of the mixed rate follows automatically. If the rate vanished, the outputs $U\rho_h U^\dagger$ would be identical almost surely by strict concavity. Every $Ue_0$ would belong to one and the same eigenspace of this common output for eigenvalue $\lambda_0$. Its span must be the whole space by $M_0=I/d$, forcing $h=B$.

Balance of every $M_i$ suffices for every diagonal spectrum. Balance of $M_0$ alone can fail. For a bath with equal weights on all levels other than $e_0$, balance of $M_0$ suffices since $\sum_i M_i=I$. In particular the two-level case always passes this test. Three is the smallest local dimension where the formula can fail in this balanced single-type class, as §6 will show.

In fact, for any fixed nonuniform multiset of eigenvalues, (2) holds for **every assignment** of those weights to the basis precisely when every $M_i=I/d$. To see necessity, assign two distinct weights to any indices $i,j$ and subtract the balance equations before and after interchanging them. The nonzero difference of the weights multiplies $M_i-M_j$. This forces equality of all columns and proves the claim.

A single-type noncommuting example uses a qubit with the first column of $U$ uniformly distributed over $|0\rangle,|1\rangle,|+\rangle,|-\rangle$, and an orthonormal second column.

## 2. Deterministic fragment inequalities

For a fragment $F$ of size $m$ write $\tau_s=\bigotimes_{k\in F}U_{ks}\rho U_{ks}^\dagger$, $\bar\tau=\sum_s p_s\tau_s$. First dephase the pointer, so its mutual information with $F$ is the Holevo quantity $J=\sum_s p_s D(\tau_s\|\bar\tau)$, with $D(\cdot\|\cdot)$ the quantum relative entropy. Section 4 removes this dephasing step.

Fix a product reference $\sigma$ supporting all the $\tau_s$, a number $C\ge0$ and effects $0\le A_s\le I$. Define
$$
 \Delta=\sum_s p_s |D(\tau_s\|\sigma)-C|,\quad
 e=\sum_s p_s(1-\operatorname{Tr}A_s\tau_s),\quad
 b=\sum_{s\ne t}p_sp_t\operatorname{Tr}A_s\tau_t.
$$
There is no requirement that the tests form a single measurement. We have
$$
 L_H(C)-Ce-\log(1+e^C b)-\log 2\ \le J\le\
 L_H(C)+\Delta+\log 2 .                                            \tag{3}
$$

For the upper bound split the label into the flag $\log(1/p_s)\le C$ and its index within the corresponding class. The flag contributes at most $\log 2$. The first class contributes at most its probability times its conditional label entropy, bounded by the sum of $p_s\log(1/p_s)$ in that class. For the complementary class, the analogous weighted Holevo quantity is at most the sum of $p_sD(\tau_s\|\sigma)$ there. This follows by expanding the relative entropies and dropping the class-average relative entropy times the class probability. Empty classes contribute zero.

For the lower bound apply relative-entropy data processing to the binary test for label $s$. Put $a_s=\operatorname{Tr}A_s\tau_s$, $b_s=\sum_{t\ne s}p_t\operatorname{Tr}A_s\tau_t$, $\ell_s=\min\{\log(1/p_s),C\}$. The reference acceptance for $\bar\tau$ is at most $p_s+b_s\le e^{-\ell_s}(1+e^C b_s)$. Binary relative entropy gives
$$
 D(\tau_s\|\bar\tau)\ge
 \ell_s-C(1-a_s)-\log(1+e^C b_s)-\log2.
$$
Average and use concavity of the logarithm. Zero probabilities are interpreted by limits. This proves (3).

**Fixed-array version.** At each fixed $m/H\to x>0$, it suffices to have, for typical fragments, $C/H\to x r_\rho$, $\Delta/H\to0$, $e\to0$, $\log(1+e^C b)/H\to0$, and a trace distance tending to zero in the coherence test of §4. These conditions involve only the specified inputs, conditional unitaries and tests. They require neither an entropy estimate on the full mixture nor a decoding assumption. Equation (1) then follows by §5. We next verify the conditions in the stated class.

## 3. Independent sites and pairwise-independent labels

Condition on the fragment locations. Put $\sigma=\bigotimes_{k\in F}\sigma_{j(k)}(\rho)$ and $C=S(\sigma)-m h_\rho$. Each output lies in its reference support almost surely, since averaging its mass outside that support gives zero. At each label, relative entropy against the product reference is a sum of independent bounded one-site variables of total mean $C$. Boundedness follows from finite types and the smallest positive reference eigenvalues. Therefore $\mathbb E\Delta=O(\sqrt m)$. Sampling the types without replacement gives $C/m\to r_\rho$ in probability by the variance bound for sample proportions.

Take $w=m^{2/3}$. On the positive spectral support let $P$ be the projector of $\sigma$ for surprisal $-\log\lambda\ge S(\sigma)-w$. Let $Q_s$ be that of $\tau_s$ for surprisal at most $m h_\rho+w$. Set $A_s=P Q_s P$. These are the familiar typical-subspace tests of quantum coding, used here to estimate entropy directly. The eigenvalue surprise of each product state has variance $O(m)$ under its own eigenvalue law, including for rank-deficient inputs by ignoring zero weights. Chebyshev gives
$$
 \operatorname{Tr}\sigma(I-P)=O(m/w^2),\quad
 \operatorname{Tr}\tau_s(I-Q_s)=O(m/w^2),\quad
 \operatorname{rank}Q_s\le e^{m h_\rho+w}.
$$
Since $\mathbb E\tau_s=\sigma$, the expected mass of $\tau_s$ outside $P$ is $O(m/w^2)$. Also $\|\tau_s-P\tau_s P\|_1\le2\sqrt{\operatorname{Tr}\tau_s(I-P)}$, by writing the difference as $(I-P)\tau_s+P\tau_s(I-P)$ and applying Hilbert-Schmidt Cauchy-Schwarz. Hence $\mathbb E e=O(\sqrt m/w)=o(1)$.

For each distinct pair, the two product records are independent with mean $\sigma$, even though the array need not be jointly independent across labels. Conditioning on the first record gives
$$
 \mathbb E\operatorname{Tr} A_s\tau_t
 =\mathbb E\operatorname{Tr}Q_s P\sigma P
 \le e^{m h_\rho+w}e^{-S(\sigma)+w}=e^{-C+2w}.
$$
Thus $\mathbb E b\le e^{-C+2w}$ and $\mathbb E\log(1+e^C b)\le 2w+\log2$. All three errors in (3) are $o(H)$ in mean for $m/H\to x>0$, hence also in probability. No union bound over exponentially many decoders is needed.

## 4. The actual quantum mutual information

For the original system state $\omega$, tracing the complement multiplies its $s,t$ block on system and fragment by
$$
 d_{st}=\prod_{k\notin F}\operatorname{Tr}(U_{ks}\rho U_{kt}^\dagger).
$$
The remaining fragment cross operator has trace norm one by unitary invariance. Consequently the trace distance from the dephased joint state is at most $\tfrac12\sum_{s\ne t}\sqrt{p_s p_t}|d_{st}|$ by positivity of $\omega$. This is one deterministic coherence test. For an initially diagonal pointer there is no error.

For each bath, positivity of its rate gives a type of positive limiting frequency with strictly positive one-site Holevo information. For two independent draws of that type the mean absolute overlap $\kappa=\mathbb E|\operatorname{Tr}(U\rho V^\dagger)|$ is strictly below one. Otherwise equality in Hilbert-Schmidt Cauchy-Schwarz forces $U\sqrt\rho$ and $V\sqrt\rho$ to be phase multiples almost surely, making their output density operators equal and the one-site information zero. There are at least $\eta N$ sites of this type outside $F$ for some fixed $\eta>0$ and large $H$, since $m=O(H)=o(N)$. Expected trace distance is bounded by $D\kappa^{\eta N}/2=o(1)$ using $(\sum_s\sqrt{p_s})^2\le D$. Entropy continuity in dimension at most $Dd^m$, whose logarithm is $O(H)$, now gives $I(S:F)=J+o(H)$ in probability. More explicitly each entropy error at trace distance $\epsilon$ is at most $\epsilon\log(Dd^m)+h_2(\epsilon)$ by the finite-dimensional continuity bound, with $h_2$ binary entropy. The initial coherence is thus allowed.

## 5. Crossing a fixed threshold

Put $g_H(t)=L_H(tH)/H$. This is a nondecreasing concave 1-Lipschitz function with $g_H(0)=0$. For $t>K$,
$$
 1-g_H(t)=H^{-1}\sum_{p_s<e^{-tH}}p_s(\log(1/p_s)-tH)
 \le D e^{-tH}/(eH).
$$
The last bound maximizes $u\log(1/u)$ after rescaling the small probabilities. In particular at $T_*=K+1$ the value tends to one. The unique crossing $t_H$ of $c$ is at least $c$ and at most $T_*$ for large $H$. Concavity with the endpoint $T_*$ gives a uniform lower bound on the slope up to the crossing and a positive gap at every fixed distance to its right. Explicitly, for $0<\eta<\min(c,\delta/4)$, $t_H+\eta<T_*$ for large $H$ by the Lipschitz bound. Both gaps at $t_H\pm\eta$ are at least $\eta\delta/(2T_*)$ by secant comparison.

Combining §§2–4 gives $I(S:F_m)/H=g_H(m r_\rho/H)+o(1)$ in probability at each fixed positive scaled size. The same holds in mean because $I(S:F_m)\le 2H$ (the pointer diagonal stays fixed). Along any subsequence take a further one on which $t_H$ converges and bracket the crossing at two fixed scaled sizes on either side of its limit divided by $r_\rho$. The gaps above and monotonicity under adding sites prove (1). The argument applies to any fixed quantile strictly between zero and one of the first crossing as well. For random interactions, averaging failure probabilities over arrays and using Markov proves the asserted typical-array interpretation. A union bound covers the two inputs of the same interaction. Since $t_H\ge c>0$, the quotient cancels even when the prior has no limiting information spectrum.

A uniform prior has $t_H=1-\delta$. If every pure site is balanced, this gives $m_\delta(0)\sim(1-\delta)H/B$, which misses the question's unit prefactor at fixed deficit. Either using a fraction $1-\delta$ of balanced sites and the rest identity sites, or using the prior below with all sites active, achieves the required prefactor.

## 6. One deterministic interaction, two spectra of the same entropy

Fix $d=3$ and $D=3^l$ labels $s\in\mathbb F_3^l$. Give one label probability $\delta$ and the rest equal probabilities $(1-\delta)/(D-1)$. Thus $H=h_2(\delta)+(1-\delta)\log(D-1)$, and $g_H(t)\to(1-\delta)\min\{t,1/(1-\delta)\}$ at fixed $t$. The limit crosses $c$ at one, so $t_H\to1$.

Use $N=3^{l+1}$ sites indexed by all affine maps $s\mapsto a\cdot s+b$ over $\mathbb F_3$. At a site the value $0,1,2$ selects the corresponding permutation, written as the three images in basis order,
$$
 U_0=(0,1,2),\quad U_1=(1,0,2),\quad U_2=(2,0,1).
$$
A uniform site gives independent uniform values on every pair of distinct labels since the two augmented vectors $(s,1),(t,1)$ have rank two. With replacement the fragment columns are independent. Without replacement the change in probabilities of events concerning $m$ columns is at most $m(m-1)/(2N)=o(1)$ by coupling until the first repeat. This verifies §3 for typical fragments of this fixed array. For every pair there are $N/9$ sites giving values $(0,2)$. The relative permutation has no fixed points, so each such site has zero overlap for every diagonal input. At least one remains outside every fragment of size $O(H)$ for large $l$. Thus §4 holds exactly.

The pure column average is uniform and the required pure calibration follows. For $\lambda=(1/2,1/4,1/4)$ the mixed average is uniform too, so the ratio is $1-h/\log3$. For $\lambda'=(1/4,1/2,1/4)$ the average has diagonal $(5/12,1/3,1/4)$. Its entropy is strictly below $\log3$ and strictly above $h$ by strict concavity for distinct permuted outputs. Now the ratio is strictly positive and strictly smaller than the proposed one. The limiting ratios rounded to six decimals are $0.053605$ and $0.034439$, respectively. These two spectra are identical as multisets. Only their alignment in the fixed basis changed.

This answers the requested conditions question, including a necessity statement within the specified rate class. No characterization of every possible correlated array or of baths with correlations between sites is asserted.

## Background used

The proof uses standard relative-entropy data processing, the entropy of a classical flag, and typical projectors as in [Winter, Coding Theorems of Quantum Information Theory](https://arxiv.org/abs/quant-ph/9907077). For entropy continuity see [Winter, Tight uniform continuity bounds for quantum entropies](https://arxiv.org/abs/1507.07775). The distinction between a single-event binary test and simultaneous decoding is important in (3).
