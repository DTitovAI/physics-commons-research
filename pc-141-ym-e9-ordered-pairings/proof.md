# Ordered time pairings with representatives close to the prescribed lattice words

**Denis Titov · PC-141 · YM-E9 · conditional partial result**

The issue is an order of limits. An error can vanish after taking first a mesh limsup and then a large-volume limit even though the inner mesh limit fails on every fixed torus. I give a way of altering the lattice representatives by an error small in that same ordered norm, so that their inner limits actually **exist**. The correction uses the prescribed words, their linear combinations and short forward time translates. It does not require access to arbitrary independently chosen states.

The inputs include a bound on a shorter-period partition function, separated periodic word limits and a matched continuum family. The physical validity of these hypotheses on the YM-D15 trajectory is open. This note proves no continuum construction or mass gap.

A [second criterion](majority.md) proves the same representative conclusion with a nonvanishing excited weight under additional periodic readings and clustering. Each criterion is sufficient on its own.

## 1. Statement

Fix one group and the original sequence. On the physical lattice space let $T$ be the positive, compact, self-adjoint transfer divided by its top eigenvalue, with simple unit vacuum $\Omega$. Use spatial torus index $k$, mesh index $N$, spacing $a\to0$ at fixed $k$, and time period $M$ in steps with $Ma\to L_k$, $L_k\to\infty$. Suppress the indices on finite-lattice objects. Use positive eigenvalues $\lambda_i=e^{-aE_i}$, $\lambda_0=1$, and
$$
 Z=\operatorname{Tr}T^M,\qquad p_i=\lambda_i^M/Z,\qquad
 q=1-p_0,\qquad C=\sum_i p_i^{1/3}.
$$
Kernel modes can be left out of the expansions because all intervening gaps are positive. Traces at the displayed powers are assumed finite. In particular the finite compact Wilson transfer in [the companion note](sections.md) has this property on sufficiently fine meshes.

**Scalar hypothesis.** For every sufficiently large fixed $k$ put $C_k=\limsup_N C<\infty$ and $q_k=\limsup_N q$. Require
$$
                    \sqrt{q_k}\,C_k^{3/4}\longrightarrow0 . \tag{1}
$$
For example, with $l=\lfloor M/3\rfloor$, the ordered upper limit of
$R=Z_{\rm raw}(l)/Z_{\rm raw}(M)^{l/M}$ equal to one suffices. Indeed $R=\sum_i p_i^{l/M}\ge C\ge p_0^{-2/3}$. The same raw transfer is used at both periods.

**Word input.** Take a linearly independent countable family $\psi_\alpha$ of centered local vectors after the continuum null quotient, total on the vacuum complement in the selected reconstruction. Assume its time spectral matrix is supported on nonnegative energies with no mass at zero. This is a condition on the target, as follows for example from the forward cone and uniqueness of the translation-invariant vacuum. We take the reconstruction, nonzero complement, density, phase identification and matching below as hypotheses.

Fix a common positive time buffer $b$. Such a buffer preserves totality when applied by an injective self-adjoint heat operator to a total family. On the lattice put $l_b=\lfloor b/a\rfloor$, $n=2l_b$ and
$$
 V_\alpha=(1-|\Omega\rangle\langle\Omega|)\, T^{l_b} A_\alpha\Omega .
$$
For each finite initial list of $d$ labels let the specified slabs $A_\alpha$ have common length $r$ with $ra$ converging at fixed $k$ and bounded as $k$ grows for that list. Shorter slabs can be padded on the vacuum side by empty steps. Use the same calibration, centering and reflection for all inputs. Slabs are bounded at each cutoff, possibly without a uniform bound.

For every fixed initial list assume the following on a tail of $k$. All mesh limits below are along the entire sequence. When a gap is varied by a physical number, change the integer gap by that number divided by $a$ rounded to a nearest integer.

1. The periodic two-slab matrices
$$
  Z^{-1}\operatorname{Tr}(T^{M-2r-n'} A_\alpha^* T^{n'} A_\gamma)
  \tag{2}
$$
have mesh limits for $n'$ varying from $n$ by any physical $z$ in a fixed open interval about zero, small compared to $b$. Those limits converge as $k\to\infty$ to the bilateral Laplace transform at $z$ of the target matrix $\mu_{\alpha\gamma}(dE)=\langle\psi_\alpha,P_H(dE)\psi_\gamma\rangle$. In particular the target includes the buffer and has these exponential moments. Periodic centering can be included inside each $A_\alpha$.
2. For each individual $A=A_\alpha$, set $D=2r+n$, $g_1+g_2=M-2D$, with $g_1,g_2$ as equal as possible. Require fixed-$k$ mesh limits of
$$
 Z^{-1}\operatorname{Tr}(T^{g_2} A^* T^n A T^{g_1} A^* T^n A) \tag{3}
$$
when the two occurrences of $n$ and the gap $g_1$ vary independently in a neighborhood of their base values in physical units. Subtract the three integer changes from $g_2$. A fixed small neighborhood is enough. No large-volume limit of (3) at these macroscopic outer gaps is needed.
3. The following separated bound is used for each individual slab. With $n_*=l_b$ put $D_1=2r+n_*$, $B_1=A^*T^{n_*}A$, and define
$$
 B_{2j}=B_j T^g B_j,\quad D_{2j}=2D_j+g\quad(j=1,2,4),
 \qquad H_8= Z^{-1}\operatorname{Tr}(T^{M-D_8} B_8).
$$
Here $ga$ tends to a fixed positive length. Require $\limsup_k\limsup_N H_8<\infty$. Also require the same bound for $H_4$ defined by the recursion stopped at $j=4$ (that is, after forming $B_4$), with $n_*$ replaced by $n$. These bounds involve up to sixteen separated slabs, with a positive remaining gap for large $k$. This is a moment input, not an estimate by the operator norm of a renormalized insertion.

**Theorem.** Under these hypotheses, for every $\delta>0$ there are linear maps $J_{Nk}$ on the algebraic span of the chosen family, with values orthogonal to $\Omega$, such that for all $v,w$ there and all $t\ge0$
$$
 \lim_{k\to\infty}\limsup_N \|J_{Nk}v-V_{Nk}v\|=0,\qquad
 \lim_{k\to\infty}\lim_{N,\ ma\to t}
 \langle J_{Nk}v,T^m J_{Nk}w\rangle=\langle v,e^{-tH}w\rangle . \tag{4}
$$
Here $V$ is the linear extension of the prescribed columns and $m$ is nonnegative. The inner limit on the right exists, including for $t=0$ under arbitrary rounding. The maps can use finite linear combinations of words in a finite initial list and their forward time translates by at most $\delta$ beyond the buffer, with mesh-dependent coefficients. Their norm closeness does not imply bounded coefficients, preservation of each individual support or convergence of higher insertions on the corrected states. The inner limits of the unmodified $V$ are not asserted.

## 2. Recovering mesh-independent data

Fix a sufficiently large $k$. Use the spectral bases at each mesh. For one label set
$$
 h_i=\lambda_i^{-D_1}(B_1)_{ii}.
$$
All $B_j$ are positive. Keeping the diagonal term in the expansion of $(B_j T^g B_j)_{ii}$ gives
$$
 \sum_i p_i h_i^8\le H_8,\qquad
 b_i=\lambda_i^{-D}\sum_l\lambda_l^n|A_{li}|^2
 \le e^{(n-n_*)a E_i} h_i. \tag{5}
$$
Applying the same diagonal argument to the second moment input in item 3 at gap $n$ gives $\sum_i p_i b_i^4\le H_4$. Consequently
$
 \sum_i\sqrt{p_i}\,b_i\le H_4^{1/4} C^{3/4}. \tag{6}
$
The two different gaps are useful. The shorter one supplies slack in the exponential tails below.

From any mesh subsequence extract convergent ordered probabilities (largest first). The bound on $C$ gives $p_i\le(C/(i+1))^3$ and $p_0\ge C^{-3/2}$. In particular there is no loss of probability at fixed $k$. Positive limiting probabilities correspond to finite limiting absolute energies by $E_i=-\log(p_i/p_0)/(Ma)$. All other ranks escape to infinity. For each fixed energy cutoff there are only boundedly many ranks below it. By (5) every entry between ranks of bounded energy is bounded at fixed $k$. Extract limits of all such entries in the finite list. Use the same symbols for limiting data when taking these sums.

At the base gaps (2) is the mass of a positive matrix measure on **transition** frequencies $\omega=E_j-E_i$, with weights
$$
 p_i\lambda_i^{-D}\lambda_j^n
             \overline{(A_\alpha)_{ji}}(A_\gamma)_{ji}.
$$
Expression (3) is the mass of a possibly complex measure on
$(E_j-E_i,E_{i'}-E_i,E_{j'}-E_i)$. Its weights are
$$
 Z^{-1}\lambda_i^{g_2}\lambda_{i'}^{g_1}
   \lambda_j^n\lambda_{j'}^n
 \overline{A_{ji}}A_{ji'}\overline{A_{j'i'}}A_{j'i}.
$$
Gap variations in the indicated order give the bilateral Laplace transforms, evaluated at the rounded changes in physical units. The compensating change in the last gap is essential.

**Justification of the limiting expansions.** At a varied interior gap $n'$ with $(n'-n_*)a\ge b/2$,
$$
 \sum_j \lambda_j^{n'} |A_{ji}A_{ji'}|
 \le (\lambda_i\lambda_{i'})^{D_1/2}\sqrt{h_i h_{i'}} .
$$
This is Cauchy–Schwarz at the shorter gap. Restricting the left side to $E_j>W$ inserts the extra factor $e^{-bW/2}$ on the right. For (3), using this twice leaves products of sums $\sum_i p_i^\alpha h_i$ with $\alpha=(g'_j+D_1)/M$ for the two outer gaps (and bounded powers of $Z$ at fixed $k$). At their centers $\alpha=1/2-(n-n_*)/M+O(1/M)$. Shrink the open box of variations and take $k$ sufficiently large, so both exponents are uniformly above $5/12$. For $5/12<\alpha'<\alpha$,
$$
 \sum_i p_i^{\alpha'} h_i
 \le H_8^{1/8}\left(\sum_i p_i^{(\alpha'-1/8)8/7}\right)^{7/8}
 \le H_8^{1/8} C^{7/8}.
$$
A source with $E_i>W$ thus costs an extra factor at most $e^{-(\alpha-\alpha')MaW}$. For (2) the diagonal components have the same bound with exponent $(M-2r-n'+D_1)/M$, close to one, and cross components follow by Cauchy–Schwarz. The estimates work at all corners of a smaller box, giving exponential moments there for the absolute weights. Truncate at a nonlimiting energy, pass to the limit with finitely many ranks, then remove the truncation. This proves that the extracted measures are exactly the discrete expansions over the finite limiting levels, with actual physical variations in the transforms. The limit exponents $ra$ and the gaps in physical units are used in these expansions.

The assumed fixed-$k$ convergence determines these two measures independently of extraction. Indeed the transforms are analytic in a tube around the imaginary axes. Equality on an open real box gives equality on the imaginary axes one coordinate at a time, hence equality of the measures by Fourier uniqueness. In particular let $M_k(d\omega)$ denote the common two-slab matrix measure, and let $G_{\omega,\alpha}$ denote the atom of the four-slab measure for label $\alpha$ at $(\omega,0,\omega)$. Singleton masses are taken **after** passage to the limiting measures.

For each fixed finite list $M_k$ tends weakly to $\mu$ as $k\to\infty$. The two-slab input at small positive and negative variations bounds both exponential tails uniformly on the outer tail of volumes. Subsequence compactness and uniqueness of the limiting transform on a smaller interval prove the assertion for the diagonals and then by polarization for all entries. In particular $\operatorname{tr}M_k((-\infty,0])\to0$.

## 3. A simultaneous bound at a frequency

Write $M_\omega=M_k(\{\omega\})$. Work in any one extraction. For a finite limiting energy $e$ denote its set of ranks by $I_e$, its individual probability by $p(e)$, and set
$$
 D^\alpha_{e,\omega}=
 e^{d_0 e-2b(e+\omega)}
 (A_\alpha)_{I_{e+\omega},I_e}^{*}
 (A_\alpha)_{I_{e+\omega},I_e},\qquad d_0=\lim Da .
$$
Use zero for a missing destination. The diagonal of $M_\omega$ and $G$ have the forms
$$
 (M_\omega)_{\alpha\alpha}=\sum_e p(e)\operatorname{tr}D^\alpha_{e,\omega},\qquad
 G_{\omega,\alpha}=\sum_e p(e)\operatorname{tr}[(D^\alpha_{e,\omega})^2]\ge0. \tag{7}
$$
The middle zero in the frequency triple forces the two sources to have equal limiting energies. Keeping every term within that level yields the trace of the square, including cross terms. The two destination energies are both $e+\omega$. Positivity in (7) is specific to these atoms.

For positive $\omega$, let $B_\omega$ be the matrix part of $M_\omega$ from the true ground index $i=0$ alone. It is the limiting Gram contribution at absolute energy $\omega$ of $\sqrt{p_0} V$, with the columns in (4). Other indices may converge to zero energy as well. All contributions except the one from the true ground still use total source probability at most $q_k$. Weighted Cauchy–Schwarz over the remaining diagonal entries in (7), using $\sum_i D_{ii}^2\le\operatorname{tr}D^2$ for a Hermitian block, gives
$$
 0\preceq M_\omega-B_\omega,\qquad
 \operatorname{tr}(M_\omega-B_\omega)\le
 \epsilon_\omega:=\sqrt{q_k}\sum_{\alpha=1}^d\sqrt{G_{\omega,\alpha}} . \tag{8}
$$
This is a common error budget even when $B_\omega$ varies with the extraction.

To sum the budgets, use **one** extraction for all the $G$ at once. The triangle inequality and the bound of the Hilbert–Schmidt norm by the trace for positive matrices give, label by label,
$$
 \sum_\omega\sqrt{G_{\omega,\alpha}}
 \le\sum_e\sqrt{p(e)}\sum_\omega\operatorname{tr}D^\alpha_{e,\omega}
 \le C_k^{3/4}\big(\limsup_N H_{4,\alpha}\big)^{1/4}.
$$
The last step follows from (6) by nonnegative truncation. In particular
$$
 \mathcal E_{k,d}:=\sum_{\omega>0}\epsilon_\omega
 \le \sqrt{q_k}\,C_k^{3/4}\sum_{\alpha=1}^d
                   \big(\limsup_N H_{4,\alpha}\big)^{1/4}\to0 \tag{9}
$$
for each fixed list. This handles arbitrarily many distinct frequencies. Bounding the number of atoms by a constant independent of $k$ would not be justified.

## 4. Repairing the columns while preserving their norm asymptotics

At fixed $k,d$ choose finitely many positive atoms $F$ leaving omitted trace mass
$$
 \tau=\operatorname{tr}M_k(\mathbb R\setminus F)
 \le\operatorname{tr}M_k((-\infty,0])+1/k .
$$
For each $\omega\in F$ choose disjoint positive energy windows $I_{\omega,N}$ shrinking to $\omega$ sufficiently slowly. Let $W=\sqrt{p_0}V$ as a column map, $W_\omega=P_{I_{\omega,N}}W$ using the **absolute** lattice energy projection, and $C_{\omega,N}=W_\omega^*W_\omega$. The windows can be chosen on the full sequence so every cluster value $C_\omega$ obeys
$$
       0\preceq C_\omega\preceq M_\omega,\qquad
       \operatorname{tr}(M_\omega-C_\omega)\le\epsilon_\omega. \tag{10}
$$

Here are details since shrinking windows could otherwise discard a moving level. First take fixed disjoint intervals about the atoms with endpoints carrying no mass of $M_k$. On any extraction the Gram limit in such an interval is the contribution of the true vacuum source to (2) there. Indeed the source is fixed, destination tails are controlled as in §2, and the interval is away from zero. An endpoint without thermal mass cannot carry positive vacuum weight, since the latter is dominated by the thermal measure. Thus every such limit dominates $B_\omega$ and is bounded above by $M_k(I)$. In particular its trace is at least $\operatorname{tr}M_\omega-\epsilon_\omega$. Take a nested sequence of these fixed windows approaching the atoms. At stage $j$ enforce the upper matrix bound up to $j^{-1}$ times the identity and the trace lower bound up to $j^{-1}$ on the entire sufficiently fine mesh tail. If either failed a subsequence would have an extraction violating the fixed-window result. Taking increasing mesh cutoffs for the finitely many windows gives (10).

Let $P_\omega$ now denote a projection in the **label** space $\mathbb C^d$, onto eigenvalues of $M_\omega$ strictly larger than $2\epsilon_\omega$, and put $S_\omega=P_\omega M_\omega P_\omega$. For brevity write $P=P_\omega$. Define
$$
 J_\omega=W_\omega P(PC_{\omega,N}P)^{-1/2}S_\omega^{1/2}. \tag{11}
$$
Use the inverse only on the range of $P$, with zero output on a zero range. It exists eventually by (10), including when $\epsilon_\omega=0$ since the retained subspace then has strictly positive minimum eigenvalue if nonempty. Choices on finitely many earlier meshes do not matter.

The Gram matrix of $J_\omega$ is exactly $S_\omega$. In any extraction with Gram limit $C_\omega$, the squared Hilbert–Schmidt error tends to
$$
 \operatorname{tr}((1-P)C_\omega)+
 \|(PC_\omega P)^{1/2}-S_\omega^{1/2}\|_{\rm HS}^2
 \le(2d+1)\epsilon_\omega .
$$
The equality uses the polar isometry of $W_\omega P$. The two errors act on orthogonal label subspaces. For $0\preceq A\preceq B$, the square-root difference squared in Hilbert–Schmidt norm is at most $\operatorname{tr}(B-A)$. Indeed $\sqrt A\preceq\sqrt B$ follows by integrating $X(t+X)^{-1}$ against $dt/(\pi\sqrt t)$, and $\operatorname{tr}\sqrt A\sqrt B\ge\operatorname{tr}A$. This step does not assume commuting Gram matrices.

Let $J=\sum_{\omega\in F}J_\omega$. The trace of $W^*W$ is at most the trace of (2) at the base gap because the ground contribution there includes the possible vacuum component. By (10) the squared Hilbert–Schmidt norm outside the windows has limsup at most $\tau+\mathcal E_{k,d}$. Orthogonality of the windows gives
$$
 \limsup_N\|J-W\|_{\rm HS}^2\le \tau+(2d+2)\mathcal E_{k,d}. \tag{12}
$$
Since $q_k\to0$ and $\limsup_N\|W\|_{\rm HS}$ stays bounded for fixed $d$ on the outer tail, $W$ may be replaced by $V$ in the assertion of asymptotically zero error. No closeness of arbitrary eigenvectors across lattices has been assumed.

At fixed $k,d$ the time pairing has the literal inner limit
$$
 \lim_{N,\ ma\to t}J^*T^m J
       =\sum_{\omega\in F} e^{-t\omega} S_\omega ,\qquad t\ge0,
$$
by spectral localization on finitely many bounded windows. The total discarded trace of $M_k$ is at most $\tau+2d\mathcal E_{k,d}$. For positive energies the multiplier is at most one. On the nonpositive half-line one may use the bounded extension $e^{-t\max(E,0)}$ to pass to the outer weak limit since the target has no mass there. These estimates give (4) for fixed lists.

One sequence works on the whole countable span. Let $d=d(k)$ grow to infinity so slowly that $\tau+(2d+2)\mathcal E_{k,d}\to0$ and the fixed-list hypotheses apply at each chosen $k$. This is possible by the preceding fixed-list bounds. Set columns beyond that list temporarily to zero. For any fixed entry, the full thermal measure at large $k$ is independent of enlarging the list if the only change is empty padding at the vacuum end. Indeed the extra powers at that end cancel against the shortened exterior time in (2) by cyclicity. Equivalently require consistent fixed-list readings. Thus the same weak convergence applies to each fixed entry. For any fixed column its $W$-norm stays bounded in ordered upper limit, which suffices to remove $\sqrt{p_0}$. Linearity on the independent family then gives the result for all vectors in its algebraic span, for every time on the same sequence.

## 5. Short translates in place of spectral projections

For fixed $\delta>0$ and fixed $0<c<\delta/3$, the functions
$$
 x\mapsto x^u(1-x^c),\qquad 0<u<\delta/3,
$$
span a dense subspace of continuous functions on $[0,1]$ vanishing at both endpoints. A finite measure annihilating them, after multiplication by $1-x^c$, has a Mellin transform vanishing on an interval in the right half-plane. By analyticity it vanishes at every positive integer. Polynomial approximation leaves only endpoint support for the original annihilator. This proves the assertion by duality.

Apply this to $x=e^{-E}$. At stage $j$ of the window construction first approximate each fixed indicator by a continuous cutoff supported away from 0 and 1 in $x$. The squared error on $W$ is bounded by the two-slab trace mass of arbitrarily narrow boundary collars in positive energy. Indeed the absolute ground-source contribution is dominated by that measure. Boundary points have zero limiting mass. Choose the collars with continuity endpoints, then approximate the cutoff uniformly by the displayed functions. Replacing $u,c$ by forward integer time steps times $a$ is uniformly accurate in $x$ for fixed approximants. The time difference kills the vacuum exactly, so one can operate on the uncentered slab vectors as well.

For fixed $k,d$ the right multipliers in (11) are bounded on the eventual mesh tail by (10) and the positive minimum on each retained range. The same bounds apply to all sufficiently late window stages after increasing their mesh cutoffs as necessary. Hence the above errors can be made $o_N(1)$ for each fixed $k,d$ by the same slow diagonal construction. The new columns retain (4) by contractivity, although their finite-mesh Grams need no longer be exact. The time cost is below $\delta$. This refinement makes no assertion about numerical conditioning.

## 6. Relation to earlier work

[Yu and Qian, #4762, Proposition 4 and the discussion after it](https://github.com/hmyuuu/OP/blob/0a4e194404d911bc078cf221c05dbbe819e74731/problems/PC-141-YM-E8/proof.md) bound a difference between a thermal trace and a ground reading using separated insertions and purity. They explicitly distinguish a vanishing ordered upper error from existence of the literal inner limits. Here the two- and four-slab transforms give a summable, extraction-independent error for individual frequencies. Equations (10)–(12) then repair the physical columns on the full mesh sequence. The [finite example](example.md) shows why some adjustment can be necessary under these moment hypotheses.

[Yu, #4770, §4](https://github.com/hmyuuu/OP/blob/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md) controls excited traces under enlargement of rectangles. The [companion note](sections.md) adapts that argument for a sufficient test of (1). [Rubtsov, #5096](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096) treats the further passage from mixed to selected time pairings. The theorem here assumes a matched target and does not infer phase identification from an arbitrary mixture.
