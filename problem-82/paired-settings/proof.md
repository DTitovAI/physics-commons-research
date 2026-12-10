# Extra measurement settings in the weak-entanglement limit of the Eberhard construction

Research note for OpenPhysics-Bench Problem 82, 10 December 2026. The result concerns the full Bell table with independent losses on the two arms. It is an exclusion theorem for a class of settings. The existence of a two-qubit violation at 66% in the full problem remains open here.

## Statement

Let the state be $(|00\rangle+q|11\rangle)/\sqrt{1+q^2}$, $0<q<1$. A setting with complex slope $z$ has plus eigenvector $(z|0\rangle+|1\rangle)/\sqrt{1+|z|^2}$. Write $w$ for Bob's slopes. Each side uses a fixed finite number of binary projective settings. The detector independently replaces either ideal output by $?$ with probability $1-\eta$. All trials are retained.

**Theorem.** On each side, allow any combination of the following settings as $q\downarrow0$, after exchanging plus and minus at an individual setting if needed.

1. A measurement in the Schmidt basis, with its rare outcome named plus ($z=0$).
2. A setting that approaches this axis with $|z|\to0$ and $q/|z|\to0$.
3. A setting whose slope stays in a fixed compact annulus $0<c\le |z|\le C<\infty$.

Bob has the same three options with $w$ in place of $z$. The phases can depend arbitrarily on $q$. For all sufficiently small $q$ the full behavior is local at $\eta=2/3$, and hence at every smaller efficiency, including $33/50$. The range of sufficiently small $q$ may depend on the chosen family. An absent Schmidt-axis setting can be added for the proof and dropped afterwards. Duplicate axis measurements can share a local output.

**Finite bound.** With up to eight settings per side *including the axis*, if every other setting satisfies $\sqrt q/2\le|z|,|w|\le2\sqrt q$ (the inequality applies to each slope on its respective side), then the conclusion holds throughout $0<q\le1/350$. This bound is uniform in all slopes and phases in the stated range.

The two-setting example $z=0,\sqrt q$ and $w=0,-\sqrt q$ violates the Clauser–Horne inequality for $\eta>2(1+q)/(3+q)$, approaching $2/3$ from above. Consequently, if these two settings are retained and the extra settings meet the theorem, the limiting critical efficiency is exactly $2/3$. Additional settings of these types cannot give a 66% violation by taking $q$ arbitrarily small. Settings at the scale $|z|\asymp q$, general settings at finite $q$, and other constructions remain available. [Eberhard's original loss threshold](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.47.R747) · [Public problem](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit)

## Constructing the rare outcomes

Fix $\eta=2/3$, $s=1-\eta=1/3$. Call the first two kinds of settings singular and use index 0 for the axis on each arm. The third kind will be called regular. For singular settings denote the measured single-plus probabilities by $a_i,b_j$ and the measured double-plus probability by $\gamma_{ij}$. Directly from the state,

$$
a_i=\eta\frac{|z_i|^2+q^2}{(1+q^2)(1+|z_i|^2)},\qquad
\gamma_{ij}=\eta^2\frac{|q+z_i w_j|^2}{(1+q^2)(1+|z_i|^2)(1+|w_j|^2)}.
$$

Write $p=q^2/(1+q^2)$, $c=\eta^2p$, $d=\eta s p=c/2$ and $h(z)=1/(1+|z|^2)$. We first build a subprobability mixture of local response rules. Every setting has an assigned response in each rule. Separate draws at different settings are permitted and can all be sampled in advance.

| Weight | Alice axis | Bob axis | Other singular settings that click |
|---|---|---|---|
| $c/2$ | $+$ | $+$ | Alice's only |
| $c/2$ | $+$ | $+$ | Bob's only |
| $d$ | $+$ | $?$ | Bob's only |
| $d$ | $?$ | $+$ | Alice's only |

Each eligible singular setting gives $+$ with probability $h(z)$ or $h(w)$ and gives $-$ otherwise. Every other singular setting in the last column misses. On all four blocks each regular setting uses its usual erased measurement on $|1\rangle$. These four rules reproduce the entire conditional row and column for an axis plus. For example, given Alice's axis plus, the mass of Bob's non-axis singular plus is $(c/2+d)h(w)=c h(w)$, and the mass of Bob's miss is $c/2=d$. Both match the target. A non-axis singular plus in these blocks always faces an axis plus and misses at every opposing non-axis singular setting.

Next give each pair $i,j>0$ of singular settings its own block of weight $\gamma_{ij}$. Those two settings give plus and every other setting gives minus. All requested singular double-plus probabilities are now exact.

For each non-axis singular Alice setting let $T_i=\sum_{j\ {\rm singular}}\gamma_{ij}$. Exactly this much of its plus mass has been assigned. Give it a new block of weight $r_i=a_i-T_i$: Alice outputs plus at $i$ and minus elsewhere. At each Bob setting choose a distribution that gives the remaining target row $P(A_i=+,B_y=\cdot)$ divided by $r_i$, after subtracting previously assigned mass. Bob gives no singular plus in this rule. Construct the analogous blocks for Bob, which leave Alice's completed rows intact.

To see that each remaining conditional distribution is nonnegative, first consider a singular Bob setting. The required miss mass is $s a_i$. Between 0 and $T_i$ has already been used for misses. The simple condition $T_i\le s a_i$ suffices, because the remaining block has mass $r_i\ge(1-s)a_i\ge s a_i$. The plus entry is already exact and the minus entry is the remainder. For a regular Bob setting the conditional state given an ideal $A_i=+$ is proportional to $\overline{z_i}|0\rangle+q|1\rangle$. Since $q/|z_i|\to0$, both click outcomes in a regular basis have probabilities bounded away from zero uniformly for small $q$, and the conditional miss probability is $s$. Each required entry therefore exceeds the already used mass $T_i$ for small $q$. Indeed,

$$
\frac{\gamma_{ij}}{a_i}
\le 2\eta\big[(q/|z_i|)^2+|w_j|^2\big],
\qquad T_i/a_i\longrightarrow0.
$$

The sum only uses singular Bob settings and their number is fixed. The argument also holds with the parties exchanged. The completed submeasure $\nu$ now reproduces every cell involving any singular plus. Its mass $W$ is at most the sum of the singular plus singles on both arms, since every retained rule has at least one singular plus. Thus $W\to0$.

## Completing the behavior

Remove plus from the allowed alphabet of each singular setting. Keep all three outcomes for each regular one. Subtract $\nu$ from the target. The remaining pair tables $R_{xy}$ have total mass $r=1-W$, compatible singles $R_x,R'_y$, and are supported on the reduced alphabets. They converge uniformly to the products of the following reference distributions. At a singular setting take $\pi_x(-)=\eta,\ \pi_x(?)=s$. At a regular setting take the erased measurement probabilities on $|0\rangle$. Denote Bob's references by $\sigma_y$. The convergence follows because the state approaches $|00\rangle$, singular directions approach the axis, and $W\to0$. The references can depend on $q$ and each allowed reference probability has a uniform positive lower bound.

An explicit joint distribution over all local response strings is obtained from the product of these reference distributions. At strings $e,f$ multiply this product by

$$
r+\sum_x U_x(e_x)+\sum_y V_y(f_y)+\sum_{xy} H_{xy}(e_x,f_y),
$$

where $U_x=R_x/\pi_x-r$, $V_y=R'_y/\sigma_y-r$, and $H_{xy}=R_{xy}/(\pi_x\sigma_y)-U_x-V_y-r$. Each one-setting correction has zero reference mean. Each two-setting correction has zero reference mean in either argument separately, by compatible marginals. Summing over the other settings therefore recovers exactly $R_{xy}$. The displayed density tends uniformly to 1 since there are finitely many settings and every correction tends to zero. It is positive for all sufficiently small $q$. Combining it with $\nu$ proves locality. At lower efficiency, independently discard each surviving click with probability $1-\eta'/(2/3)$.

## An explicit uniform interval

When all settings are singular, it suffices to have $T_i\le s a_i$ and its Bob counterpart, and $W\le s^2$. Here is a dimension-independent way to complete the residual distribution. Refine a local rule in $\nu$ to a deterministic response string. Denote its setting-by-setting miss bits by $d_x$ and $d'_y$. Allocate it a total block of mass equal to its original weight divided by $s^2$. Draw independently on each side a flag of probability $s$. On a flagged side keep the original miss bits. On an unflagged side choose miss at setting $x$ with probability $(s-s d_x)/(1-s)$, and likewise on Bob's arm. Given the original response string each setting now misses with probability $s$, and misses are independent across the arms. When both flags occur keep all original outputs. In the other cases give minus for every non-miss. The two flags may be sampled as shared hidden data before the settings are selected. This retains exactly the original weight of each plus-containing rule. Fill any unallocated mass with independent misses and otherwise minus. The resulting local distribution has the required miss marginals and joint misses. Together with the already fixed plus rows and columns this determines all nine cells.

If the slopes obey the finite bound's hypotheses, $T_i/a_i\le 2\eta\cdot 8(4q+4q)=(256/3)q$. Each side contributes at most one axis of single-plus probability $\eta q^2$ and seven tilts of single-plus probability at most $\eta(4q+q^2)$. Therefore $W\le(2/3)(56q+16q^2)$. At $q=1/350$ the first estimate is less than $1/3$ and the second is less than $1/9$. Both are monotone in $q$.

As a further way to obtain the two-setting efficiency, write the Clauser–Horne gap for the indicated pair as $p[\eta^2(1+2/(1+q))-2\eta]$. The local bound is zero. This proves the upper half of the limiting-threshold statement.

The companion [exact replay](certificate.py) evaluates the quantum table and the local completion with rational arithmetic. The computer checks finite instances; the uniform and asymptotic statements follow from the constructions above.
