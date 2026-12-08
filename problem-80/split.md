# A sharp 5/8 theorem for split analyzers

The [uniform bound](proof.md) does not assume an exact split. Here is a stronger conclusion with additional conditions. The class includes the known six-mode analyzer, its vacuum fan-outs and arbitrary unitary transformations of the two occupied ancillary modes before their injection into opposite sectors.

## Hypotheses

There is a partition of the detector modes into two sectors, with orthonormal bases of the three input subspaces $A,B,C$ such that the output columns $A_s,B_s,C_s$ are supported in sector $s$, for $s=+,-$. The two ancillary **input photons** occupy orthogonal modes in $C$, with no requirement that these are the chosen sector basis. Thus (15) of the main proof holds. Arbitrary numbers of additional vacuum modes are allowed.

For a sector, suppress its index, write $a,b,c$ for its three unit orthogonal columns, and let $J=\{i:c_i\ne0\}$. A subscript $J$ restricts a column to those modes. Define

$$
m_J=\|a_J\|^2\|b_J\|^2+|\langle a_J,b_J\rangle|^2 .
$$

**Theorem.** The success probability is at most $5/8$ if either of the following holds:

1. In at least one sector $m_J\le1/2$. In particular this holds whenever the two restricted signal columns are linearly dependent, including every case with at most two nonzero output coordinates of that sector's ancillary column.
2. In both sectors, on $J$ the powers satisfy $|a_i|^2=p|c_i|^2$, $|b_i|^2=r|c_i|^2$ for some nonnegative constants $p,r$ that may depend on the sector. Phases are arbitrary, subject only to the column orthogonality, and the powers outside $J$ are unrestricted.

The theorem also applies when any maximally entangled effect is counted. The bound is attained by the six-mode example below. We make no claim here for arbitrary sector-preserving optics without these extra conditions.

## Proof

For successful patterns the two product inputs $++$ and $--$ have equal probabilities. Their photon counts in the positive sector can agree only at two. On this tie, $++$ contributes a signal pair $|a b\rangle$ in the positive sector and a repeated ancillary mode $|c c\rangle/\sqrt2$ in the negative sector, with squared branch weight $q$. For $--$ the roles interchange, again with weight $q$, where $q\le1/2$. There is one branch per input on the tie. Nothing is assumed about interference for the other two product inputs.

For each sector the ordered detector pair laws of the signal and repeated ancillary states are respectively

$$
U(i,j)=\tfrac12|a_i b_j+a_j b_i|^2,\qquad V(i,j)=|c_i c_j|^2.
$$

Both sum to one. Ordering a distinct click pair at random preserves all relevant equalities. On $J^2$ let $T=U/V$ and $p_s(t)=\Pr_{V_s}(T_s=t)$. Pairs outside $J^2$ cannot contribute a positive common weight. The total common weight for either of the two equal-input states on successful patterns is bounded by $qM$ where

$$
M=\sum_{t>0} t\,p_+(t)p_-(t).
$$

Indeed equality of pattern probabilities forces equality of the two ratios whenever $q>0$. When $q=0$ the common probability vanishes. The trace averaged over the four product inputs is the same as the Bell average. Each of the other two inputs contributes at most one, hence

$$
P\le(2+2q M)/4 .
$$

For hypothesis 1, $M\le\sum_t t\,p_s(t)=m_J$ in either sector. If $a_J,b_J$ are collinear their squared norms sum to at most one by Bessel's inequality, so $m_J=2\|a_J\|^2\|b_J\|^2\le1/2$. If $|J|\le2$ both restrictions lie in the at most one-dimensional orthogonal complement of $c_J$ in that sector's active coordinates.

For hypothesis 2, it suffices by Cauchy–Schwarz to show $\sum_{t>0} t p_s(t)^2\le1/2$ separately. If $pr=0$ this is immediate. Otherwise draw $i,j$ independently with probabilities $|c_i|^2$. Write $\theta_i$ for the phase of $a_i\overline{b_i}$. Then

$$
T=pr[1+\cos(\theta_i-\theta_j)],\qquad
\mu=\mathbb E T=pr+|\langle a_J,b_J\rangle|^2\le\sqrt{pr}.
$$

For the last bound put $g=\sqrt{pr}$. The squared inner product is at most $\min(pr,(1-p)(1-r))\le\min(g^2,(1-g)^2)$ by orthogonality of the full columns. If $g\le1/2$ then $2g^2\le g$. Otherwise $g^2+(1-g)^2\le g$.

Let $\pi$ be the probability distribution of the phase on the circle and put $w=\sum_\theta \pi(\theta)^2$. The largest possible ratio $2pr$ has mass $w$. Any fixed phase difference has probability at most $w$ by Cauchy–Schwarz between $\pi$ and its translate. Every other value of the ratio comes from at most two differences, so has mass at most $2w$. Consequently

$$
\sum_{t>0}t p_s(t)^2
\le 2pr\,w^2+2w(\mu-2pr\,w)
=2w(\mu-pr\,w)\le \frac{\mu^2}{2pr}\le\frac12.
$$

This proves the bound in both cases. It uses a constraint on equality of the full detection probabilities inside the sector with two photons on each side.

## Attainment

A real representative of the half Ewert–van Loock scheme described by [Olivo and Grosshans, Fig. 1](https://arxiv.org/pdf/1806.01243) has the following matrix, with input columns ordered $A_+,A_-,B_+,B_-$ and the two independent occupied ancillary inputs:

$$
\frac12\begin{pmatrix}
1&0&1&0&1&1\\
0&1&0&1&1&-1\\
\sqrt2&0&-\sqrt2&0&0&0\\
0&\sqrt2&0&-\sqrt2&0&0\\
1&0&1&0&-1&-1\\
0&1&0&1&-1&1
\end{pmatrix}.
$$

The odd rows are the positive sector. The sum and difference of the two ancillary columns, normalized by $\sqrt2$, give the sector basis of $C$. In each sector the two signal columns restricted to the two active ancillary coordinates coincide, with squared norm $1/2$ each. Thus both hypotheses hold. [The exact enumeration](verify.py) checks all 126 four-photon occupations and gives the four Bell success probabilities $1/4,1/4,1,1$, for mean $5/8$. The construction is a reference example, not a new circuit.
