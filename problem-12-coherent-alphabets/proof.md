# Coherent repetition beyond a binary alphabet

Denis Titov · Independent researcher · [OpenPhysics-Bench 12](https://openrsi.foundation/openrsi-physics/#task-bb84-capacity-threshold-v2)

## Scope and statements

Consider the Pauli channels with probabilities in the order $I,X,Y,Z$
$$
 ((1-q)^2,q(1-q),q^2,q(1-q))\qquad\text{and}\qquad (1-2q,q,0,q).
$$
Call these BB and TP. In this note the respective high-noise intervals are
$$
 \left[\frac{1-\sqrt{3/5}}2,\frac{1-1/\sqrt2}2\right],
 \qquad
 \left[\frac{1-\beta}4,\frac16\right],\qquad
 \beta^3+\beta^2+\beta=1,\quad 0<\beta<1 .
$$
The coherent information in nats is $I_c=S(B)-S(E)=-H(R|B)$, with $R$ purifying the input and $E$ the environment. The question is which restrictions on coding force $I_c\le0$. All results refer to the indicated input itself, without further optimization over a concatenated code.

**Theorem A (BB).** Throughout the closed BB interval fix any finite list of distinct product rays $U_i$ of the same finite length. For all sufficiently large $n$, every mixed state supported on
$$
 {\cal C}_n=\operatorname{span}\{U_i^{\otimes n}:1\le i\le m\}
$$
has $I_c<0$. The choice of $n$ is uniform over all logical matrices, even arbitrarily close to pure or with coinciding reference rays in the representation below. Pure states give zero. Below the left endpoint a suitable pair already achieves $I_c>0$ for all sufficiently large $n$, by [our earlier construction, Theorem 1][old]. Thus allowing any fixed finite coherent alphabet leaves the exact boundary for eventual success of this strategy unchanged.

**Theorem B (BB, changing lists).** More generally take $m=m_N$ product signals $u_i$ of length $N$, without any repetition requirement. Put
$$
 v_{ij,h}=1-|\langle u_{i,h},u_{j,h}\rangle|^2,\quad
 D_{ij}=\sum_h v_{ij,h},\quad
 \Gamma_{ij}=\frac1{125000}\sum_h v_{ij,h}^2,\quad
 F_N=5+N\log 10 .
$$
If $m\ge2$, sufficient finite conditions for the same strict sign on every mixed state of the span are
$$
 (m-1)\exp(-\min_{i\ne j} D_{ij}/200)\le1/8,\qquad
 \min_{i\ne j}(\Gamma_{ij}-\sqrt{2000D_{ij}})>\log(768m^4 F_N). \tag{1}
$$
In particular if $D_{ij}\ge\delta N$ for all distinct labels, $\delta>0$, it suffices asymptotically that
$\limsup N^{-1}\log m_N<\delta^2/500000$.
Indeed $\Gamma_{ij}\ge\delta^2N/125000$ and $D_{ij}\le N$. This permits exponential growth. The rate constant is deliberately conservative. Distinct fixed repeated signals have linear separation, which also proves A from B.

The [binary-word specialization](finite.md) supplies a constructive example of dimension $2^{26}$ at $N=4096$. The [symmetric input consequence](search.md) gives a necessary scale for approaching rays when looking for a positive example.

For TP we obtain [a separate extension](two-pauli.md). The full capacity thresholds in Problem 12 are left open. Closely spaced changing signals, general entangled signals and finite-length successes above these strategy boundaries pose no contradiction.

## 1. Two estimates imported from the binary problem

Here are the precise dependencies on [issue 1075][issue], a prior mathematical submission by the same author. For two labels let $B_i,E_i$ be the conditional outputs of the full product signal. For $p_i>0$ summing to one over all labels put $C_i=p_i B_i$, $S=\sum_i C_i$. Define
$$
 W_{F,ij}(s)=p_i^s p_j^{1-s}\operatorname{Tr} F_i^s F_j^{1-s},
 \qquad F=B,E,\quad 0\le s\le1 ,
$$
where zero powers project onto support. Let $s_{ij}$ minimize the receiver quantity, $w_{ij}=W_{B,ij}(s_{ij})>0$. In either interval we use
$$
 W_{E,ij}(s_{ij})\le e^{-\Gamma_{ij}} w_{ij},\qquad
 e_{ij}(P)\ge \tfrac14 w_{ij}\exp(-\sqrt{2000D_{ij}}), \tag{2}
$$
where $e_{ij}(P)=\operatorname{Tr}C_i(I-P)+\operatorname{Tr}C_j P$ for any binary test $0\le P\le I$. The two weights need not sum to one.

* The first follows by multiplying the [one-site Petz inequality (P1)][petz] at the **same** $s$ over sites. The difference of the unweighted overlaps is at least $v^2/125000$ and the receiver overlap is at most one.
* The second is the weighted test estimate in [section 3 of the binary proof][binary], with the constants recalled here. In receiver eigenbases take the two classical arrays of weighted eigenvalues times squared basis overlaps. Their minimum sum is at most twice the binary error by splitting each inner product with $P+(I-P)$, squaring, and using $P^2\le P$. Tilt these arrays by exponents $s_{ij},1-s_{ij}$ and divide by $w_{ij}$. The log likelihood ratio has variance at most $1000D_{ij}$ by the single-site bound in [section 4][old]. The prior adds only a constant. Its mean is zero at an interior minimum, nonnegative at zero and nonpositive at one. Chebyshev retains at least half the mass within $\sqrt{2000D_{ij}}$ of the mean. On this event the ratio of the minimum to the geometric mean is at least $\exp(-\sqrt{2000D_{ij}})$, using only the needed one-sided inequality at an endpoint.

The analytic inputs above should be reviewed along with this note. No independent validation of issue 1075 is assumed.

## 2. Purification and the two energies

Use a minimal reference and write any purification in the form
$$
 Z^{-1/2}\sum_i\sqrt{p_i}\,r_i\otimes u_i,\qquad \|r_i\|=1 .
$$
Normalize the sum of squared coefficient norms to one before using the normalization $Z$ of the displayed vector. Drop zero coefficients. Put
$$
 P_i=r_i r_i^\dagger,\qquad h_{ij}=r_j^\dagger r_i,\qquad
 d_{ij}=\sqrt{1-|h_{ij}|^2}=\|P_i-P_j\|_F/\sqrt2 .
$$
Here the subscript $F$ on a norm means Frobenius norm. A mixed input requires some $d_{ij}>0$.

Write $V_i:B\to E$ for the adjoint of the matrix of joint output amplitudes (rows indexed by $B$), including $\sqrt{p_i}$. Thus $V_i V_i^\dagger=p_i E_i^{\mathsf T}$, up to the fixed choice of bases. Set
$$
 X_{ij}=V_i^\dagger V_j=\sqrt{p_i p_j}\,{\cal B}(u_i u_j^\dagger),
 \qquad X_{ii}=C_i,\qquad
 A=\sum_{ij}r_i r_j^\dagger\otimes X_{ij},\qquad M=\sum_{ij}h_{ij}X_{ij}.
$$
Here $\mathcal B$ is the full receiver channel, $M=\operatorname{Tr}_R A$ and $Z=\operatorname{Tr}M$.
The floor $S\ge10^{-N} I$, $M\ge Z10^{-N}I$ follows from [the dephasing argument][binary]. Indeed each one-letter channel dominates $0.4$ times the equal mixture of complete $X,Z$ dephasings in completely positive order. That mixture prepares a state at least $I/4$ and is measure and prepare, so conditioning and induction give the product bound for every input.

For $H>0$ put $R_H=(H+tI)^{-1}$, $\mathcal L_H(Y)=\int_0^\infty R_H Y R_H\,dt$. On reference blocks extend the map by the identity. As in [the binary proof][binary] the tangent inequality for the operator logarithm gives
$$
 Z H(R|B)\ge Q(A)=\operatorname{Tr} M-\operatorname{Tr} A\mathcal L_M(A)
             =\int_0^\infty T(t)\,dt ,
$$
$$
 T(t)=\sum_{ijkl}(h_{ij}h_{kl}-h_{il}h_{kj})
                    \operatorname{Tr}X_{ij} R_M X_{kl}R_M . \tag{3}
$$
Indeed, apply the tangent at $I_R\otimes M/Z$ to $A/Z$ and use $\mathcal L_M(M)=I$. Singular inputs follow by a limit. In the integrand we expanded $\operatorname{Tr} M R_M M R_M$ for the first term.

Stack $V_i$ vertically into $V$ and put $K_H=V R_H V^\dagger$. At each $t>0$ define
$$
 I_H(t)=\sum_{il}d_{il}^2\|(K_H)_{il}\|_F^2,\qquad
 J_H(t)=\sum_{ij}d_{ij}^2\|R_H^{1/2}X_{ij}R_H^{1/2}\|_F^2 .
$$
We write $\bar I_H,\bar J_H$ for their integrals. All pair sums use ordered pairs.

## 3. Transverse supports

Let $\Pi_i$ project onto $\operatorname{ran} V_i$ and let $a_{ij}=\|\Pi_i\Pi_j\|$, with the operator norm. Suppose
$$
 \epsilon=\max_i\sum_{j\ne i}a_{ij}\le1/8.
$$
We prove the following pointwise estimate, also valid for unnormalized maps restricted to a receiver subspace:
$$
 T(t)\ \ge\ I_S(t)/16-3m^2 J_S(t). \tag{4}
$$

The terms in (3) with $i=j,k=l$ contribute exactly $I_M(t)$. For every other term the absolute value of its coefficient is bounded by
$$
 d_{ik}d_{jl}\le d_{ij}d_{kl}+d_{il}d_{kj}.
$$
The first bound is Cauchy–Schwarz on the two exterior products of reference vectors. The second is Ptolemy's inequality in Euclidean space for the four projectors. For instance invert three points about the fourth and apply the triangle inequality, using $\|x/\|x\|^2-y/\|y\|^2\|=\|x-y\|/(\|x\|\|y\|)$ and continuity at coincidences.

For the first product of distances apply Frobenius Cauchy–Schwarz to the two whitened $X$ matrices. Summing costs at most $m^2 J_M(t)$. For the second write the trace as $\operatorname{Tr}(K_M)_{il}^\dagger(K_M)_{jk}$. Its modulus is at most
$$
 a_{ij}a_{lk}\|(K_M)_{il}\|_F\|(K_M)_{jk}\|_F ,
$$
by inserting the range projections at each end. On the pair indices $(i,l),(j,k)$ the nonnegative symmetric matrix of coefficients $a_{ij}a_{lk}$ with its diagonal deleted has row sums at most $2\epsilon+\epsilon^2$. Hence the cost is at most $(2\epsilon+\epsilon^2) I_M(t)$. In particular
$$
 T(t)\ge I_M(t)/2-m^2 J_M(t). \tag{5}
$$

To change the resolvent without losing uniformity for nearly pure inputs let $G$ have diagonal blocks zero and off-diagonal blocks $h_{ij}\Pi_i\Pi_j$. Then $\|G\|\le\epsilon$, $S=V^\dagger V$, $M=V^\dagger(I+G)V$. With $c=1-\epsilon$ one has $M\ge cS$, $J_M\le c^{-2}J_S$, $\|K_S\|\le1$, $\|K_M\|\le1/c$. Use the block diagonal operator $D$ with blocks $P_i\otimes I_E$, suppressing identity factors for all other operators. We have
$$
 \|[D,K_H]\|_F^2=2 I_H(t),\qquad K_S-K_M=K_S G K_M.
$$
Take a commutator of the second identity. The middle term satisfies
$$
 \|K_S[D,G]K_M\|_F
 \le c^{-1}\left\|\sum_{ij}h_{ij}(P_i-P_j)\otimes
                    R_S^{1/2}X_{ij}R_S^{1/2}\right\|_F
 \le c^{-1}m\sqrt{2J_S(t)}.
$$
Indeed the outer factors are $V R_S^{1/2}$ and $R_S^{-1/2} R_M V^\dagger$ of norms at most $1$ and $1/c$ respectively, by $R_M\le R_S/c$. Consequently
$$
 (1-\epsilon/c)\sqrt{I_S(t)}
 \le (1+\epsilon)\sqrt{I_M(t)}+(m/c)\sqrt{J_S(t)} .
$$
It follows that $I_S(t)\le 8 I_M(t)+8m^2 J_S(t)$, which together with (5) proves (4).

## 4. Recovering the sign

First,
$$
 \bar I_S=\sum_{ik}d_{ik}^2\operatorname{Tr} C_i\mathcal L_S(C_k)
 \ \ge\ \tfrac1{16}d_{ij}^2 w_{ij}\exp(-\sqrt{2000D_{ij}}) \quad(i\ne j). \tag{6}
$$
The positive operators $\mathcal L_S(C_k)$ sum to the identity. Decide between $i,j$ from outcome $k$ by taking the nearer reference ray. A wrong decision for $i$ requires $d_{ik}\ge d_{ij}/2$ and similarly for $j$. Now apply (2).

Next,
$$
 \bar J_S\le F_N\sum_{i\ne j}d_{ij}^2 W_{E,ij}(s_{ij}). \tag{7}
$$
Indeed $W_{E,ij}(s)=\operatorname{Tr}X_{ij}^\dagger C_i^{s-1}X_{ij} C_j^{-s}$ by the polar decompositions of $V_i,V_j$. The contribution without the distance factor at $t$ is bounded by $W_{E,ij}(s)/t$ using
$R_S\le (C_i+tI)^{-1}\le t^{-s} C_i^{s-1}$
on the left and $R_S\le t^{s-1}C_j^{-s}$ on the right. Below $t_0=10^{-N}$ compare both resolvents to twice their value at $t_0$ and above one use $t^{-2}\|X_{ij}\|_F^2\le t^{-2}W_{E,ij}(s)$. This gives (7).

By (2), (6) and (7),
$$
 \bar J_S\le16m^2 F_N \max_{i\ne j}\exp(-\Gamma_{ij}+\sqrt{2000D_{ij}})\,\bar I_S .
$$
For a mixed state $\bar I_S>0$. The second condition in (1) now gives strict positivity after integration of (4).

## 5. Why the support estimate holds for BB

For a qubit ray $u$, the one-site range consists of the vectors
$(\sqrt{\pi_a}\,\langle u|\sigma_a|b\rangle)_a$
as $b$ varies, where $\pi$ are the Pauli probabilities. Before weighting, the Hilbert–Schmidt orthogonality of the four Pauli matrices identifies these planes, up to a common unitary and scale, with $\bar u\otimes\mathbb C^2$. Thus the squared distance of every unit vector in one plane from the other is $v$. After invertible diagonal weighting the squared relative distance is **at least** $v\pi_{\min}/\pi_{\max}$. This follows by minimizing the norm of the weighted difference and bounding the new norm of the first vector above. In the BB interval the ratio is at least $1/100$. The norm of the product of the projections is thus at most $\sqrt{1-v/100}\le e^{-v/200}$. Tensor products multiply these norms. The first condition in (1) gives the required row sum, completing the proof.

[issue]: https://github.com/OpenRSI-Foundation/physics-commons/issues/1075
[old]: https://github.com/DTitovAI/physics-commons-research/blob/b959218bede88915edb11c3defb2879c46493d40/problem-12-coherent-repetition/proof.md
[petz]: https://github.com/DTitovAI/physics-commons-research/blob/b959218bede88915edb11c3defb2879c46493d40/problem-12-coherent-repetition/petz.md
[binary]: https://github.com/DTitovAI/physics-commons-research/blob/b959218bede88915edb11c3defb2879c46493d40/problem-12-coherent-repetition/span.md
