# An unbounded permutation gain with a pure shared state

Denis Titov · [PC-91713](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91713)

**Answer.** Yes. With $K$ different Schmidt weights the gain can approach $\log_2 K$ bits arbitrarily closely. One fixed geometric spacing already gives a gain of at least $\log_2 K-\log_2(81/49)$ for every $K\ge2$.

We use exactly the two separate maxima in [Xiaotian Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/17974). For a letter $x$, let $\omega_x$ be the joint channel output on $BR$ and put $\bar\omega=\sum_x p_x\omega_x$. The two objectives are

$$
\chi=S(\bar\omega)-\sum_x p_x S(\omega_x),\qquad
P=S(\bar\omega_B)+S(\psi_R)-\sum_x p_x S(\omega_x).
$$

Write $C_{\rm prod}=\max\chi$, $C_{\rm perm}=\max P$ and $G=C_{\rm perm}-C_{\rm prod}$. All logarithms are in base two. Resources, channels and letter ensembles below are finite.

## 1. Scales and the pure resource

Fix integers $K,b\ge2$. For $0\le i<K$ set

$$
d_i=b^{2i},\qquad m_i=b^{3(K-1-i)},\qquad \lambda=\log_2 b.
$$

Let $L=\bigoplus_i L_i$ and $R=\bigoplus_i R_i$, with both summands at $i$ of dimension $d_i$. For a strictly positive probability vector $w$ on the $K$ levels take the **single vector**

$$
|\psi\rangle=\sum_i\sqrt{w_i}\,|\Phi_i\rangle,\qquad
|\Phi_i\rangle=d_i^{-1/2}\sum_{a=1}^{d_i}|i,a\rangle_L|i,a\rangle_R .
$$

Use $\psi=|\psi\rangle\langle\psi|$ throughout. In particular $\psi_R$ has weight $w_i/d_i$ on each basis vector of $R_i$. The channel is pinching onto the mutually orthogonal sectors

$$
A=B=\bigoplus_{h=0}^{K-1}\bigoplus_{j=1}^{m_h} B_{h,j},\qquad
\dim B_{h,j}=d_h,\qquad
\mathcal N(M)=\sum_{h,j}\Pi_{h,j}M\Pi_{h,j}.
$$

Here $\Pi_{h,j}$ projects onto $B_{h,j}$. There are many channel sectors at a given scale, but just one reference block per scale. Let $I$ have law $w$ and define

$$
D=\sum_i w_i\log_2(m_i d_i^2)=\lambda(3(K-1)+\mathbb E I),\qquad
c_b=2\log_2\frac{1+b^{-1/2}}{1-b^{-1/2}} .
$$

We prove

$$
C_{\rm perm}\ge D+H(I),\qquad D\le C_{\rm prod}\le D+c_b,\qquad
H(I)-c_b\le G\le H(I).
\tag{1}
$$

The spacing of dimensions comes from the mixed-state example of K. Wang [1, §6.2, (6.35)], which uses $b=2$. In a pure state a competing encoder can retain coherence between scales. Sections 3 and 4 bound the entropy cost of this possibility uniformly in $K$.

## 2. A feasible ensemble

For each $i$ independently pick a uniform $j_i\in\{1,\ldots,m_i\}$. Use an isometry $L\to A$ sending each $L_i$ unitarily onto $B_{i,j_i}$. One may also choose a uniform shift and a uniform phase modulation of the cyclic basis within each $L_i$, independently, as part of the letter. These $d_i^2$ unitaries completely depolarize the block on averaging, since phases remove off-diagonals and shifts average the diagonal.

The channel removes the cross terms between distinct levels for each individual letter. The joint output has one pure maximally entangled branch of weight $w_i$ per level, so $S(\omega_x)=H(I)$. Direct sums give

$$
S(\bar\omega_B)=H(I)+\sum_i w_i\log_2(m_i d_i),\qquad
S(\psi_R)=H(I)+\sum_i w_i\log_2 d_i .
$$

Thus $P=D+H(I)$. With the block unitaries included, the mean joint output is maximally mixed within each chosen sector times its reference block, with weights $w_i/m_i$ after averaging over sectors. Its entropy is $H(I)+D$, giving $\chi=D$. The two separate lower bounds follow. A comparison of the two values on this particular ensemble alone would leave the maximization of $\chi$ unresolved.

## 3. Arbitrary encoders and the cost of coherence

Now take **any** ensemble of trace-preserving completely positive encoders, with classical letter $X$. The channel makes the output sector $F=(Y,J)$ classical, where $Y$ is its level and $J$ is the within-level sector index. Equivalently $B$ can be written as this classical flag and a quantum register $V$ supported on a $d_Y$-dimensional space, using a block isometry.

Let $\sigma_x$ be obtained from $\omega_x$ by pinching **only the reference** into the blocks $R_i$. Let $\chi_\Delta$ denote the Holevo objective of these pinched outputs. Reading the resulting block as $I$ defines a joint law of $(X,I,F)$. Explicitly its probabilities are $p_x\operatorname{Tr}[(\Pi_f\otimes\Pi^R_i)\omega_x]$. Since each encoder and the channel preserve trace, $\omega_{x,R}=\psi_R$ and $I$ has distribution $w$ independently of $X$. No independence of $I$ and $F$ is assumed.

**Coherence estimate.** We have

$$
\chi\le\chi_\Delta+H(I\mid F,X).
\tag{2}
$$

Indeed, pinching the mean cannot decrease entropy, since it is an average of phase unitaries. For the individual entropy increases, work separately in each positive-probability branch $(x,f)$. Purify its normalized state on $VR$ by a system $E$ and project $R$ into its blocks. For outcome $i$ with probability $r_i$, the conditional vector on $VRE$ is pure. If $\tau_i$ is its reduced state on $E$, the old entropy on $VR$ was $S(\sum_i r_i\tau_i)$ and the new one is $H(r)+\sum_i r_i S(\tau_i)$ by orthogonality on $R$. Their difference is at most $H(r)$ by concavity. The sector probabilities stay fixed, so averaging proves (2). This is an estimate on the original encoder, with no requirement that it measure a scale.

**Bound after pinching.** Write the Holevo difference as
$\chi_\Delta=S(B\mid R)_{\bar\sigma}-S(B\mid RX)_\sigma$,
using the common reference marginal. Here the last state includes the classical letter. Keeping only the readable label $I$ from $R$ and bounding the entropy within each sector gives

$$
S(B\mid R)_{\bar\sigma}\le S(B\mid I)_{\bar\sigma}
\le H(F\mid I)+\mathbb E\log_2 d_Y .
$$

For the other term use $S(F\mid RX)\ge0$, since $F$ is classical. This inequality also follows by adjoining a second classical copy of $F$ and applying strong subadditivity. Given $X,F,I$, the conditional entropy of $V$ given the remaining reference is at least $-\log_2 d_Y$ by Araki–Lieb and at least $-\log_2 d_I$ by nonnegativity of joint entropy. As $R$ already contains the block label in $\sigma$, the chain rule yields

$$
\chi_\Delta\le H(F\mid I)+
\mathbb E\log_2\!\left(d_Y\min\{d_I,d_Y\}\right).
\tag{3}
$$

This is the sector estimate of [1, Appendix C.4] before optimizing each row. Keeping the joint law is essential here. The argument allows discarded systems, splitting one reference block over many output sectors and a letter-dependent sector distribution.

## 4. Charging coherence to the difference of levels

The number of sectors gives $H(F\mid I)\le H(Y\mid I)+\mathbb E\log_2 m_Y$, and $H(I\mid F,X)\le H(I\mid Y)$. The dimensions were chosen so that at every pair of levels

$$
\log_2\!\left(m_h d_h\min\{d_i,d_h\}\right)
=\lambda\big(3(K-1)+i-|h-i|\big).
\tag{4}
$$

For $h\le i$ the exponent is $3(K-1)+h$, and for $h\ge i$ it is $3(K-1)+2i-h$. With the integer $Z=Y-I$, equations (2)–(4) give

$$
\begin{aligned}
\chi
&\le D+H(Y\mid I)+H(I\mid Y)-\lambda\mathbb E|Z|\\
&\le D+2H(Z)-\lambda\mathbb E|Z|.
\end{aligned}
$$

The second line uses $H(Y\mid I)=H(Z\mid I)$ and $H(I\mid Y)=H(Z\mid Y)$. Compare the law of $Z$ by relative entropy to the probability mass function on the integers

$$
q(z)=b^{-|z|/2}/A_b,\qquad A_b=\sum_{z\in\mathbb Z} b^{-|z|/2}
=\frac{1+b^{-1/2}}{1-b^{-1/2}}.
$$

Nonnegativity of relative entropy gives $H(Z)\le \log_2 A_b+(\lambda/2)\mathbb E|Z|$. Therefore $\chi\le D+c_b$ for every ensemble. Subtracting this **upper** bound on the separately optimized product value from the feasible permutation value proves the lower bound on $G$.

## 5. Sharpness and growth

For clarity we recall the block averaging upper bound of [1, Proposition 2]. Given any ensemble for $P$, enlarge its letters by applying, before the encoder, uniform block shifts and phase modulations as in §2 and independent random signs on the $L_i$. Each of these unitaries transfers through $|\psi\rangle$ to its block transpose on $R$. Hence each joint entropy and each output on $B$ is unchanged, so $P$ is unchanged. On the average input these rotations and signs leave a mixture of product states indexed by $I$, with the maximally mixed state on each corresponding reference block. After the encoders and channel the mean is still of the form

$$
\sum_i w_i\,\rho_{B,i}\otimes \Pi_i^R/d_i .
$$

Its mutual information is at most $H(I)$ by data processing from the common classical label. Since $P-\chi$ for this enlarged ensemble is exactly that mutual information, $C_{\rm prod}\ge C_{\rm perm}-H(I)$. The same argument on the Schmidt support works for any pure state grouped by equal Schmidt weights and any channel. This finishes (1).

Take $w_i=1/K$. At fixed $b=64$, the lower bound is $\log_2 K-2\log_2(9/7)$, which diverges. If instead $K$ is fixed, letting $b$ tend to infinity makes $c_b$ tend to zero. Thus the supremum over pure resources with exactly $K$ distinct positive eigenvalues of their reduced state and all finite channels is exactly $\log_2 K$. This is a statement about a supremum, with no claim of finite attainment.

For uniform weights and any fixed $b$, the constructed Schmidt rank is $r_K=(b^{2K}-1)/(b^2-1)$. The family has $G=\log_2\log_2 r_K+O_b(1)$, matching the growth order of the rank bound in [1, Proposition 2]. No infinite-dimensional input or channel is needed for any member.

## Sources and verification

1. Kun Wang, [Single-Letter Formulas for Bipartite-State-Assisted Classical Capacity with Local Operations and Global Permutations](https://arxiv.org/abs/2612.34512), Proposition 2, §6.2, Appendix C.4 and the first open question in §8. The step for pure assistance combines the conditional coherence estimate with the cost of changing level in (4).
2. Kun Wang and Masahito Hayashi, [Permutation Enhances Classical Communication Assisted by Entangled States](https://arxiv.org/abs/2001.01845), for the communication setting.

The [checks](check.py) include a case attaining the coherence cost, finite matrices with discarded environments, an isometric encoding with and without block averaging, and direct checks of (4). The upper bound for all encoders and the divergence follow from the inequalities above.
