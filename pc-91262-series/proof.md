# A computable sharp fraction for two-photon assisted telescopy

## 1. The value

We answer [PC-91262](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91262) by an absolutely convergent series of nonnegative rationals. We use the criterion in the [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11299) — a universal upper bound and a matching sequence of fixed circuits. The series is very expensive. It gives no decision here on equality to the particular tuned Fourier value. That additional identification would be stronger.

Here are finite arithmetic instructions for the numbers in the series. All index ranges and meshes are specified. For each integer $k\ge1$ set
$$
 m=36k^4,\quad Q=8k^8,\quad d=Q+8k^2.
$$
List the $m\times 3$ Gaussian integer arrays $A$ with real and imaginary parts from $-Q$ to $Q$ and all seven nonempty principal minors of $d^2 I-A^\dagger A$ nonnegative. Keep the zero array. For each ordered pair $A,B$ of listed arrays compute the following rational number using their raw rows:
$$
 R(A,B)=\frac{\displaystyle
 \sum_{u\in A,\ v,w\in B}\Phi(u;v,w)+
 \sum_{u\in B,\ v,w\in A}\Phi(u;v,w)}{8d^6}.
$$
Both pair indices run independently, with repetitions. For a triple use
$$
 \alpha=u_0(v_1 w_2+v_2 w_1),\qquad
 \beta=u_1(v_0 w_2+v_2 w_0)+u_2(v_0 w_1+v_1 w_0),
$$
$$
 C=\alpha\bar\beta,\quad D=(|\alpha|^2+|\beta|^2+\Re C)/2,\qquad
 \Phi=(\Im C)^2/D
$$
with zero assigned at $D=0$. This $D$ includes the interference term. Starting with zero, fold the list of scores into one number $a_k$ by replacing the accumulator $x$ at each score $y$ with $(x+y+|x-y|)/2$. Thus we retain the highest score. A first pair attaining it can be retained in lexicographic order. No real optimization oracle or unknown distribution enters a coefficient.

Set $k_j=8\cdot 2^j$, $L_{-1}=0$ and $L_j=\max(L_{j-1},a_{k_j})$. Our value and a bound on the full tail are
$$
 \boxed{\displaystyle
 \eta_*=\sum_{j=0}^\infty (L_j-L_{j-1}),\qquad
 0\le \eta_*-L_j\le \frac{984}{k_j^6}.}                         \tag{1}
$$
In fact $a_k\le\eta_*\le a_k+984/k^6$ for every $k$. Thus the number in (1) is itself a universal upper bound, and the following circuits converge to it. For each retained array $A$, use $A/d$ and append the three rows of the positive square root of $I-A^\dagger A/d^2$, and likewise for $B$. Complete the three columns at each site to a unitary with vacuum inputs. For the $L_j$ version use the best retained pair through step $j$. This prescription includes no randomization during observation.

The main quantitative ingredient, also useful independently of enumeration, is
$$
 0\le\eta_*-\eta_{36 k^4}\le864/k^6,                              \tag{2}
$$
where $\eta_m$ permits at most $m$ ports at each telescope with exact isometries. In particular, the port truncation error is $O(m^{-3/2})$. Plain independent sampling of whole frames gives only $O(m^{-1})$ in the argument below.

## 2. Row measures and the denominator at zero

For the one-stellar-photon model with the two specified shared photons, we use the ordered-row identity of [Huai-Ming Yu, #12283, Lemma 1](https://github.com/hmyuuu/OP/blob/175b2e89df0472b68e2936dfcf4abe5ff131797a/problems/pc-091262-stellar-interferometry-passive-optics/proof.md). For isometries the formula for $R$ above with $d=1$ gives exactly $\eta$. In the sector with one photon at the first telescope, distinct ports at the second have the two Fock amplitudes $\alpha/2,\beta/2$, with two orderings. At identical ports the polynomial coefficients halve and the Fock factor is $\sqrt2$, giving $\alpha/(2\sqrt2),\beta/(2\sqrt2)$ for the single ordering. The other sector exchanges the site roles and the source labels. Three photons on one side alone give no phase information. Scaling one row scales both amplitudes by the same factor per occurrence. The same formula on contractions counts the patterns using only the retained ports in a completed circuit.

Replace each nonzero row by a unit representative of its complex ray and give it weight equal to its original squared norm. The row measures $\mu,\nu$ have mass three and moment $\int u^\dagger u\,d\mu=I_3$, likewise for $\nu$. Conversely, finite measures with these moments give isometries by restoring the square roots of the weights. The repeated-port convention makes the formula exactly
$$
 8\eta=\int\Phi\,d\mu\,d\nu\,d\nu+\int\Phi\,d\nu\,d\mu\,d\mu.     \tag{3}
$$
All arguments below start with arbitrary finite circuits, with no uniform size bound.

Write $Z=(\alpha,\beta)^t$, $Z^\dagger H Z=D$ and $Z^\dagger J Z=\Im C$. Here $H$ has diagonal $1/2$, off-diagonal $1/4$, and $J$ has upper-right entry $i/2$, lower-left $-i/2$ and zero diagonal. In particular $I/4\le H\le3I/4$. The eigenvalues of $H^{-1/2}JH^{-1/2}$ are $\pm2/\sqrt3$, as follows from $\det(J-tH)$. Thus
$$
 K_t=2tJ-t^2H,\qquad \Phi(Z)=\max_{|t|\le2/\sqrt3} Z^\dagger K_t Z,\qquad
 \|K_t\|\le5.                                                     \tag{4}
$$
At a reference vector $Z_0$, fix $t_0=(Z_0^\dagger JZ_0)/D_0$ or zero if $Z_0=0$. Then
$$
 0\le\Phi(Z)-Z^\dagger K_{t_0}Z\le 4\|Z-Z_0\|^2.                  \tag{5}
$$
Indeed, at nonzero arguments the difference is $D(t-t_0)^2$ with $t$ the optimizing quotient. The difference of Rayleigh quotients for $y=H^{1/2}Z,y_0=H^{1/2}Z_0$ is bounded by $(4/\sqrt3)\sin\theta$, with $\theta$ the angle of the complex lines. The difference of the normalized rank-one projectors has eigenvalues $\pm\sin\theta$ on their span in the nonparallel case. Taking a trace against the whitened operator gives this bound. Now $\|y\|\sin\theta\le\|y-y_0\|$ and $\|H\|\le3/4$. For $Z=0$ both sides on the left vanish, and for $Z_0=0$ use $\Phi\le(4/3)D$. This controls cancellations even at a dark event.

## 3. Sparse frames that preserve the second moment

A group of rows with positive weights and moment $M$ admits a random reweighting on at most nine of its own rays with moment exactly $M$ for every realization and the original weights in expectation. Indeed the Hermitian $3\times3$ matrices form a real nine-dimensional space. If there are more than nine terms, a real linear dependence of their unit trace projectors has coefficients of both signs, by taking traces. Move the vector of weights along this dependence to either endpoint of the feasible interval. Choose the two probabilities so the mean move is zero. At least one weight vanishes at each endpoint. Iterate, retaining the conditional means. The total mass is always $\operatorname{Tr} M$.

As a check, sample $l$ such sparse whole frames independently on each side and average their measures. Distinct sample indices in the repeated site of (3) give their original expectation exactly. Equal indices contribute nonnegatively. Some choice therefore gives at least $(1-1/l)\eta$ with at most $9l$ ports per side. We next take advantage of small groups to improve the exponent.

Represent each ray in a chart by dividing by a component of largest modulus, then normalizing the resulting vector. Choose the first largest component on ties. The other two complex components before normalization have real coordinates in $[-1,1]^4$. Split each real interval into $k$ equal pieces with unique boundary assignment. There are at most $3k^4$ occupied cells. In each cell take the normalized chart center as reference. Every unit representative so chosen lies within $2/k$ in Euclidean norm of its reference. Before normalization this follows from the four coordinates, and along the line to the center the fixed component one keeps the norm at least one. The real derivative norm of normalization there is at most one.

Subdivide the mass in each cell into groups of mass at most $3/k^4$ by cutting consecutive weights, splitting a weight if needed. The number of groups is at most $3k^4+\sum m_{\rm cell} k^4/3\le4k^4$. Splitting a weight is harmless by (3). Independently in each group at both sites do the exact random reweighting. The resulting isometries have at most $36k^4$ rows.

Consider the first integral in (3). Taking expectation first over the singleton site restores $\mu$ exactly. Pairs at the other site from distinct groups have precisely their original product expectation. For both pair members from the same group $g$ of mass $m_g$, fix the singleton $u$ and use $Z_0$ obtained by replacing both repeated-site rays with the chart reference of that group. The trilinear amplitude satisfies
$$
 \|Z(u;v,w)\|\le \sqrt2\,\|u\|\|v\|\|w\|.
$$
In fact for each missing index $j$ form the sum $f_j$ of the two products with distinct indices other than $j$. Then $\sum |f_j|^2\le2\|v\|^2\|w\|^2$ by summing the two-term inequality, and the bound follows by Cauchy–Schwarz. Changing the two rays one at a time gives $\|Z-Z_0\|\le4\sqrt2/k$.

For fixed $u,g$, the surrogate $Z^\dagger K_{t_0} Z$ is a Hermitian form separately in $v,w$. Its double integral on the group is exactly preserved, since it uses two copies of the same fixed moment matrix. By (5), replacing the original pair integral by any such reweighted one loses at most $128 m_g^2/k^2$. No independence of the two occurrences of this group has been assumed. As $\sum_g m_g^2\le9/k^4$, the expected loss in the full fraction from both sectors is at most
$$
 \frac{2}{8}\,\frac{128}{k^2}\,\frac{9}{k^4}\,3
 =\frac{864}{k^6}.
$$
Some deterministic pair realizes at least this expectation. Taking the supremum proves (2).

## 4. Arithmetic discretization and certification of (1)

Pad the bounded isometries to $m$ rows with zeros. Multiply by $Q$ and round each real and imaginary part to a nearest integer to form $A,B$. The Frobenius error before dividing is at most $\sqrt{6m}/2\le8k^2$. Therefore $\|A\|\le d$ and $\|A/d-U\|\le 16k^2/d\le 2/k^6$, and similarly for $B$. The contractions pass the seven-minor test, which is equivalent to positive semidefiniteness of the $3\times3$ Gram residual.

For clarity, if both matrices change by at most $\epsilon$ in operator norm among contractions, so does their direct sum. Its threefold tensor power changes by at most $3\epsilon$ by telescoping. Restricting to symmetric three-photon inputs and expressing the output in a normalized occupation basis costs no extra factor. These tensor powers give exactly the retained-event amplitudes, including the factorials for bunching. Hence the lists of two-component Fock amplitudes $z,z'$ (one component per normalized source alternative) have norms at most $\sqrt2$ and difference at most $3\sqrt2\,\epsilon$. Equation (4) and Cauchy–Schwarz give
$$
 \left|\sum_e\Phi(z_e)-\sum_e\Phi(z'_e)\right|
 \le5(\|z\|+\|z'\|)\|z-z'\|\le60\epsilon .
$$
Here the two-component formula is applied directly to the actual Fock amplitudes. Their sum of scores is exactly the ordered expression used for $R$. Thus rounding loses at most $120/k^6$.

Every listed pair gives at least its retained score after physical completion, since the events with extra ports make nonnegative contributions. In the opposite direction, (2) and rounding applied to any starting circuit give $a_k\ge \eta(U,V)-984/k^6$. Consequently all circuits obey every upper bound $L_j+984/k_j^6$, and the selected completions have scores at least $L_j$. These intervals shrink to the single number (1). This proves both the universal bound and attainability in the limit. For a requested error one can stop as soon as $984/k_j^6$ is below it. [check.py](check.py) supplies rational coefficient code and small independent checks. For scale, the first step ($k=8$) already has $147456$ active outputs per site, with error $984/262144=0.003753662109375$, smaller than the width of the bracket quoted in §5. There are $(268435457)^{1769472}$ pairs of raw arrays before testing the minors. The error is a guarantee conditional only on performing the finite arithmetic. We have not evaluated that first coefficient.

## 5. Relation to earlier results

The [stellar-interferometry question](https://github.com/OpenRSI-Foundation/physics-commons/issues/11299) draws on the [Zhang–Jennewein analysis](https://arxiv.org/abs/2501.16670). Yu [#12283](https://github.com/OpenRSI-Foundation/physics-commons/issues/12283) gives a useful unrestricted upper bound below $0.626275$ and balanced optimality. Zhang and Cui [#14222](https://github.com/OpenRSI-Foundation/physics-commons/issues/14222) give the sharp answer when one site is cyclic and a neighborhood theorem, using the ray measures in [their proof](https://github.com/DelicateNorman/cyclic-telescope-optimum/blob/4d96df0a62fffffe7df4ad406e952e5de2b19516/proof.md). [Automated discovery of quantum-enhanced telescopes](https://arxiv.org/abs/2612.22914) studies, among other regimes, a single shared photon with active squeezing, outside the present resource model. Our series uses no earlier upper estimate. It resolves the requested sharp fraction in the sense of the proposal's sequence criterion. It does not certify a numerically narrower interval by an actual large enumeration, prove that a fixed port count attains the answer, or settle the additional comparison $\eta_* \stackrel{?}{=}(16-4\sqrt7)/9$.
