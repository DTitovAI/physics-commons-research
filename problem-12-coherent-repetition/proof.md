# Exact noise boundaries for a repetition construction

Denis Titov · Independent researcher

Consider either of the memoryless Pauli channels in [OpenPhysics-Bench Problem 12](https://openrsi.foundation/openrsi-physics/#task-bb84-capacity-threshold-v2). Write $B$ for the output and $E$ for a complementary output. The coherent information is $I_c=S(B)-S(E)$, in nats. A positive value on any finite block suffices for positive quantum capacity. The question here is how far a construction using *pure product letters* can go by repetition.

## 1. Statement

In the original Pauli order $I,X,Y,Z$ the probabilities are $((1-q)^2,q(1-q),q^2,q(1-q))$ or $(1-2q,q,0,q)$. Rotate axes so the Bloch contraction is $\operatorname{diag}(a,a,b)$, with $a=1-2q$ and respectively $b=a^2$ or $b=1-4q$. The new $Z$ axis is the original $Y$ axis. Define

$$
 q_*^{\rm BB}=\frac{1-\sqrt{3/5}}2,\qquad
 q_*^{\rm TP}=\frac{1-\beta}4,\qquad \beta^3+\beta^2+\beta=1,\quad 0<\beta<1.
$$

These are approximately $0.11270166538$ and $0.11407774683$. Consider a fixed finite list of distinct product rays $U_i=\bigotimes_{j=1}^l |u_{ij}\rangle$ with fixed strictly positive probabilities $p_i$ summing to one, at least two rays. Use the input

$$
 \rho_n=\sum_i p_i (U_i U_i^\dagger)^{\otimes n}.
$$

The same label is used throughout the repetitions. No orthogonality assumption is made.

**Theorem 1.** For $0\le q<q_*$ there is a list of two single-qubit rays with equal weights such that $I_c(\rho_n)>0$ for all sufficiently large $n$. At and above $q_*$, up to $(1-1/\sqrt2)/2$ for BB84 and $1/6$ for two-Pauli, *every* fixed list above has $I_c(\rho_n)<0$ for all sufficiently large $n$.

The negative assertion extends to changing product codebooks, without a common block. For one such list of length $N$ write

$$
 v_{ikj}=1-|\langle u_{ij}|u_{kj}\rangle|^2,\quad
 D_{ik}=\sum_j v_{ikj},\quad R_{ik}=\sum_j v_{ikj}^2,\quad
 p_0=\min_i p_i,\quad M=\#\{i\}.
$$

**Theorem 2.** In the same closed high-noise ranges define $A=a^2$, $b_*=3/5$ or $\beta$, $d_*=\sqrt{1-b_*^2}$,
$$
 h_0=(1-b^2)(1-2A)+(1-b)(1+b-2A)d_*,\qquad
 \kappa=\tfrac12\min(h_0,1/100).
$$
Coherent information is strictly negative if for every distinct pair
$$
 \max(\kappa D_{ik}, R_{ik}/200)
 > \sqrt{2000D_{ik}}+\log(4M/p_0). \tag{1}
$$
Here $\kappa>0$ above the boundary. For example above the boundary it suffices that minimum distance goes to infinity and $\log(1/p_0)=o(\min D_{ik})$. At the boundary use the squared distances $R_{ik}$. The bound is conservative. It does not decide arbitrary close pairs varying with $N$, all finite lengths, general entangled codebooks or arbitrary coherent combinations of these rays.

**Stronger binary conclusion.** [Theorem 3](span.md) covers every mixed logical density matrix on a two-ray repetition span for all sufficiently large repetition counts. In particular there is no need to impose fixed priors, diagonality or a lower bound on the smaller logical eigenvalue for that result. It uses the [uniform Petz comparison](petz.md). Theorem 2 deals instead with the diagonal mixture using a classical label and allows any number of letters.

## 2. Entropy and discrimination

For a pure-state ensemble and either output $F=B,E$, let $\sigma_i$ be its conditional states and $X$ the label. Each pure input gives equal marginal entropies on $B,E$. Consequently
$$
 I_c= H(X|E)-H(X|B).
$$
We give both bounds on conditional entropy to avoid any exchange of asymptotic limits. Set $A_F(i,k)=\operatorname{Tr}\sqrt{\sigma_i}\sqrt{\sigma_k}$, the root affinity, without a trace norm.

**Upper estimate.** For $\omega_{XF}=\bigoplus p_i\sigma_i$, $\omega_F=\sum p_i\sigma_i$, use $D(\rho\|\tau)\ge -2\log\operatorname{Tr}\sqrt\rho\sqrt\tau$. This follows by Jensen on eigenvalue pairs with probabilities $\lambda_i|\langle i|j\rangle|^2$ and variable $\sqrt{\mu_j/\lambda_i}$, also for unnormalized $\tau$ containing the support. Apply it to $\omega_{XF}$ and $I_X\otimes\omega_F$. Hilbert-Schmidt Cauchy-Schwarz against $\sqrt{\omega_F}$ then gives
$$
 H(X|F)\le\log \operatorname{Tr}\Big(\sum_i\sqrt{p_i}\sqrt{\sigma_i}\Big)^2
 \le \sum_{i\ne k}\sqrt{p_i p_k} A_F(i,k). \tag{2}
$$

**Lower estimate.** For any pair, choose eigenvalues $\lambda_i,\mu_j$ of the two conditional states $\sigma,\tau$ with overlaps $w_{ij}=|\langle i|j\rangle|^2$. Then
$$
 H(X|F)\ge \frac{p_0}2\sum_{ij}\min(\lambda_i,\mu_j) w_{ij}. \tag{3}
$$
Indeed, revealing a flag identifying the pair or the exact label outside the pair can only decrease conditional entropy by strong subadditivity. For the normalized binary problem with weighted states $C,D$, $Y=D+(C-D)_+$ dominates both. Operator monotonicity of the logarithm gives $H(X|F)\ge -\log\operatorname{Tr} Y$ by comparing the joint state with $I\otimes Y$ and using nonnegativity of relative entropy for the marginal and $Y/\operatorname{Tr}Y$. Singular matrices follow by regularization. The right side is at least $1-\operatorname{Tr}Y$, the error of the positive-part projection test. For a projection $P$ deciding the first state,
$$
 w_{ij}\le 2\big(|\langle i|(I-P)|j\rangle|^2+|\langle i|P|j\rangle|^2\big).
$$
Multiply by the smaller weighted eigenvalue and sum. This proves (3) after undoing the normalization.

## 3. An explicit positive construction

Use Bloch vectors $(\pm\sqrt v,0,\sqrt{1-v})$ in the rotated axes, each with probability $1/2$. Put
$$
 g=\sqrt{1-b^2-(A-b^2)v},\quad C=(1-b^2)(1-2A),\quad
 L=(1-b)(1+b-2A),\qquad G=A(A-2b^2+2b-1).
$$
The single-letter affinities satisfy
$$
 A_B-A_E=\frac{v(C+Lg+vG)}{g^2(1+g)}. \tag{4}
$$
One can substitute the two rays into the square roots in [the algebra note](affinity.md), or use its meridian formula at $u=0$. For BB84 the sign of $C+L\sqrt{1-b^2}$ is the sign of $1-2b+(1-b)\sqrt{(1-b)/(1+b)}$ after division by positive factors. For two-Pauli it is the sign of $1-2b-b^2+(1-b)\sqrt{1-b^2}$. Both expressions are strictly decreasing for $0<b<1$ and vanish at the stated $b_*$. In the second case squaring gives the factor $-2b(b^3+b^2+b-1)$ with the correct sign at the root. Thus for $0<q<q_*$ sufficiently small fixed $v>0$ gives $A_B<A_E$. At zero noise one can simply mix two orthogonal signals.

For completeness consider (3) on the environment after $n$ repetitions. On nonzero eigenvalue pairs the tilt with probabilities $\sqrt{\lambda_i\mu_j}w_{ij}/A_E$ gives a symmetric log-likelihood increment. In fact the two inputs are exchanged by $Z$ and the Pauli dilation intertwines this with a diagonal sign involution on the environment. Eigenvectors can be paired by this involution. There are only two nonzero eigenvalues common to both states, so each increment is $0$ or $\pm\log(\lambda_1/\lambda_2)$. For even $n$ the probability that the sum is zero is at least $1/(n+1)$ by comparing the two half sums via Cauchy-Schwarz. On that event the minimum equals the geometric mean. Using (2) for the receiver gives
$$
 I_c\ \ge\ A_E^n/[4(n+1)]-A_B^n.
$$
This is strictly positive eventually. For odd $n$ one may additionally require the last increment to be zero, costing a fixed positive factor in this argument for $n-1$ steps. Its probability is positive by continuity from $v=0$ for the sufficiently small tilt chosen here, since the nonzero eigenvalues are simple and both equal-index eigenprojector overlaps approach one. The extra affinity factor from this final step is $A_E$. For two concrete inputs take $m=2000$, $v=4m^2/(m^2+1)^2$, that is, the rays proportional to $(m,\pm1)$ in the rotated basis. At $q=0.11270166$ and $0.11407774$, respectively, [verify.py](verify.py) certifies $A_E-A_B>5\cdot10^{-15}$ by rational squaring. With $n=10^{16}$, $(A_B/A_E)^n<e^{-50}<1/[4(n+1)]$. The proof avoids evaluating either tiny entropy numerically.

## 4. A uniform obstruction

For a single letter pair let $C_B(s)=\operatorname{Tr}B_1^s B_2^{1-s}$ for $0\le s\le1$. The [algebra note](affinity.md) proves
$$
 C_B(s)-A_E\ \ge\ \max(\kappa v,v^2/200). \tag{5}
$$
This uniformity in $s$ matters when different positions have different minimizing parameters. For one pair in the codebook set $D=D_{ik}, R=R_{ik}$ and $Z=\min_s\prod_j C_{B,j}(s)$. Hölder gives $C_{B,j}(s)\le1$, so its product environment affinity is at most $Z\exp(-\max(\kappa D,R/200))$.

To lower bound the receiver's conditional entropy use (3) on this pair. At a minimizing $s$ independently tilt the eigenvalue pairs at each position by $\lambda_i^s\mu_j^{1-s}w_{ij}/C_{B,j}(s)$. Full rank and distinct product outputs make the minimum interior by strict Cauchy-Schwarz at $1/2$ and endpoint values one. The tilted sum $Y$ of $\log(\lambda_i/\mu_j)$ has zero mean by differentiation. Each single-qubit eigenvalue lies in $[1/10,9/10]$, so each normalizer is at least $1/5$. The second moment at a site is at most
$$
 500\sum_{ij}(\lambda_i-\mu_j)^2 w_{ij}
 =500\operatorname{Tr}(B_1-B_2)^2\le 1000 v_{ikj},
$$
using the Lipschitz constant 10 of the logarithm on this interval and the Bloch contraction. Thus $\Pr(|Y|\le\sqrt{2000D})\ge1/2$. On this event the minimum of the two product eigenvalues is at least their tilted geometric mean times $\exp(-\sqrt{2000D})$. Formula (3) yields $H(X|B)\ge p_0 Z\exp(-\sqrt{2000D})/4$.

Under (1), each pair's environment affinity is strictly below $H(X|B)/M$. The weights in (2) sum to at most $M-1$. This proves Theorem 2. In Theorem 1 both $D$ and $R$ grow linearly in the repetition count for every distinct fixed pair. This also proves the endpoint case.

These results concern a strategy for the positive-coherent-information search. They do not impose a capacity ceiling at $q_*$ on either channel.
