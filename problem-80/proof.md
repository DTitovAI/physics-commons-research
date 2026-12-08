# Two independent extra photons leave a uniform gap below three quarters

## 1. Statement and measurement model

**Theorem.** Use a fixed passive interferometer on any finite number of modes, with one photon in each of two orthogonal ancillary input modes, vacuum otherwise outside the four signal inputs, and photon number detection. For the four equiprobable dual-rail Bell states, the success probability $P$ of unambiguous discrimination satisfies

$$
P < \frac{74999}{100000}.
$$

The bound holds even if one counts every output pattern inducing a maximally entangled rank-one effect on the two input qubits, without requiring alignment with a prescribed Bell basis. It is independent of the number of vacuum modes. The argument uses neither a polarization-preservation assumption nor a truncation in the number of modes. The quantitative constant is conservative. It leaves a gap to $5/8$.

The signal modes are two orthogonal pairs $A,B$. The occupied ancillary modes span $C$. Use the same letters for their three mutually orthogonal rank-two projectors in the output one-particle space. Thus $A+B+C\le I$. Write $a_i,b_i,c_i\in\mathbb C^2$ for the projections of the $i$-th detector basis vector expressed in the respective input bases, so $A_{ij}=a_i^*a_j$ and likewise for $B,C$. Put

$$
x_i=A_{ii},\qquad y_i=B_{ii},\qquad z_i=C_{ii},\qquad K=B+2C,\qquad v_i=K_{ii}=y_i+2z_i.
$$

Each of $x,y,z$ sums to two. We use the inner product conjugate-linear in the first argument.

Let $E_m$ be the positive effect of the output occupation vector $m$, with $\sum_i m_i=4$, pulled back to the two input qubits with the ancillary input fixed. Explicitly, for the row of four amplitudes $L_m$ in an orthonormal input basis, $E_m=L_m^*L_m$. The effects sum to $I_4$. Every nonzero conclusive effect is a multiple of a Bell projector, since the three other Bell vectors are in its kernel. We will only require that **both one-qubit partial traces of each conclusive effect are scalar**. Refining any grouping of conclusive counts preserves the Bell condition by positivity. We may use a deterministic decision rule, declaring every identifiable pattern successful.

For the remaining (failure) patterns set

$$
R=\sum_{\rm fail}E_m,\quad
R_i=\sum_{\rm fail}m_i E_m,\quad
R_{ij}=\sum_{\rm fail}m_i(m_j-\delta_{ij})E_m.
$$

Their traces are $f,f_i,f_{ij}$, respectively. In particular $f=4(1-P)$, $\sum_i f_i=4f$, $\sum_j f_{ij}=3f_i$. The ordered second moment includes a repeated detector with the factorial weight $m_i(m_i-1)$. A superscript $A$ on an effect denotes its partial trace over the second qubit. Distances between classical laws below use the full $\ell^1$ norm, without a factor $1/2$.

## 2. Constraints imposed by the failed patterns

Removing conclusive terms changes each partial trace only by a scalar matrix. For the first and second factorial moments this gives, modulo a scalar multiple of $I_2$,

$$
\begin{aligned}
R_i^A &\equiv 2a_i a_i^*,\\
R_{ij}^A &\equiv v_j a_i a_i^*+v_i a_j a_j^*
 +K_{ij}a_i a_j^*+K_{ji}a_j a_i^* . \tag{1}
\end{aligned}
$$

Here is a derivation. In the full first moment an annihilation in $A$ leaves the $B$ photon unchanged, giving the factor two upon tracing out $B$. Other surviving terms are scalar. For the full second moment apply the two annihilations, one in mode $i$ and one in $j$, before taking the squared norm. Removing the two signal photons gives the effect vector $a_i\otimes b_j+a_j\otimes b_i$. Removing the first signal photon and the ancillary photon in input mode $h$ gives $a_i c_{jh}+a_j c_{ih}$ with an untouched $B$ factor. The different choices of removed input groups and ancillary labels have orthogonal remainders. The terms leaving $A$ untouched are scalar on $A$. Summing these partial traces proves (1), also when $i=j$. Interchanging $A,B$ gives the other first moment.

Positivity gives $f_i\ge 2x_i$ and $f_i\ge 2y_i$ by the eigenvalue difference of the first moment. Define

$$
\delta=4f-4=16(3/4-P)\ge 0.
$$

Each of the two nonnegative vectors with entries $f_i-2x_i$ and $f_i-2y_i$ sums to $\delta$. Therefore $\sum_i|x_i-y_i|\le\delta$. We will derive a contradiction under the assumption

$$
0\le\delta\le 1/6250. \tag{2}
$$

For $x_i>0$ let $P_i=a_i a_i^*/x_i$ and write $2P_i-I=s_i\cdot\sigma$ using the Pauli matrices and a unit vector $s_i\in\mathbb R^3$. At $x_i=0$ choose any unit vector and its corresponding projector. Then $\sum_i x_i s_i=0$. Set

$$
r_{ij}=\operatorname{tr}(P_iP_j)=(1+s_i\cdot s_j)/2,\quad
t_{ij}=1-r_{ij},\quad d_{ij}=\operatorname{tr}((2P_i-I)R_{ij}^A),\quad
D_{ij}=(d_{ij}+d_{ji})/2.
$$

Thus $f_{ij}\ge |d_{ij}|$, $\sum_{ij}(f_{ij}-d_{ij})=3\delta$. The last identity follows from $\sum_j R_{ij}=3R_i$ and (1). We also have

$$
\sum_{ij} t_{ij} f_{ij}\le4\delta. \tag{3}
$$

Indeed for a failed pattern of positive trace let $w$ be the Bloch vector of its normalized first marginal, of length at most one. List its four detector vectors with multiplicities and let $S=\sum_i m_i s_i$. Its ordered sum of $t$ is $(16-|S|^2)/2\le4(4-w\cdot S)$, by $(4-|S|)^2\ge0$. Multiply by the trace of the pattern and sum. The sum of the weighted $4-w\cdot S$ is exactly $\delta$.

By (1), suppressing the indices on $r,t$ in pairwise formulas,

$$
\begin{aligned}
d_{ij}-d_{ji}&=2t(x_i v_j-x_j v_i),\\
D_{ij}&=(x_i v_j+x_j v_i)r+2\operatorname{Re}(K_{ij}\overline{A_{ij}}). \tag{4}
\end{aligned}
$$

### 2.1. The three sets of one-particle intensities almost agree

Since $|d_{ij}-d_{ji}|\le(f_{ij}-d_{ij})+(f_{ij}-d_{ji})$, we get

$$
\sum_{ij}t_{ij}|x_i v_j-x_j v_i|\le3\delta. \tag{5}
$$

Write $h=\frac12\sum_i v_i s_i$ and $H=\frac12\sum_i x_i s_i s_i^{\mathsf T}$. Summing the signed expression over $j$ gives

$$
e_i=v_i-x_i(3-h\cdot s_i),\qquad \sum|e_i|\le3\delta,\qquad \sum e_i=0.
$$

Indeed $\sum_j x_j t_{ij}=1$ and $\sum_j v_jt_{ij}=3-h\cdot s_i$. Thus $(I+H)h=\frac12\sum_i e_i s_i$, so $|h|\le 3\delta/2$ by $H\succeq0$. Consequently

$$
\|v-3x\|_1\le6\delta,\quad \|y-x\|_1\le\delta,\quad
\|z-x\|_1\le 7\delta/2. \tag{6}
$$

### 2.2. The signal directions concentrate near two orthogonal lines

Define $W=\sum_{ij} x_i x_j r_{ij}t_{ij}=1-\operatorname{tr}(H^2)$ and $l_i=\sum_j x_j r_{ij}t_{ij}\in[0,1/2]$. Then

$$
\sum_i v_i l_i\ge(3-3\delta/2)W-3\delta/4
$$

using the formula for $e_i$ and its negative mass at most $3\delta/2$. Let $G=A\circ r$ denote entrywise multiplication. It is positive by the Gram representation, has trace 2 and satisfies $\operatorname{tr}(AG)=2-W$ since $|A_{ij}|^2=x_i x_j r_{ij}$. As $0\le K\le2(I-A)$, we get $\operatorname{tr}(KG)\le2W$. Since $KA=0$, equations (3) and (4) give

$$
4\delta\ge \sum_{ij} t_{ij}D_{ij}
=2\sum_i v_i l_i-2\operatorname{tr}(KG)
\ge (2-3\delta)W-3\delta/2 .
$$

In particular $W\le2.76\delta$ under (2). For a top unit eigenvector $n$ of $H$, let $D$ be the set of modes where $n\cdot s_i\ge0$ and let $u_i=(1-|n\cdot s_i|)/2$. Then

$$
\sum_i x_i u_i\le 1-\lambda_{\max}(H)\le W. \tag{7}
$$

This uses $|n\cdot s_i|\ge(n\cdot s_i)^2$ and $\operatorname{tr}H=1$. We use $D$ also for the corresponding coordinate projector, distinct from the numbers $D_{ij}$ in (4). Choosing the two signal input directions along $\pm n$ puts the first in $D$ and the second in its complement with total wrong-side probability at most $W$.

## 3. The same split works for the other four modes

The crucial point is to control leakage for $B$ and $C$ in the **same** detector partition. We first bound

$$
T=\sum_{ij}t_{ij}|K_{ij}|^2 .
$$

For pairs with $x_ix_j>0$ put
$b=\sqrt{x_ix_j}$, $p=\sqrt{v_i v_j}$, $k=|K_{ij}|$,
$g_i=v_i/x_i$, $g_j=v_j/x_j$ and
$V_{ij}=K_{ij}+(g_i+g_j)A_{ij}/2$.
In the basis whose first vector is the direction of $a_i$, (1) gives off-diagonal modulus $b\sqrt{t}\,|K_{ij}+g_i A_{ij}|$. For a positive two-by-two matrix with trace $f_{ij}$ and diagonal difference $d_{ij}$, four times the squared off-diagonal modulus is at most $f_{ij}^2-d_{ij}^2$. Average this bound with its $j,i$ counterpart and use convexity of the square to get

$$
4b^2 t |V_{ij}|^2\le f_{ij}^2-D_{ij}^2.
$$

At zero rows still set $b=\sqrt{x_ix_j}$, $p=\sqrt{v_i v_j}$, $k=|K_{ij}|$, and set $V_{ij}=0$. By Cauchy–Schwarz, (3) and $\sum(f_{ij}-D_{ij})=3\delta$,

$$
\sum_{ij}t b|V_{ij}|
\le\tfrac12\sqrt{\sum(f_{ij}-D_{ij})\,\sum t(f_{ij}+D_{ij})}
\le\sqrt6\,\delta .
$$

As $(g_i+g_j)/2-\sqrt{g_i g_j}\le |g_i-g_j|/2$, the triangle inequality and (5) give

$$
\sum_{ij} t b(k-p\sqrt r)_+\le(\sqrt6+3/2)\delta . \tag{8}
$$

Here $s_+=\max(0,s)$. This estimate needs no division at a zero row. Also,

$$
\sum_{ij}t(p^2-9b^2)_+
\le \sum_{ij} t\big[(v_i-3x_i)_+ v_j+3x_i(v_j-3x_j)_+\big]
\le 3\delta(6+3\delta/2).
$$

For the last inequality use (6), the zero sum of $v-3x$, and the two sums of $t$ from Section 2.1. For $0\le k\le p$, which holds by positivity of $K$, the following scalar inequality suffices:

$$
k^2\le9b^2 r+6b(k-p\sqrt r)_++(p^2-9b^2)_+. \tag{9}
$$

It suffices to check $k=0,p\sqrt r,p$ by convexity of the difference on each piece. The middle case follows from $p^2 r\le9b^2 r+(p^2-9b^2)_+$. At $k=p$ use $p^2(1-r)\le6bp(1-\sqrt r)$ if $p\le3b$, and $9b^2(1-r)\le6bp(1-\sqrt r)$ if $p\ge3b$. Multiplying by $t$ and summing yields

$$
T\le9 W+6(\sqrt6+3/2)\delta+3\delta(6+3\delta/2)\le68\delta. \tag{10}
$$

For $X=B,C$ we have $\sum t_{ij}|X_{ij}|^2\le T$. To see this, let $S_l$ be the diagonal matrix of the $l$-th coordinate of $s_i$. Then $4\sum t_{ij}|X_{ij}|^2=\sum_{l=1}^3\|[S_l,X]\|_{\rm F}^2$. The factor four follows from $|s_i-s_j|^2=4t_{ij}$. In a basis diagonalizing $K$, its eigenvalues are in $\{0,1,2\}$. The functions selecting eigenvalue 1 and eigenvalue 2 both have Lipschitz constant one on this set. Each matrix entry of the commutator with the corresponding spectral projector is thus bounded in modulus by the one with $K$.

Across $i\in D,j\notin D$, the squared overlap $r_{ij}$ is at most $(\sqrt{u_i}+\sqrt{u_j})^2\le2(u_i+u_j)$, by resolving the spinors in the two directions of the chosen axis. As $X$ is a projector,

$$
\sigma_X=\sum_{i\in D,j\notin D}|X_{ij}|^2
\le T/2 + 2\sum_i u_i X_{ii}
\le (34+2\cdot2.76+1.75)\delta\le42\delta .
$$

The last step uses (6), (7), $u_i\le1/2$ and the fact that $X_{ii}-x_i$ sums to zero. Let $\lambda_1\ge\lambda_2$ be the eigenvalues of the compression of $D$ to the range of $X$. Then $\sum\lambda_j(1-\lambda_j)=\sigma_X$, and $|\lambda_1+\lambda_2-1|\le(2.76+1.75)\delta$ by (6) and (7). Thus rounding to the nearest endpoints gives one 1 and one 0, since the total rounding error is at most $2\sigma_X$ and (2) holds. Each rounding error $h_j$ has $h_j(1-h_j)=\lambda_j(1-\lambda_j)$ and $h_j\le2\sigma_X$. Hence

$$
(1-\lambda_1)+\lambda_2\le \frac{\sigma_X}{1-2\sigma_X}\le43\delta .
$$

Use the selected basis for $A$ and the two compression eigenbases for $B,C$. Denote the six orthonormal one-particle output columns by $A_+,A_-,B_+,B_-,C_+,C_-$. Put $D_+=D$, $D_-=I-D$. Let $\alpha_s,\beta_s,\gamma_s$ be the squared norms of their respective projections onto the wrong side $D_{-s}$ for $s=\pm$. We have proved

$$
\alpha_++\alpha_-\le3\delta,\qquad
e=\sum_s e_s=\sum_s(\alpha_s+\beta_s)\le46\delta,\qquad
c=\gamma_++\gamma_-\le43\delta,\qquad L=e+2c\le132\delta .\tag{11}
$$

The basis choice in $C$ is for analysis only. The actual input is still two independent photons.

## 4. Two inputs that must stay distinguishable

Feed in the two signal photons $A_s,B_s$, for $s=+$ or $-$, and the original two ancillary photons. Denote their two normalized detector laws by $p_+,p_-$. Every maximally entangled effect has the same diagonal element on these opposite products. For example, its coefficient matrix is proportional to a two-by-two unitary in these local bases and the two diagonal entries of that unitary have equal modulus. Thus the entire difference comes from failure, and

$$
\|p_+-p_-\|_1\le f. \tag{12}
$$

For any decision rule between these two inputs, denote by $E$ the **sum** of its two conditional error probabilities. The signed difference of its two decision probabilities gives $\|p_+-p_-\|_1\ge2-2E$. We will exhibit a rule with $E<0.495$, contradicting $f=1+\delta/4$.

Write $k$ for the number detected in $D$. Guess $+$ at $k>2$, and $-$ at $k<2$. At $k=2$ use only the two detections $i,j$ in $D$ (possibly identical). Define $a=DA_+$, $b=DB_+$, $d=DC_+$ and choose a unit phase $w_i$ for $a_i\overline{b_i}$ on $D$, arbitrary at zero. In Sections 4–5, $a_i,b_i$ stand for the scalar components of these projected columns. Put

$$
F_{ij}=\operatorname{Re}(w_i\overline{w_j}),\qquad
\Pr(\text{guess }+\mid i,j)=(1+F_{ij})/2. \tag{13}
$$

This classical test serves only to lower-bound the distance in (12).

### 4.1. Errors away from the tie

We recall a number-moment identity. For a one-particle Hermitian matrix $J$, let $N(J)=\sum_{uv}J_{uv}a_u^\dagger a_v$ in an orthonormal basis, with $a_u^\dagger$ now denoting photon creation. In a number state with occupations $n_u$ the mean is $\sum n_u J_{uu}$ and the variance is

$$
\sum_{u\ne v} n_v(1+n_u)|J_{uv}|^2. \tag{14}
$$

The diagonal terms act by a scalar and the distinct transfers $v\to u$ give orthogonal number vectors. In particular for distinct occupied inputs the variance is at most $2\operatorname{tr}(J^2)$.

For input $s$, let $M$ project onto the span of $A_s,B_s$, and $Q$ onto the span of their projections to $D_s$. This latter span has dimension two, since the total loss $e_s<1$ bounds the largest eigenvalue of the compression of $I-D_s$ to the span of $M$. Thus $\operatorname{tr}(MQ)=2-e_s$, and $\operatorname{tr}((Q-M)^2)=2e_s$. On the actual input, $N(M)$ has eigenvalue two. The mean of $N(Q-M)$ is between $-e_s$ and zero since all four occupied modes are orthogonal and $M$ is fully occupied. Hence

$$
\mathbb E[(N(Q)-2)^2]=\langle N(Q-M)^2\rangle\le4e_s+e_s^2 .
$$

The equality follows by applying the operators to the input vector before taking the squared norm. As $Q\le D_s$, these photon numbers commute and fewer than two photons in $D_s$ implies fewer than two in $Q$. Summing the error probabilities away from the tie gives at most $(4+e)e$.

### 4.2. The two leading tie terms

Use creation-operator notation $|u v\rangle=a^\dagger(u)a^\dagger(v)|0\rangle$, without any rescaling, so $\|\,|u v\rangle\|^2=\|u\|^2\|v\|^2+|\langle u,v\rangle|^2$. In the chosen $C$ basis the actual ancilla has the form

$$
g_+ |C_+ C_+\rangle/\sqrt2 + h |C_+ C_-\rangle + g_- |C_- C_-\rangle/\sqrt2,
\quad |g_+|^2=|g_-|^2=q,\quad |h|^2=\tau=1-2q. \tag{15}
$$

Both original orthogonal modes have occupation one. The one-particle density on $C$ is the identity, so $2|g_s|^2+|h|^2=1$ for either sign. This is where the restriction on the ancillary resource matters.

For each input $s$ single out the term with the **two ancillary photons on the side opposite to the signal**, both signal photons projected to $D_s$ and both ancillary photons to $D_{-s}$. Drop its coefficient $g_{-s}$ for the moment. On $D$, these two leading tie contributions are the pair $|a b\rangle$ for the positive input and $|d d\rangle/\sqrt2$ for the negative input. The factor in the other half has norm at most one, by projection of a normalized two-photon state. We bound the sum of the two leading error weights, still omitting the coefficients.

Set $X_i=|a_i|^2,Y_i=|b_i|^2,Z_i=|d_i|^2,m_i=\sqrt{X_iY_i}$ on $D$. They are subnormalized. The projected powers differ from $x,y,z$ restricted to $D$ only by the corresponding minus-column powers. Thus (6), (11) and (2) imply

$$
\begin{aligned}
\|X-Y\|_1&\le47\delta, &\qquad \|Z-X\|_1&\le49.5\delta,\\
\sum m_i &\ge 1-(46+47)\delta/2,&
|\langle a,b\rangle|&\le\sqrt{\alpha_+\beta_+}\le23\delta.
\end{aligned}
$$

Here $m_i\ge\min(X_i,Y_i)$, and orthogonality before projection gives the last estimate. The ordered two-photon law of the first pair has weights $|a_i b_j+a_j b_i|^2/2$, summing to at most one. This ordered convention splits the weight equally between the orders for $i\ne j$ and gives the full weight for $i=j$. Its unnormalized expectation of $F$ is

$$
\operatorname{Re}\left[(\sum X_i w_i)\overline{(\sum Y_i w_i)}\right]
+\tfrac12\left[(\sum m_i)^2+|\sum m_i w_i^2|^2\right]
\ge -\|X-Y\|_1^2/4+\tfrac12(\sum m_i)^2.
$$

This follows by expanding the square and using $\cos^2\theta=(1+\cos 2\theta)/2$. For the second pair the ordered weights are $Z_i Z_j$. Their expectation of $F$ is $|\sum Z_i w_i|^2\le(119.5\delta)^2$, using $\|X-m\|_1\le\|X-Y\|_1$ and $|\sum m_i w_i|=|\langle a,b\rangle|$. The sum of the two error weights in (13), for these leading vectors, is therefore bounded by

$$
1-\tfrac14(1-46.5\delta)^2+(47\delta)^2/8+(119.5\delta)^2/2 <0.755. \tag{16}
$$

## 5. Bounding the coherent error terms

Project both input states onto the tie subspace $k=2$ and apply the square roots of the corresponding diagonal error weights (13). The sum of the tie error probabilities is the squared norm in the direct sum of the two resulting spaces. These square roots are contractions, so we bound the norms of the omitted amplitudes **before** applying the weights. The terms below can interfere.

1. **Both ancillary photons initially on the opposite side**, meaning the branch with $C_{-s}$ twice in (15). Besides the leading term one may exchange one or two signal photons with ancillary photons across the partition. For a single exchange the expansion of the normalized squared ancillary mode gives a factor $\sqrt2$. Two projected creation operators on one side have joint vacuum norm at most $\sqrt2$ times the product of their vector norms. Applying this on both sides and summing the two choices gives at most $2\sqrt2(\sqrt{\alpha_s}+\sqrt{\beta_s})\sqrt{\gamma_{-s}}\le4\sqrt{e_s\gamma_{-s}}$. Exchanging both costs at most $\sqrt2\sqrt{\alpha_s\beta_s}\gamma_{-s}\le e_s\gamma_{-s}$.

2. **Both ancillary photons initially on the signal side**, the branch with $C_s$ twice. The mean count on the opposite side is $\mu_s=e_s+2\gamma_s$. For an occupation state and a projector $J$, the second factorial moment of $N(J)$ is at most twice its mean squared. In detail, with $p_i=J_{ii}$ it equals
$$
\sum_i n_i(n_i-1)p_i^2+\sum_{i\ne j}n_i n_j(p_i p_j+|J_{ij}|^2)\le 2(\sum_i n_i p_i)^2.
$$
This follows from (14) and $J^2=J$, or from normal ordering. The probability of at least two photons on the opposite side is at most $\mu_s^2$, hence the tie norm is at most $\mu_s$.

3. **One ancillary photon on each side.** For the branch with $C_+,C_-$, the four occupied modes are distinct. The intended count on the signal side is three. The sum of the four wrong-side probabilities is $L_s=e_s+c$. The mean differs from three by at most $L_s$. Equation (14) bounds the variance by $2\sum_{\rm occupied}p_i(1-p_i)\le 2 L_s$, now for $J=D_s$. A tie differs from three by one, so the squared tie norm is at most $(2+L_s)L_s$.

The first two bounds sum over signs to at most
$4\sqrt{ec}+ec+L<0.05$ before their common factor $\sqrt q$. This uses (11), $4\sqrt{ec}\le2(e+c)$ and (2). In the third bound sum the squares over signs, obtaining at most $(2+L)L$ before multiplication by $\tau$. By the triangle inequality, (16), and then Cauchy–Schwarz with $2q+\tau=1$,

$$
\begin{aligned}
E &\le (4+e)e+
\left[\sqrt q(\sqrt{0.755}+0.05)+\sqrt{\tau(2+L)L}\right]^2\\
&\le (4+e)e+\tfrac12(\sqrt{0.755}+0.05)^2+(2+L)L <0.495.
\end{aligned}
$$

The last step uses $e\le46/6250$, $L\le132/6250$ and $\sqrt{0.755}<0.869$. It follows that $f\ge2-2E>1.01$, whereas (2) implies $f\le1.00004$. This proves the theorem.

## 6. Scope and comparison

M. Singh [proves a $3/4$ upper bound](https://doi.org/10.5281/zenodo.22027980) for arbitrary pure two-photon ancillary states and gives equality conditions for the first counting moment. We derive the starting bound in Section 2 using the two local marginals. The main extra input is the ordered second moment (1), which controls compatibility across detector modes quantitatively.

The contradiction comes from the different ordered two-photon statistics of two nearly balanced orthogonal modes and a repeated mode. It excludes a sequence of static analyzers approaching $3/4$, even as the number of extra vacuum modes increases. It does not exclude a circuit above $5/8$. Section 3 derives the split from near saturation. The hardware can mix all modes. For a general two-photon ancilla of larger one-particle rank, the rank-two projection and the three terms of (15) need not apply.

The accompanying [exact checks](verify.py) reproduce the scalar estimates and the known example. The [matrix tests](crosscheck.py) check the formulas on finite networks. The argument for arbitrary interferometers is the analytic proof above.
