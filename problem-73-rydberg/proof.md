# A stronger exposure bound for a bit-flipped three-atom CCZ

The certificate proves the following rational lower bound in the perfect-blockade model of [Physics Commons Problem 73](https://openrsi.foundation/openrsi-physics/#task-frontier-rydberg3-exposure).

$$
 B=\frac{31060611855295}{8796093022208}
    =3.531182739527\ldots
$$

## 1. Dynamics and statement

Time is normalized by the maximum Rabi frequency. Let $u$ be any measurable shared drive with $|u|\le1$. Write $X_k=i r_k$, where $r_k$ is the symmetric excited amplitude in Hamming weight $k$. With no auxiliary controls the three normalized spinors satisfy

$$
 \dot g_k=-\tfrac12\sqrt{k}\,\bar u X_k,\qquad
 \dot X_k=\tfrac12\sqrt{k}\,u g_k,\qquad
 (g_k,X_k)(0)=(1,0),\quad k=1,2,3.
$$

The equations preserve $|g_k|^2+|X_k|^2=1$. The dimensionless exposure up to any finite time $T$ is

$$
 h(T)=\int_0^T c(x(t))\,dt,\qquad
 c(x)=\frac{3|X_1|^2+3|X_2|^2+|X_3|^2}{8}.
$$

**Theorem.** If $X_k(T)=0$ and $(g_1,g_2,g_3)(T)=(z,-z^2,z^3)$ for some $|z|=1$, then $h(T)\ge B$. The minus sign is on the weight-two sector. Ordinary CCZ with the minus sign on weight three is outside this statement. The exact minimum remains unknown.

## 2. Proof by a stationary polynomial

All coefficients are in the field generated over the rationals by $i,\sqrt2,\sqrt3$. The [certificate](submission/certificate.json) gives a real polynomial $F$ in the spinors and their conjugates, independent of time and exposure. Its 5,676 terms have degree at most 15. The data certify the polynomial identity

$$
 c-\mathcal L_u F=\sum_{j=1}^{143} v_j^\ast Q_jv_j
 \pmod{\left(|g_k|^2+|X_k|^2-1,\ |u|^2-1\right)} .
$$

Here $\mathcal L_u$ means differentiation using the displayed spinor equations. Each $v_j$ is a vector of monomials. Its phase convention in the original coordinates implements $X=i r$ and $\bar X=-i\bar r$. Each real symmetric $Q_j$ is encoded with a rational triangular matrix $L_j$. Direct row-wise verification shows that $Q_j-L_j L_j^{\mathsf T}$ has diagonal entries greater than the sum of the absolute off-diagonal entries in their respective rows. Hence every $Q_j$ is positive definite. The proof only needs positive semidefiniteness.

For completeness, [audit.py](audit.py) checks this sign condition with integer enclosures built using $\lfloor 2^{128}\sqrt m\rfloor$ for $m=2,3,6$. It expands the identity in the $X$ coordinates and eliminates $X_k\bar X_k$ in favor of $1-g_k\bar g_k$. The project checker eliminates the opposite coordinates. Both calculations give a zero polynomial remainder. No tolerance on polynomial coefficients or eigenvalues enters this inference.

The left side is affine in the two real components of $u$. Its nonnegativity on the unit circle therefore implies nonnegativity throughout the disk. This includes zero drive. The chain rule for absolutely continuous trajectories gives

$$
 h(T)\ge F(x(T))-F(x(0)).
$$

Every monomial in $F$ has zero charge under $(g_k,X_k)\mapsto e^{ik\theta}(g_k,X_k)$ and odd total multiplicity in the second spinor. At an exact endpoint all terms containing $X_k$ or its conjugate vanish. Each surviving term is independent of $z$ and changes sign from its initial value. Direct summation gives $F(x(0))=-B/2$ and $F(x(T))=B/2$. This proves the theorem for every allowed control and duration.

## 3. Error tolerance at the endpoint

This consequence uses the same polynomial and a separate [coefficient bound](robust.py). It is additional to the exact-gate checker verdict.

Let $s=(z,-z^2,z^3)$ for a **single** unit complex number $z$. Suppose

$$
 \max_{k=1,2,3}\sqrt{|g_k(T)-s_k|^2+|X_k(T)|^2}\le \epsilon\le 1/70.
$$

Then

$$
 h(T)\ge B-140\epsilon^2.
$$

In particular the exposure exceeds $3.5$ throughout this neighborhood and exceeds $3.517$ when $\epsilon\le0.01$. The distance is a worst-sector spinor norm in the specified phase convention. It is not a gate infidelity or an experimental error probability.

To prove it, consider one ground-only monomial of degree $n$. Divide its factors by their ideal unit values to give $w_1,\ldots,w_n$ of modulus at most one, with repetitions and conjugations allowed. Its coefficient and its ideal value are real. For $P=\prod_j w_j$,

$$
 2(1-\operatorname{Re}P)=1-|P|^2+|1-P|^2
 \le \sum_j(1-|w_j|^2)+n\sum_j|1-w_j|^2
 \le n^2\epsilon^2.
$$

The first bound uses telescoping of the products followed by Cauchy–Schwarz. The last uses the spinor bound separately for each factor. All monomials containing excited amplitudes have at least two such factors, since each has zero optical charge. A monomial with $m>0$ excited factors has modulus at most $\epsilon^m$. Taking real parts of the sum and using the triangle inequality bounds the drop of $F$ from its ideal value by $C\epsilon^2$, where the sum runs over all terms including their conjugates, with coefficients $a_\alpha$,

$$
 C=\sum_{m_\alpha=0}|a_\alpha|\,n_\alpha^2/2+
   \sum_{m_\alpha\ge2}|a_\alpha|\,70^{2-m_\alpha}<140.
$$

The [rational upper estimate](robust_output.txt) uses upward bounds for the positive square roots. Combining this with Section 2 proves the claim.

## 4. How the support was selected

The search adapts the moment and sum-of-squares method of [Zhao et al.](https://arxiv.org/abs/2611.07388v2) to the three spinors. Two commuting phases grade monomials by their weighted spinor charge and their excited-state charge, with $u$ carrying one unit of the latter. A further involution flips the second spinor together with the control in the drift identity. We take $F$ odd under flipping the second spinor. Products within a Gram block share all three grades. The basis omits monomials that survive at zero excitation.

A uniform degree-six Gram basis gave a numerical bound near 3.46967. The useful extension was to keep a dense core and include selected monomials of degrees seven and eight with small total charge and alternating signs of the three net spinor multiplicities. For instance, the signed triple $(5,-7,3)$ has $5-14+9=0$, odd weight-two multiplicity and degree 15 at the ground endpoint. Its split into $(2,-4,2)$ and $(3,-3,1)$ lets a product of degrees eight and seven carry this phase. Such terms allow the polynomial to distinguish joint phase motion that a uniform degree-six basis misses. The [search source](search/rebuild.py) specifies the support and the linear and semidefinite constraints. The choice is heuristic. Only the exact identities above are used as proof.
