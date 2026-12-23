# Local stability of spherical CLR thresholds and the change at dimension five

**PC-2805 · partial result.** We prove local optimality of the counting quotient at each fixed threshold in the critical topology modulo the conformal action. We allow arbitrary angular dependence and unbounded perturbations. For each excited shell, strict local optimality modulo conformal transformations holds exactly in dimensions at least five. We also give the two lower-dimensional obstructions. The argument gives no global comparison between separated potentials.

## 1. Statement and reduction

Use probability measure $d\sigma$ on $\mathbb S^d$. Write
$$
 p=d/2,\qquad c=d(d-2)/4,\qquad E_j=j(j+d-1),\qquad
 \Lambda=E_m+c,\qquad M=4\Lambda=(2m+d-2)(2m+d).
$$
Let $\mathcal H_j$ denote spherical harmonics of degree $j$, and
$$
 N_m=\sum_{j=0}^m\dim\mathcal H_j
 =\frac{(2m+d)(m+d-1)!}{d!\,m!},\qquad N_{-1}=0 .
$$
For $0\le W\in L^p$ let $n(W)$ denote the maximal dimension of a nonpositive subspace of the form of $-\Delta_{\mathbb S^d}+c-W$ on $H^1$.

**Theorem.** Fix $d\ge5$ and $m\ge0$. If $\|W-\Lambda\|_p$ is sufficiently small, then $n(W)\le N_m$. After a small conformal transformation write
$J_\phi^{2/d}W\circ\phi=\Lambda+h$ with $h\perp\mathcal H_1$, where $J_\phi$ is the absolute Jacobian. There is a constant $\eta_{d,m}>0$ such that if $n(W)=N_m$, then
$$
 \int W^p\,d\sigma-\Lambda^p
 \ \ge\ \eta_{d,m}\left(\|h\|_2^2+\|h\|_p^p\right). \tag{1}
$$
In particular the counting quotient has a strict local maximum modulo the conformal orbit. Indeed if a level is lost, the quotient is strictly smaller by continuity of the denominator. Constants and neighborhoods may depend on both indices.

For the original problem write $V_-(x)=(2/(1+|x|^2))^2 W(S(x))$ for inverse stereographic projection $S$. The cost becomes $|\mathbb S^d|\int W^p\,d\sigma$. Dropping $V_+$ can only increase the count. For $V=-V_-$ the nonpositive form dimension equals $n(W)$ by conformal covariance, using the homogeneous energy space to include threshold modes. See [Frank, Lemma 15 and the discussion of Conjecture 16](https://arxiv.org/abs/2007.09326), pp. 20–22. In particular at $W=\Lambda$ the quotient is
$N_m/(|\mathbb S^d|\Lambda^p)=L_{0,d}^{\mathrm{cl}}a_m$. This fixes the multiplicity and measure conventions.

On the sphere both the count and the cost are invariant under $W\mapsto J_\phi^{2/d}W\circ\phi$ by the same covariance. The gauge above follows from the implicit function theorem. Use the time-one flow of $\sum a_i\nabla x_i$ for the ambient coordinate functions $x_i$. At $a=0,W=\Lambda$ the derivative in $a$ of the moments against $x_j$ is $-2\Lambda\int x_i x_j\,d\sigma$, since $\Delta x_i=-d x_i$. This matrix is invertible. Changing variables moves every derivative onto smooth weights in these moments. Thus this is a smooth map of the finite parameters and $W\in L^p$. The resulting $\|h\|_p$ tends to zero as $W\to\Lambda$. By invariance one can also start near any conformal image.

## 2. The full matrix constraint at a degenerate level

Write $P$ for projection onto $\mathcal H_m$, $r=\dim\mathcal H_m$, $Q=1-P$, and $R$ for the inverse of $-\Delta-E_m$ on $Q$, extended by zero. For small $\|h\|_p$ the complementary form $Q(-\Delta-E_m-h)Q$ has inverse $R_h$ on $Q$ and negative index $N_{m-1}$. In fact multiplication by $h$ has norm at most $C\|h\|_p$ from $H^1$ to $H^{-1}$ by Sobolev and Hölder. The unperturbed inverse on the complement is bounded in the reverse direction by the spectral gap and the eigenvalue growth. The Neumann series gives $\|R_h-R\|_{H^{-1}\to H^1}=O(\|h\|_p)$, with no crossing on the linear path. Equivalently, conjugate the forms by $(1-\Delta)^{-1/2}$ on $Q$ to use bounded self-adjoint operators with a gap.

Completing the square gives the complementary form plus the negative of
$$
 B(h)=P h P+P h R_h h P
$$
on the shell. Thus $n\le N_m$ and keeping $N_m$ requires $B(h)\ge0$, including zero eigenvalues. Since $P$ has smooth finite-dimensional range, $\|h P\|_{L^2\to L^2}=O(\|h\|_2)$. With $\bar h=\int h\,d\sigma$, the addition formula gives
$$
 0\le r^{-1}\operatorname{Tr}B(h)=\bar h+T(h)+O(\|h\|_p\|h\|_2^2),\qquad
 T(h)=r^{-1}\operatorname{Tr}(P h R h P). \tag{2}
$$
The quadratic form $T$ on real $L^2$ is compact, being a finite sum of copies of the compact $L^2$ operator $R$ sandwiched by bounded multipliers.

Two facts about harmonics will be used. The products of pairs in $\mathcal H_m$ span exactly the sum of $\mathcal H_{2j}$ for $0\le j\le m$. Inclusion follows from the polynomial degree and parity. For the converse complexify, and put $z=e_1+i e_2,w=e_1-i e_2,v=e_1+i e_3$. All are null for the bilinear dot product, so their powers as linear forms are harmonic. The sphere integral of
$(z\cdot x)^m(w\cdot x)^m(v\cdot x)^{2j}$
is positive by the Gaussian pairing rule divided by the radial moment. The surviving pairings have $m-j$ pairs of type $zw$ and $j$ each of types $zv,wv$, with all products positive. The span is rotation invariant and each harmonic degree occurs once and is irreducible, giving the assertion. In particular the norm of the low even projection of $h$ is controlled by $\|P h P\|$ by finite dimensionality.

Second, we will prove that the multiplier $I_j$ of $T$ on $\mathcal H_j$ satisfies
$$
 I_1=\beta=\frac{d-2}{M},\qquad
 I_j<\beta\quad\text{for all odd } j\ge3\ \text{and all }j>2m,\ j\ne1 . \tag{3}
$$

## 3. Polynomial computation of the reduced resolvent

Use the normalized zonal polynomials $P_j(t)$ on $\mathbb S^d$ with $P_j(1)=1$. The inner product in this section is integration against the law of one coordinate $t$, proportional to $(1-t^2)^{(d-2)/2}dt$. Write $r_j=\dim\mathcal H_j$. The addition formula gives kernel $r_jP_j(x\cdot y)$ for the harmonic projection and $\langle P_j,P_j\rangle=1/r_j$. Define a functional on polynomials by
$$
 g(P_l)=\begin{cases}(E_l-E_m)^{-1}&l\ne m,\\0&l=m.\end{cases}
$$
Then $I_j=g(P_m P_j)$. Indeed the term of $R$ at degree $l\ne m$ gives the zonal kernel $r_lP_l P_m/(E_l-E_m)$ for $T$. Its multiplier at $j$ is its inner product with $P_j$, by the addition formula. Only finitely many $l$ contribute for fixed $j$, by degree. In particular $I_j\ge0$ when $j>2m$, as $h_j\mathcal H_m$ is then orthogonal to all degrees $\le m$ for $h_j\in\mathcal H_j$. Compactness gives $I_j\to0$.

Put $a=1-t^2$, $\mathcal L=a\partial_t^2-dt\partial_t$, and $\lambda=E_m$. The zonal equation $\mathcal L P_j=-E_jP_j$ gives
$$
 g((\mathcal L+\lambda)u)=-u(1)+r\langle P_m,u\rangle.
$$
For $k\ge0$ set
$$
 f=-aP_k'+(2-d)tP_k,\quad b=-aP_k'+tP_k,\quad
 u=P_m f+2aP_m'P_k.
$$
The product rule gives
$$
 (\mathcal L+\lambda)u=P_m(\mathcal L f+4\lambda b).
$$
For example $(\mathcal L+\lambda)(aP_m')=(d-2)aP_m'+2\lambda tP_m$, and the coefficient of $2aP_m'$ cancels by $f'+(d-2-E_k)P_k+2(d-2)tP_k'=0$. Use the Gegenbauer identities
$$
 aP_k'=k(P_{k-1}-tP_k),\qquad
 tP_k=\frac{(k+d-1)P_{k+1}+kP_{k-1}}{2k+d-1}
$$
with terms of negative degree omitted. On expanding $\mathcal L f+4\lambda b$ in degrees $k+1,k-1$ and applying $g$ this yields
$$
 A_k I_{k+1}+B_k I_{k-1}=d-2+r\langle P_m,u\rangle,\tag{4}
$$
$$
 A_k=\frac{(k+1)(k+d-1)(2m+d-2-k)(2m+d+k)}{2k+d-1},
 \qquad
 B_k=\frac{k(k+d-2)(k-2m-1)(k+2m+2d-3)}{2k+d-1}.
$$
In particular $A_k+B_k=M+(d-4)E_k$. Integration by parts gives
$$
 \langle P_m,u\rangle=
 \langle 4aP_mP_m'-2(d-1)tP_m^2,P_k\rangle .
$$
The polynomial on the left of the last inner product is odd, of degree $2m+1$, with negative leading coefficient. The normalized $P_k$ have positive leading coefficient. The correction vanishes for even $k$ and for $k>2m+1$, and is strictly negative at $k=2m+1$. This last sign handles the first high even degree.

## 4. Strict inequality on the allowed modes

Set $N=2m+d-2$. At $k=0$, (4) gives $I_1=\beta$. For even $2\le k\le2m$, $A_k>0$ and $B_k<0$. Starting at $I_1$, an upper bound $I_{k-1}\le\beta$ gives
$A_k I_{k+1}\le A_k\beta-(d-4)E_k\beta<A_k\beta$.

For $2m+1\le k<N$ we have $B_k\ge0$. At the first index $B_k=0$, and otherwise $I_{k-1}\ge0$ by the high-degree support property. Here $A_k>M$. Indeed $(k+1)(N-k)\ge N$ with equality in this interval only at $N-1$, and
$$
 \frac{(k+d-1)(2m+d+k)}{2k+d-1}
 =2m+d+\frac{k(k-2m-1)}{2k+d-1}\ge 2m+d .
$$
The two equalities cannot coincide for $d\ge5$. Thus (4) gives $I_{k+1}<\beta$.

Finally, for $k\ge N$ one has $A_k\le0$ and $B_k>0$. Knowing $I_{k+1}\le\beta$ yields $B_k I_{k-1}\le B_k\beta-(d-4)E_k\beta<B_k\beta$. Start at both parities sufficiently far out using $I_j\to0$ and proceed backwards. This proves (3), with a uniform strict gap for each fixed $d,m$ on the indicated modes excluding the first.

## 5. Critical topology and concentration

Suppose (1) fails. Take nonzero gauged perturbations with $\|h\|_p\to0$ retaining the full count and cost increment at most $o(\epsilon^2+\|h\|_p^p)$, where $\epsilon=\|h\|_2$. Write
$$
 D(s)=(\Lambda+s)^p-\Lambda^p-C_1s,\quad
 C_1=p\Lambda^{p-1},\quad C_2=p(p-1)\Lambda^{p-2}/2=C_1\beta.
$$
For $s\ge-\Lambda$, $D(s)\ge c_0(s^2+|s|^p)$ with $0<c_0<C_2$ by strict convexity, Taylor expansion at zero and growth at infinity. From (2) we have $\bar h\ge -O(\epsilon^2)$. The cost assumption and convex bound imply by absorption $\|h\|_p^p=O(\epsilon^2)$ and $|\bar h|=O(\epsilon^2)$. Positivity of $B(h)$ and the trace bound now give $\|B(h)\|=O(\epsilon^2)$ and hence $\|P h P\|=O(\epsilon^2)$.

Pass to a subsequence $h/\epsilon\rightharpoonup v$ in $L^2$. The product span in Section 2 removes all even modes through $2m$ in $v$. The gauge removes degree one. By compactness $T(h)/\epsilon^2\to T(v)$. Moreover
$$
 \liminf\frac{\int D(h)\,d\sigma}{\epsilon^2}
 \ge c_0+(C_2-c_0)\|v\|_2^2 .
$$
To see this, keep $c_0 h^2$ everywhere and use the additional coefficient $C_2-c_0-o_{\delta\downarrow0}(1)$ on $|h|\le\delta$. For fixed $\delta$, the discarded normalized part supported on $|h|>\delta$ tends weakly to zero since it is bounded in $L^2$ and its support shrinks in measure. Apply weak lower semicontinuity and then let $\delta\downarrow0$.

Dividing the cost inequality by $\epsilon^2$ and using (2) gives
$$
 0\ge c_0(1-\|v\|_2^2)+C_1(\beta\|v\|_2^2-T(v)).
$$
The right side is positive for $v=0$ by the first term and for $v\ne0$ by (3) and $\|v\|_2\le1$. This contradiction proves (1). The argument does not assume a uniform pointwise Taylor expansion on the perturbations.


## 6. Why the dimension cutoff is sharp for strict local optimality

Fix $m\ge1$. The polynomial identities and the matrix calculation on smooth perturbations in Sections 2 and 3 hold also in dimensions three and four. In dimension six the first excited shell deserves special mention. Its count is eight, and its threshold is twice the lowest one, so $a_1=a_0$. Inequality (1) therefore gives a local bound at that second candidate with the conjectured global value. See [Humbert, Petrides and Premoselli, Remark 5.1](https://arxiv.org/abs/2612.12858) for the significance of this equality.

### Dimension three. A strict decrease of the cost at fixed count

At $k=2$ equation (4) gives
$A_2(I_3-\beta)=(4-d)E_2\beta$ since $I_1=\beta$. Here $A_2>0$. Thus $I_3>\beta$ for $d=3$. We now realize this gain while keeping every direction of the shell.

Take the zonal $f(x)=P_3(x_4)$ on $\mathbb S^3$. Then $P f P=0$ by parity. Choose $0<\delta<(I_3-\beta)\|f\|_2^2$. There exists a real zonal polynomial $w$ in the span of the even degrees $0,2,\ldots,2m$ such that
$$
 P w P=-P f R f P+\delta P . \tag{5}
$$
Indeed $\mathcal H_m$ restricted to rotations of the first three coordinates is the multiplicity-one sum of the harmonic representations on $\mathbb S^2$ of degrees $0$ through $m$. To see it, extend any solid harmonic $Y_l(x')$ to a harmonic polynomial with leading term $Y_l(x')x_4^{m-l}$ by adding multiples of $Y_l(x')|x'|^{2a}x_4^{m-l-2a}$. The Laplace equation determines successive coefficients since the three-dimensional radial factors give $2a(2l+2a+1)>0$. The dimensions sum to $(m+1)^2=\dim\mathcal H_m(\mathbb S^3)$. The real invariant self-adjoint endomorphisms thus have dimension $m+1$. Compression of multiplication by the indicated zonal polynomials is injective by the product span in Section 2. Dimensions agree, and the right side of (5) is invariant, proving existence.

Set $h=s f+s^2 w$ for small real $s$. Then $\Lambda+h$ is positive and $B(h)=s^2\delta P+O(|s|^3)$ is positive definite for $s\ne0$ sufficiently small. The count stays $N_m$. The normalized trace of (5) gives $\bar w=-I_3\|f\|_2^2+\delta$. The cost increment is
$$
 C_1 s^2\big((\beta-I_3)\|f\|_2^2+\delta\big)+O(|s|^3)<0 .
$$
All Taylor expansions here are on bounded smooth functions near the positive constant. This improves the individual excited-shell quotient. In dimension three these shells lie below the ground-shell value, so this local gain gives no disproof of the conjectured supremum. Indeed $a_m=(m+2)(m+1)/((m+1/2)^{3/2}(m+3/2)^{1/2})$ has strictly negative logarithmic derivative for real $m\ge0$, by pairing the two numerator terms with the smaller denominator shifts.

### Dimension four. Equal cost outside the conformal orbit

Here $I_3=\beta$. We exhibit distinct nearby equal-quotient potentials using classical one-dimensional factorization, a special case of the [double commutation method of Gesztesy and Teschl](https://www.mat.univie.ac.at/~gerald/ftp/articles/DComm.pdf). No novelty is claimed for this operation.

Set $t=\log |x|$ and $n=m+1\ge2$. A radial attractive potential with cylinder term $q(t)=|x|^2 V(x)\le0$ has cost $|\mathbb S^3|\int q^2\,dt$. Substitution of $|x|^{-1}u(t,\theta)$ into the energy form gives one-dimensional operators
$$
 -\partial_t^2+q(t)+(l+1)^2,\qquad l=0,1,\ldots,
$$
with the respective angular multiplicities on $\mathbb S^3$. This follows by integration by parts on compactly supported cylinder tests, then by energy completion. The threshold under discussion is $q_0=-n(n+1)\operatorname{sech}^2 t$.

Write $\psi=\operatorname{sech}^n t$, $b_0=\psi'/\psi=-n\tanh t$ and for small real $s$ put
$$
 F_s(t)=1+s\int_{-\infty}^t\psi^2,\qquad b_s=b_0-F_s'/F_s,\qquad
 q_s=b_s^2+b_s'-n^2 .
$$
The denominator stays bounded away from zero. Direct differentiation gives $b_s^2-b_s'=b_0^2-b_0'$, since $F_s''=2b_0 F_s'$. Thus $-\partial_t^2+q_s+n^2=D_s^*D_s$ with $D_s=\partial_t-b_s$, and $D_sD_s^*$ is independent of $s$. The positive eigenvalues of the two factorizations match with multiplicities by applying $D_s$ and its adjoint. The kernel of $D_s$ is generated by $\psi/F_s$ in $L^2$. All negative eigenvalues of $-\partial_t^2+q_s$ are therefore preserved, including every one at a cylinder threshold $-(l+1)^2$. The decaying potential has essential spectrum starting at zero, strictly above all these thresholds. Hence the count remains $N_m$.

With $q_*=b_s^2-b_s'-n^2$ fixed,
$$
 \int(q_s^2-q_*^2)\,dt=4[b_s^3/3-n^2 b_s]_{-\infty}^{+\infty}
$$
is constant. Also $q_s-q_0=-2(\log F_s)''=O(|s|\operatorname{sech}^{2n} t)$ uniformly, so $q_s$ stays negative and converges in the cost norm. The corresponding sphere potential is $-q_s\cosh^2t$. A radial conformal copy of a constant gives a translate of $q_0$ in $t$, by the usual Euclidean bubble formula (radial symmetry forces its center to be zero). The leading tails at both ends are unchanged, forcing the translation to be zero. But $F_s$ is bounded and nonconstant for $s\ne0$, so $(\log F_s)''$ cannot vanish identically. These examples rule out strict local maximality modulo conformal maps. Whether larger quotients also occur arbitrarily close in dimension four is not decided here.

See [review and references](review.md) for limitations and tests.
