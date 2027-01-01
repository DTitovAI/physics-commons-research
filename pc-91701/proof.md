# A nonadaptive block test for maximal mixing of fermionic Gaussian states

Denis Titov · [PC-91701](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91701)

## 1. Statement and sources

**Theorem.** Write $B_{ab}=i c_a c_b$ for $a<b$, where the $2m$ Hermitian Majoranas on $\mathbb C^{2^m}$ satisfy $\{c_a,c_b\}=2\delta_{ab}I$. For every $m\ge2$, $1\le k\le m$ and $0<r\le1/(5\sqrt m)$, a single preassigned randomized test distinguishes the maximally mixed state from each

$$
\rho=\frac{\exp K_\theta}{\operatorname{Tr}\exp K_\theta},\qquad
K_\theta=\sum_{a<b}\theta_{ab}B_{ab},\quad \sum_{a<b}\theta_{ab}^2=r^2
$$

with probability at least $2/3$ on each side. It uses disjoint blocks of at most $k$ copies, no quantum communication between blocks and at most $\lceil C m^{3/2}/(\sqrt{k}\,r^2)\rceil$ copies, for an absolute constant $C$.

**Extension.** In the independent unobserved reset model of [1, Section 3] at a known rate $\zeta$, the same assertion holds with $\sqrt{k}$ in the copy bound replaced by $\sqrt L$, where $L=\min(k,(1-e^{-2\zeta})^{-1})$ and $L=k$ at zero noise. The physical block limit remains $k$.

The first assertion addresses [Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17959) and Conjecture 7.1 of [1]. The second addresses the reset question immediately following that conjecture. Both match the orders of the respective lower bounds [1, Theorems 4.12 and 4.13]. Circuit size and optimal constants are outside the claims.

The measurement is Rubin's group measurement [1, Appendix I]. We use its ordinary score. The proof obtains a uniform lower bound at equal group and block sizes from the Casimir computation in [2]. It controls the nonlinear response on the whole block and bounds the covariance in every direction, including directions mixing groups. This supplies a test of a quadratic signal. Rubin's exact Weyl-shift estimator [3, Proposition 2.4 and Section 10] is a distinct way to estimate the covariance. We do not assume exact unbiasedness of the ordinary score away from the null.

## 2. Measurement and a lower bound on score variance

Use a block of $t\le m$ copies. The clean test takes $t=k$. All skew matrices are identified with their strictly upper triangles, with norm $|M|^2=\sum_{a<b} M_{ab}^2$. Put

$$
g=\lfloor m/t\rfloor,\qquad d=t(2t-1),\qquad D=gd,\qquad p_m=m(2m-1).
$$

Draw a Haar orthogonal frame on the $2m$ Majoranas. Use the same frame on all copies of a block. Take $g$ disjoint consecutive groups of $2t$ frame Majoranas, leaving the rest unused. Let $P$ retain all within-group pairs in these groups. In frame coordinates write

$$
G_{ab}=\sum_{s=1}^t B_{ab}^{(s)},\qquad G(M)=\sum_{a<b} M_{ab}G_{ab}.
$$

Here and below all operators and input coordinates are expressed in the same frame. This can be implemented by rotating the effects.

For clarity, the following describes [1, Definition I.1 and Lemmas I.2–I.3]. On the $t$ copies of **one** group, decompose the diagonal spin action into irreducibles with highest weights $\omega$, dimensions $d_\omega$ and multiplicities $m_\omega$. Cartan operators are $G_{2j-1,2j}/2$. Write $Q_\omega$ for the projection onto all highest lines of weight $\omega$, including multiplicities. Use effects with density

$$
E_{\omega,h}=d_\omega U(h)^{\otimes t} Q_\omega \big(U(h)^{\otimes t}\big)^\dagger,
\qquad h\in O(2t)
$$

relative to Haar probability and counting measure. Here $U(h)$ implements the Majorana rotation and the final factor denotes the adjoint tensor power. The group score has components $\operatorname{Tr}(E_{\omega,h}G_{ab})/\operatorname{Tr}E_{\omega,h}$. At $t=1$ one may simply measure the single $B_{12}$ per group, recording its sign.

Twirling the projection first over $SO(2t)$ and summing with dimension weights resolves the identity by Schur orthogonality. Averaging also over the other component preserves this resolution. The projected generators have Cartan expectations $2\omega_j$ and zero off-Cartan expectations. Thus the score is an orthogonal conjugate of the skew block matrix with successive upper entries $2\omega_j$ on the Cartan pairs. Each effect commutes with the parity of the group in each copy. Indeed the diagonal generators are even in each copy, the highest subspace is parity invariant, and orthogonal implementation at most reverses parity. Group effects can therefore be multiplied, with tensor factorization in the mode ordering by groups. Use this product POVM on one block, concatenating the scores to $V\in\mathbb R^D$.

Under the null, group outcomes are independent and the weight law in one group is $d_\omega m_\omega/2^{t^2}$. Sign changes and permutations of Majoranas kill the means and cross moments of different pairs and equalize the diagonal moments. In particular

$$
\mathbb E_0 V=0,\qquad \mathbb E_0 VV^\top=a_t I_D,\qquad
a_t=\frac{4\mathbb E_0|\omega|^2}{d}. \tag{1}
$$

**Claim.** $t/5\le a_t\le t$. For $t=1$ this holds directly. For $t\ge2$ put $\delta=(t-1,t-2,\ldots,0)$. In the above normalization the trace identity [2, Section 3, equation (2)] gives

$$
td/4=\mathbb E_0|\omega|^2+2\mathbb E_0\langle\omega,\delta\rangle .
$$

Indeed $\sum_{a<b}(G_{ab}/2)^2$ on one group acts by $|\omega|^2+2\langle\omega,\delta\rangle$ on that irreducible, and each summand has normalized trace $t/4$ since different copies give traceless cross terms. This identity uses no restriction comparing the number of modes to the number of copies. The last weight coordinate can have either sign and its multiplier in $\delta$ vanishes. Using $|\delta|^2=(t-1)d/6$ and Cauchy–Schwarz, $x=a_t/t$ satisfies

$$
x\le 1,\qquad 1\le x+4\sqrt{\frac{t-1}{6t}}\sqrt x .
$$

At $x=1/5$ the right side is at most $1/5+4/\sqrt{30}<1$. This proves the claim, including $t=2$ where the full orthogonal averaging in (1) matters.

## 3. Likelihood on the full block

Allow each copy to be $(1-\lambda)I/2^m+\lambda\rho$ for a common $\sqrt{3/4}\le\lambda\le1$, independently. Section 6 realizes this condition after resets. Let $\tau$ denote the normalized trace on the full block. Its likelihood operator $W$ is the block density matrix multiplied by $2^{mt}$.

Write $\Gamma_{ab}=\operatorname{Tr}(\rho B_{ab})$ in the chosen frame, before dilution. In a canonical basis of $\theta$, the Hamiltonian is a sum of commuting terms $s_j Z_j$ on disjoint pairs, with $\sum_j s_j^2=r^2$. Under normalized trace these $Z_j$ are independent uniform signs, since every nonempty product is traceless. The undiluted one-copy likelihood is $\prod_j(1+\gamma_j Z_j)$ with $\gamma_j=\tanh s_j$. Only the corresponding Cartan components of $\Gamma$ survive in this basis, with values $\gamma_j$. Both coefficient matrices transform by orthogonal conjugation. Hence

$$
0.9r^2\le |\Gamma|^2=\sum_j\gamma_j^2\le r^2.
$$

For instance, $|\tanh s|\ge |s|-|s|^3/3$ follows by integration from $\tanh^2 s\le s^2$, and $|s|\le1/5$.

Expand in the products of the $mt$ commuting signs over all copies. Dilution multiplies each nonconstant one-copy coefficient by $\lambda$. Distinct monomials are orthonormal in normalized trace. With $u=t|\Gamma|^2\le tr^2\le1/25$ we obtain

$$
W=I+\lambda G(\Gamma)+R,\qquad
\tau W^2\le\prod_j(1+\gamma_j^2)^t\le e^u,
$$

$$
\tau R^2\le \prod_j(1+\gamma_j^2)^t-1-u
\le e^u-1-u\le 0.53u^2. \tag{2}
$$

The first inequality in the second line bounds each coefficient of degree at least two by its undiluted value in absolute value. In particular it does not subtract the undiluted linear term from a diluted second moment. The last inequality follows from $e^u\le 1/(1-u)$ and the Taylor remainder $e^u u^2/2$.

For a block effect density $E$ put $A_E(H)=\operatorname{Tr}(EH)/\operatorname{Tr}E$, omitting zero effects. The outcome likelihood is $A_E(W)$. For Hermitian $H$ and $j=2,4$ spectral Jensen and POVM completeness give

$$
\mathbb E_0 |A_E(H)|^j\le\tau |H|^j .
$$

We have $A_E(G(\Gamma))=V\cdot P\Gamma$. For retained pairs this is the definition and product factorization. Cross-group terms are odd under an individual group parity, while pairs entirely in the unused group have zero trace there. Thus for the conditional mean $\mu=\mathbb E V$ in the chosen frame,

$$
|\mu-\lambda a_t P\Gamma|
=\left|\mathbb E_0 V A_E(R)\right|
\le \sqrt{a_t}\sqrt{\tau R^2}. \tag{3}
$$

Apply Cauchy–Schwarz in an arbitrary fixed unit direction and use (1). This step avoids a factor $\sqrt D$.

We will also need the full conditional covariance $\Sigma$. For any unit $v\in\mathbb R^D$, extend it by zeros to a full skew coefficient matrix $\tilde v$. Then $v\cdot V=A_E(G(\tilde v))$ and

$$
\mathbb E_0(v\cdot V)^4\le\tau G(\tilde v)^4\le3t^2.
$$

Indeed after orthogonal reduction of $\tilde v$, the generator is a sum of independent signs under normalized trace with squared coefficients summing to $t$. Its fourth moment is three times the squared variance less twice the sum of fourth powers of the coefficients. We can now change measure using (2),

$$
v^\top\Sigma v\le\mathbb E(v\cdot V)^2
\le \sqrt{\tau W^2}\sqrt{\mathbb E_0(v\cdot V)^4}
\le 2t. \tag{4}
$$

In particular this handles dependence across groups under the alternative.

## 4. Frames carrying enough signal

For a Haar frame let $Y=|P\Gamma|^2$ and $H=\mathbb E_{\rm frame}Y$. Since $m\le(g+1)t-1\le g(2t-1)$,

$$
mt\le D\le 2mt,\qquad
H=\frac{D}{p_m}|\Gamma|^2\ge \frac{9}{20}\frac{t}{m}r^2 .
$$

Each rotated coordinate has the form $Z=u_1^\top\Gamma_*u_2$ for a fixed skew matrix $\Gamma_*$ and a uniform orthonormal pair in dimension $b=2m$. Conditional on $u_1$, the second vector is uniform on the sphere in its orthogonal complement and $\Gamma_*^\top u_1$ lies there. Hence

$$
\mathbb E Z^2=\frac{\mathbb E S}{b-1},\qquad
\mathbb E Z^4=\frac{3\mathbb E S^2}{(b-1)(b+1)},\qquad
S=|\Gamma_*^\top u_1|^2 .
$$

For $A=\Gamma_*\Gamma_*^\top$, spherical moments give $\mathbb E S=\operatorname{Tr}(A)/b$ and $\mathbb E S^2=((\operatorname{Tr} A)^2+2\operatorname{Tr}(A^2))/(b(b+2))\le3(\mathbb E S)^2$. These formulas follow by factoring a standard Gaussian into its independent length and direction. Thus $\mathbb E Z^4\le9(\mathbb E Z^2)^2$. Cauchy–Schwarz for every pair of coordinate squares gives $\mathbb E Y^2\le9 H^2$. By Paley–Zygmund,

$$
\Pr(Y\ge H/2)\ge 1/36.
$$

For such a frame (1)–(3) imply

$$
\frac{|\mu|}{\sqrt{a_t}}
\ge \lambda\sqrt{a_t}\sqrt{Y}-\sqrt{0.53}\,tr^2
\ge\left(\sqrt{\frac34\frac15\frac9{40}}-\frac{\sqrt{0.53}}5\right)\frac{tr}{\sqrt m}
>0.03\,\frac{tr}{\sqrt m}.
$$

Consequently the squared signal $h=|\mu|^2$ obeys

$$
h\ge M,\qquad M=\frac{t^3 r^2}{10000m}. \tag{5}
$$

The probability bound holds separately for every fixed alternative. It need not hold simultaneously for all parameters in one frame.

## 5. From signal to a test

Preselect 128 independent frames. In each frame use two independent batches of

$$
b_0=\left\lceil 1000t\sqrt D/M\right\rceil
$$

blocks each. In each block perform Section 2, with fresh apparatus. In one frame let $T=\overline V_1\cdot\overline V_2$ be the inner product of the two batch means. Reject maximal mixing if **any** frame gives $T\ge M/2$. The frame is reused within both batches. Only the final classical processing compares outcomes.

Condition on the frame. Expanding the two means around $\mu$, independence and centering make the two linear terms and the bilinear term pairwise uncorrelated. By (4),

$$
\mathbb E T=h,\qquad
\operatorname{Var}T=\frac{2\mu^\top\Sigma\mu}{b_0}+
\frac{\operatorname{Tr}(\Sigma^2)}{b_0^2}
\le\frac{4th}{b_0}+\frac{4Dt^2}{b_0^2}.
$$

At the null $h=0$, so the total false rejection probability is at most $128\cdot16/10^6<1/3$. On a frame satisfying (5), the distance from the threshold is at least $h/2$. Chebyshev bounds the conditional miss probability by

$$
\frac{16t}{b_0 h}+\frac{16Dt^2}{b_0^2 h^2}\le 16/1000+16/10^6<0.02 .
$$

The unconditional probability of missing on all frames is at most $(1-0.98/36)^{128}<1/3$ by independence across frames. No blocks, frames or measurements are selected using earlier data.

The total number of copies is at most

$$
256t b_0\le 256\left(10^7\sqrt2\frac{m^{3/2}}{\sqrt t\,r^2}+t\right).
$$

As $t\le m$ and $r^2\le1$, the last term inside parentheses is bounded by $m^{3/2}/(\sqrt t\,r^2)$. Taking $t=k$ and $\lambda=1$ proves the clean assertion.

## 6. Hidden independent resets

Assume the stored copy of age $j=0,\ldots,t-1$ has independently survived with probability $q_j=e^{-\zeta j}$ and otherwise has been replaced by the maximally mixed state. Survival is unobserved. Take

$$
t=\max(1,\lfloor L/4\rfloor),\qquad \lambda=e^{-\zeta(t-1)} .
$$

This gives $L/8\le t\le k$. For $t=1$ the only copy is fresh. Otherwise Bernoulli's inequality gives $\lambda^2\ge1-(t-1)(1-e^{-2\zeta})\ge3/4$. At measurement apply independently to each slot the channel which keeps it with probability $\lambda/q_j$ and replaces it by the maximally mixed state otherwise. These fixed channels can be absorbed into the block POVM. Their parameters require no survival flags. The null stays fixed and each alternative block becomes exactly the product in Section 3. Thus Section 5 applies with a cost multiplier at most $\sqrt8$ relative to using $L$ in the rate. For both assertions one may use $C=12\cdot10^9$.

The proof permits arbitrary block POVMs as in the question. If finite randomness is desired, the outer frame can match Haar polynomial moments through degree eight by a finite convex combination on the compact group. These moments suffice for Section 4. For the group POVM, use finite quadrature for each weight separately. Match the integral of the list consisting of the effect matrix and its trace times each monomial in the score of degree one or two. Its integral lies in the convex hull of a compact set in a finite-dimensional real space. Multiplying each sampled effect by its quadrature weight leaves its score unchanged. This preserves completeness and (1), and Jensen still applies. No efficiency bound for this discretization is needed.

## References

1. R. Rubin, [What joint measurements buy in testing and estimating invariants of fermionic Gaussian states](https://arxiv.org/abs/2612.19191v2), Sections 3, 4 and 7 and Appendix I.
2. R. Rubin, [Upper and lower bounds for few-copy Gaussian tomography, and the absence of a fermionic warm regime](https://arxiv.org/abs/2611.07271v2), Section 3, Theorem 3.6 and the Casimir identity (2).
3. R. Rubin, [Sample complexity of learning fermionic and bosonic Gaussian states with single-copy and entangled measurements](https://arxiv.org/abs/2611.13428v4), Proposition 2.4 and Section 10.
