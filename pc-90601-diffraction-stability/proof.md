# Dimension-free stability for coded diffraction with logarithmically many masks

## 1. Claim and background

In [PC-90601](https://openrsi.foundation/openrsi-physics/commons/p/PC-090601/), write $x=x_\star$. Let $f_k(i)=e^{2\pi \mathrm{i}ki/n}$, $a_{\ell k}=D_\ell^*f_k$, $(Bv)_{\ell k}=a_{\ell k}^*v$ and $\mathcal A(H)_{\ell k}=a_{\ell k}^*Ha_{\ell k}$. The $nL$ mask variables are independent copies of a symmetric complex $d$ with $\mathbb Ed=\mathbb Ed^2=0$, $\mathbb E|d|^2=1$, $\mathbb E|d|^4=2$, $|d|\le M$. Write $\mu$ for the uniform probability on the $nL$ row indices, and use subscripts $\mu,p$ for the corresponding normalized norms. Unsubscripted vector norms are Euclidean. For row arrays put $\langle Y,Z\rangle_\mu=\mu(\overline Y Z)$.

**Theorem.** Given $M\ge\sqrt2,\ \omega\ge1$, for all sufficiently large $n$ and every integer $L\ge b\log n$, with probability at least $1-Kn^{-\omega}$,
$$
\|\mathcal A(X-xx^*)\|_{\mu,1}\ \ge\ c_1\|X-xx^*\|_F
\qquad\text{for every Hermitian } X\succeq0.
$$
Here $x$ is any unit vector fixed in advance. The constants $b,K,c_1>0$ and the size threshold depend only on $M,\omega$. The requested conclusion follows with $c=c_1^2$ by Cauchy–Schwarz, taking the upper mask-count constant to be $2b$.

[Cai, Jin, Wu and Xia, Theorem 2 and §VIII](https://arxiv.org/pdf/2609.30825v1#page=36) obtain a squared lower bound with a factor $1/\log^4(2n)$ and ask about removing the loss. We retain the approach of controlling exceptional rows and separating the tangent and positive parts. The main step here is §3, a uniform small-set estimate at a **fixed positive** row fraction. The summation uses a gradient evaluated several blocks back and only the most recent gradient differences. This avoids summing a constant error in norm over all coefficient scales. For context on noiseless recovery see also [Huang and Li](https://arxiv.org/abs/2608.02450).

## 2. Tools used in the proof

Parseval, applied separately to every mask, gives
$$
\|Bv\|_{\mu,2}^2=\frac1L\sum_\ell\|D_\ell v\|^2\le M^2\|v\|^2. \tag{1}
$$
For any single row $a$ one has, for Hermitian $T$,
$$
\mathbb E aa^*=I,\qquad
\mathbb E[(a^*Ta)aa^*]=T+\operatorname{tr}(T)I,\qquad
\mathbb E(a^*Ta)^2=\|T\|_F^2+(\operatorname{tr}T)^2. \tag{2}
$$
In the fourth-moment expansion, the two pairings matching conjugated and unconjugated factors each contribute one, including both contributions on the full diagonal. The remaining pairing with distinct indices vanishes by $\mathbb Ed^2=0$. Also $\mathbb E|a^*v|^8\le C_M\|v\|^8$: group the eight indices by equalities. A singleton gives zero, and for each other partition use $|d|\le M$ and $\sum_i|v_i|^r\le\|v\|^r$ for each block size $r\ge2$.

**Scalar concentration.** For independent complex coordinates supported in the disk of radius $M$, a convex function $F$ on the real Euclidean product space with Lipschitz constant $D>0$ satisfies
$$
\Pr\{F>\mathbb EF+s\}\le\exp(-s^2/(8M^2D^2)). \tag{3}
$$
Here is a derivation. Put $F_i$ equal to the infimum as coordinate $i$ ranges over its disk. At any point on the product of disks a single subgradient $z$ gives $0\le F-F_i\le2M|z_i|$, hence $\sum_i(F-F_i)^2\le4M^2D^2$. For $Y>0$ use $\operatorname{Ent}(Y)=\mathbb E(Y\log Y)-\mathbb EY\log\mathbb EY$. Independence gives $\operatorname{Ent}(Y)\le\sum_i\mathbb E\operatorname{Ent}_i(Y)$, where the subscript integrates that coordinate only. Indeed, split off one coordinate by the entropy chain identity and use convexity of entropy on the remaining expectation, then iterate. Convexity follows from joint convexity of $u\log(u/v)$ applied with $u=Y,v=\mathbb EY$. For $Y=e^{tF}$, $t>0$, insert the trial constant $q=e^{tF_i}$ in $\operatorname{Ent}_i(Y)=\inf_{q>0}\mathbb E_i[Y\log(Y/q)-Y+q]$. The inequality $u-1+e^{-u}\le u^2/2$ for $u=t(F-F_i)\ge0$ gives
$\operatorname{Ent}(Y)\le2M^2D^2t^2\mathbb EY$. Integrating the resulting upper bound on $(t^{-1}\log\mathbb Ee^{tF})'$ from zero and optimizing the exponential Markov bound proves (3). There is no independence requirement within a complex entry.

**Matrix averaging.** For independent self-adjoint $Z_\ell$ in real or complex dimension $d_0\le2n$ with operator norm at most $A_0$, each fixed $s>0$ satisfies
$$
\Pr\left\{\left\|L^{-1}\sum_\ell(Z_\ell-\mathbb EZ_\ell)\right\|_{\rm op}>s\right\}\le n^{-\omega}
\quad\text{if } L\ge C_{A_0,s,\omega}\log n. \tag{4}
$$
Indeed, Jensen's inequality with independent copies bounds the $2p$ moment of the norm of the centered sum by that of the sum of copy differences. Multiply the independent differences by independent random signs without changing the law. Bound the norm power by the trace of the even power. After averaging signs only even-multiplicity index words remain. There are at most $(2p)^pL^p$ by pairing positions, and each trace has absolute value at most $d_0(2A_0)^{2p}$. Markov gives $d_0(8pA_0^2/(Ls^2))^p$. Take $p=\lceil(\omega+4)\log n\rceil$ and increase the constant in $L$. Only whole masks will be used as independent matrix summands.

## 3. Uniform small-set estimate

For every fixed $\eta>0$ there are $\delta>0,b_0,N_0$ depending only on $M,\omega,\eta$ such that, for $n\ge N_0$, $L\ge b_0\log n$, except on a set of probability at most $2n^{-\omega}$,
$$
\|\mathbf1_E Bv\|_{\mu,2}\le\eta\|v\|
\quad\text{simultaneously for all } v\in\mathbb C^n,\quad \mu(E)\le\delta. \tag{5}
$$

### 3.1. Blocks and a bound for one block

Use the unit ball grid with real and imaginary coordinates multiples of $n^{-2}$. Every unit vector can be rounded toward zero to a grid point with Euclidean error at most $\sqrt2 n^{-3/2}$. For each grid point $v$, sort the coordinates in decreasing modulus, breaking ties by index. Let $v_j$ be the part on ranks $m_j=2^j$ through $\min(2m_j-1,n)$, for $0\le j<J=1+\lfloor\log_2 n\rfloor$. Put $\alpha_j=\sqrt{m_j}\|v_j\|_\infty$. Then
$$
\|v_j\|\le\alpha_j,\qquad \sum_j\alpha_j^2\le3. \tag{6}
$$
Indeed $\alpha_0^2\le1$ and $\alpha_j^2\le2\|v_{j-1}\|^2$ for $j>0$. For $n\ge2$ each coordinate has at most $n^8$ possible values. A prefix through block $t$, including the ordered indices, therefore has at most $n^{20m_t}$ possibilities. This also bounds the number of normalized nonzero blocks $w=v_t/\alpha_t$.

Fix a small constant $\tau>0$. For such a deterministic $w$ with $\|w\|\le1,\ \|w\|_\infty\le m_t^{-1/2}$ set
$$
F_w=\max_{\mu(E)\le\delta_0}\|\mathbf1_E Bw\|_{\mu,2}.
$$
For any $R>0$, $\mathbb EF_w^2\le R^2\delta_0+2/R^2$, by splitting at $|Bw|=R$ and using (2) with $T=ww^*$. Choose $R$ large and then $\delta_0>0$ small so that $\mathbb EF_w\le\tau/2$. As a function of all mask entries $F_w$ is convex with Lipschitz constant at most $1/\sqrt{m_t L}$, by (1) applied in its equality form to the differences of the masks. Thus (3) and a union bound over blocks and levels give
$$
\|\mathbf1_E Bv_j\|_{\mu,2}\le\tau\alpha_j\qquad (\mu(E)\le\delta_0) \tag{7}
$$
for every grid point and $j$, except with probability at most $\sum_t n^{20m_t}\exp(-\tau^2m_t L/(32M^2))\le n^{-\omega}$ once $b_0$ is large enough. The maximum includes row sets chosen from the data.

### 3.2. Pairing with a prefix

Let $Y_t=B\sum_{i=0}^t v_i$ and $Y_{-1}=0$. Fix a radius $K_0>0$ to be specified below. Use
$$
\phi(z)=(|z|-K_0)_+^2,\qquad
g(z)=2(z-\Pi(z)),
$$
where $\Pi$ is Euclidean projection onto the closed disk of radius $K_0$. Thus $g$ is the real gradient of $\phi$ and is 2-Lipschitz. Indeed the projection inequalities give $\operatorname{Re}\overline{(\Pi z-\Pi u)}(z-u)\ge|\Pi z-\Pi u|^2$, so $I-\Pi$ is nonexpansive. Put $G_t=g(Y_t)$ entrywise, $G_{-1}=0$.

Fix an ordered deterministic grid prefix through $t$ and $j>t$. Let $I$ be the complement of its indices. Condition on the entries of every mask **on the fixed prefix indices only**. Take $G=G_t$ or $G_t-G_{t-1}$. For either choice the conditional array $G$ is fixed. Define
$$
Z=\sup_{\operatorname{supp}w\subseteq I,\ \|w\|\le1,\ \|w\|_\infty\le1/\sqrt{m_j}}
|\langle G,Bw\rangle_\mu|.
$$
Writing $q_{\ell i}=n^{-1}\sum_k f_k(i)G_{\ell k}$ gives
$$
\langle G,Bw\rangle_\mu=\sum_{i\in I}w_i\,L^{-1}\sum_\ell\overline{q_{\ell i}}d_{\ell i},
\qquad \sum_{\ell,i}|q_{\ell i}|^2=L\|G\|_{\mu,2}^2 .
$$
Using just the Euclidean norm constraint and taking the conditional second moment of the coefficient vector gives $\mathbb E[Z\mid\text{prefix masks}]\le\|G\|_{\mu,2}/\sqrt L$. The squared Lipschitz constant of this convex supremum in the remaining entries is at most
$$
\sup_w L^{-2}\sum_{\ell=1}^L\sum_{i\in I}|w_i q_{\ell i}|^2\le\frac{\|G\|_{\mu,2}^2}{m_jL},
$$
where all masks are summed and the index restriction applies to $i$. Apply (3) conditionally, then integrate. For a sufficiently large $C=C(M,\omega)$ we have
$$
|\langle G,Bv_j\rangle_\mu|
\le\alpha_j\|G\|_{\mu,2}
\left(L^{-1/2}+C\,2^{(t-j)/2}\sqrt{\log n/L}\right) \tag{8}
$$
simultaneously for all grid points, $t<j$ and both choices of $G$. Indeed the failure probability is at most
$2J\sum_t n^{20m_t}\exp(-C^2m_t\log n/(8M^2))\le n^{-\omega}$.
If $G=0$ or $\alpha_j=0$ the bound is automatic. The supremum already covers every possible continuation, so the count only pays for prefixes. In particular, there was no conditioning on a ranking selected by the random masks.

### 3.3. Summing the squared tail

Take $8M^2/K_0^2\le\delta_0$. By the gradient bound,
$$
\phi(z+u)\le\phi(z)+\operatorname{Re}(\overline{g(z)}u)
+|u|^2\,\mathbf1_{\{|z|>K_0/2\}\cup\{|u|>K_0/2\}} .
$$
When the indicator vanishes all terms vanish. For $z=Y_{j-1}$ and $u=Bv_j$ the indicated rows have mass at most $8M^2/K_0^2$ by (1) and the unit ball condition. By (7) and (6), all remainders together cost at most $3\tau^2$ after averaging. It remains to bound $\sum_j|\langle G_{j-1},Bv_j\rangle_\mu|$.

Let $h=\lceil\log_2 J\rceil$. For each $j$ use the term $G_{j-h}$ if $j\ge h$ (zero otherwise), plus the differences $G_{j-r}-G_{j-r-1}$ for $1\le r<h$, $r\le j$. This adds up to $G_{j-1}$. The old gradients have norm at most $2M$ by (1), and the differences at index $t$ have norm at most $2M\alpha_t$. By (8) the old terms together cost at most
$$
2M\sqrt{3J}\left(L^{-1/2}+C\,2^{-h/2}\sqrt{\log n/L}\right).
$$
For the differences use $\sum_{j\ge r}\alpha_j\alpha_{j-r}\le3$. Their total is at most
$$
6M\left(hL^{-1/2}+C\sqrt{\log n/L}\sum_{r\ge1}2^{-r/2}\right).
$$
Since $J=O(\log n)$, $J2^{-h}\le1$ and $h=O(\sqrt J)$, telescoping yields
$$
\mu\phi(Bv)\le3\tau^2+C'(M,\omega)\sqrt{\log n/L}. \tag{9}
$$
For a general unit vector and any $\mu(E)\le\delta$, use rounding, (1) and $|z|\le K_0+\sqrt{\phi(z)}$. The left side of (5) is bounded by
$$
M\sqrt2 n^{-3/2}+K_0\sqrt\delta+
\big(3\tau^2+C'(M,\omega)\sqrt{\log n/L}\big)^{1/2}.
$$
Choose $\tau$ sufficiently small, then $R,\delta_0,K_0$ as above, then $\delta$ sufficiently small and $b_0,N_0$ sufficiently large. This proves (5) by homogeneity.

## 4. A tangent lower bound

Consider the real vector space of $T=xv^*+vx^*$ with $x^*v$ real. This representation is unique, with $\|T\|_F^2=2\|v\|^2+2|x^*v|^2$. For fixed $U\ge1$, average $\mathbf1_{\{|a^*x|\le U\}}(a^*Ta)^2$ over a single mask. It is a positive quadratic form on that space, bounded by $4U^2M^2\|v\|^2$ by (1) for one mask. Its expectation is at least $(1-C_M/U^2)\|T\|_F^2$ by (2), since the discarded expectation per row is at most
$$
4U^{-2}\mathbb E\big[|a^*x|^4|a^*v|^2\big]\le C_M U^{-2}\|v\|^2
$$
by Cauchy–Schwarz and the moment bounds. Choose $U=U(M)$ to make the loss at most $1/4$. Apply (4) to the representing operators in Frobenius geometry, with $s=1/4$. The retained empirical quadratic form is at least $\|T\|_F^2/2$ for all $T$ on one event.

Apply (5) with $\eta=1/(4U)$ and choose $V\ge1$ with $M^2/V^2\le\delta$. Discard also rows with $|a^*v|>V\|v\|$, a fraction at most $\delta$ by (1). Even allowing $v$ to depend on the masks, the additional loss is at most $4U^2\eta^2\|v\|^2\le\|T\|_F^2/4$. On what remains $|a^*Ta|\le2UV\|T\|_F$. Thus, including the trivial case $T=0$,
$$
\|\mathcal A(T)\|_{\mu,1}\ge c_T\|T\|_F,\qquad c_T=(8UV)^{-1}. \tag{10}
$$

## 5. The entire positive semidefinite cone

Choose $\epsilon\in(0,1/2)$ so small that $M^2\sqrt2\epsilon/(1-\epsilon)\le c_T/2$. For constant $W\ge1$ form
$$
Z=\mu\big[(2-\min(|a^*x|^2,W))aa^*\big].
$$
Without truncation its expectation is $I-xx^*$ by (2). The change in expectation tested on any unit $w$ is bounded by $W^{-1}\mathbb E(|a^*x|^4|a^*w|^2)\le C_M/W$ per row. Choose $W=W(M,\epsilon)$ to make this at most $\epsilon/2$. The single-mask summand (averaged over the $n$ frequencies) has norm at most $(W+2)M^2$ by (1). Hence (4) with $s=\epsilon/2$ gives
$\|Z-(I-xx^*)\|_{\rm op}\le\epsilon$.

Let $H=X-xx^*$ and $P=(I-xx^*)X(I-xx^*)\succeq0$. Then $H=T+P$ with $v=(I-xx^*)Hx+\frac12(x^*Hx)x$ in §4. Put $D=\|\mathcal A(H)\|_{\mu,1}$. Using $\operatorname{tr}((I-xx^*)T)=0$ and the rank bound two for $T$, we get
$$
(1-\epsilon)\operatorname{tr}P
\le (W+2)D+\sqrt2\epsilon\|T\|_F .
$$
Indeed $|\operatorname{tr}(ZH)|\le(W+2)D$, and testing the operator error against $T$ costs at most $\epsilon\|T\|_*$ in nuclear norm. On the other hand, (10) and (1) imply
$$
c_T\|T\|_F\le D+\mu\mathcal A(P)\le D+M^2\operatorname{tr}P.
$$
Substitution and the choice of $\epsilon$ give $\|T\|_F\le 2[1+M^2(W+2)/(1-\epsilon)]D/c_T$. The trace bound then controls $\|P\|_F\le\operatorname{tr}P$ by a constant times $D$. This proves the theorem.

All constants were fixed before sampling. Taking the largest required lower coefficient for $L$ and the largest size threshold makes the two events from §3 and the two applications of (4) hold together with failure probability at most $4n^{-\omega}$. This is a separate probability guarantee for each fixed $x$. It imposes no rank, trace, or independence requirement on $X$. No claim about the other questions in §VIII is needed.
