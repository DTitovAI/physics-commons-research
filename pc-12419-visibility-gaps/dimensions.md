# A strict finite-setting gain in every finite dimension

We keep the depolarizing model of [PC-12419](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12419). Write $\eta_{k,d}$ for the visibility guaranteed for arbitrary $k$ finite POVMs and $\lambda=\inf_k\eta_{k,d}$. In dimension two the [main proof](proof.md) gives a stronger rate above $1/2$. The theorem here is independent of an evaluation of $\lambda$.

For $d\ge2$ define
$$
 H_d=\sum_{j=1}^d 1/j,\quad z=\frac{d-H_d}{d-1},\quad
 q_d=\frac1d\left[z(1-1/d)^2\right]^{d-1},\qquad
 c_d=\frac{d q_d^3}{128(d+1)d^8(d-1)^3}.
$$

**Theorem.** For all finite $k\ge2$,
$$
 \eta_{k,d}\ \ge\ \lambda+c_d/k^2 .
$$
In particular no finite list attains the all-settings threshold. The constant is deliberately conservative. It is only polynomially small in dimension since $H_d\le 1+\log d$ and $(d-1)\log z=-\log d+O(1)$ using the matching integral lower bound on $H_d$. We do not assume that an infinite family of projections is extremal among POVMs.

## 1. Comparing a single test with Haar measure

Use normalized trace $\tau=\operatorname{Tr}/d$ and $\mathcal D_s(X)=sX+(1-s)\tau(X)I$. For a finite list of Hermitian tests $X_a$ write
$$
 h_X(P)=\max_a\operatorname{Tr}(P X_a),\qquad
 m_s(X)=\max_{\text{POVM }E}\sum_a\tau(E_a\mathcal D_s(X_a)).
$$
Here $P$ is a rank-one projector and $\mu$ is Haar probability on such projectors. Then
$$
 m_\lambda(X)\le\int h_X(P)\,d\mu(P). \tag{1}
$$
Indeed rotate an optimizing measurement and its tests together by any finite collection of unitaries. At $\lambda$ these measurements after noise are compatible by closedness for each finite collection. Against the rotated tests with any convex weights, the parent payoff cannot exceed the maximum over pure states of the corresponding weighted sum of rotated $h_X$. This follows by decomposing each parent effect into weighted rank-one projectors, with total normalized trace one. Finite quadratures of the unitaries approach the Haar average uniformly in $P$ by uniform continuity on the compact product. This proves (1) without assuming a universal parent.

In particular $1/(d+1)\le\lambda\le 1-z$. The lower bound follows by using the common POVM $dP\,d\mu(P)$ with conditional probabilities $\operatorname{Tr}(P E_a)$. Integration yields $(E_a+\operatorname{Tr}(E_a)I)/(d+1)$ by the Haar second moment (the average of $P^{\otimes2}$ is the normalized symmetric projector, by invariance and trace). Products of the response probabilities give a finite parent after integration. For the upper bound use an orthonormal basis of test projectors in (1) and the matching measurement. The left is at least $\lambda+(1-\lambda)/d$. The squared moduli of a complex Haar vector are uniform on the simplex, by normalizing independent exponential variables from complex Gaussians. The expected maximum coordinate is $H_d/d$, by inclusion-exclusion on the tails $(1-jt)_+^{d-1}$ and integration, using $\sum_{j=1}^d(-1)^{j+1}\binom dj/j=H_d$.

## 2. Normalizing a strict witness

Suppose there is incompatibility at $\eta=\lambda+t$ where $t=c_d/k^2$. Then $\eta<1$ and $1-\eta\ge z(1-1/d)$ since $z\ge1/2$ and $t\le1/(128d^8)$. By separation there are tests with sum of individual noisy optimal payoffs strictly exceeding the compatible optimum. In each setting keep only the nonzero outcomes of an extreme optimizer. There are at most $d^2$ since a real dependence between the effects gives two small opposite rescalings preserving positivity and the sum. This restriction preserves the noisy optimum and can only decrease the compatible optimum.

The individual dual optimum is $\min \tau(Y_i)$ subject to $Y_i\succeq\mathcal D_\eta(X_{ia})$ for all retained $a$, by finite SDP duality with strict feasibility. Replace $X_{ia}$ by $\eta(X_{ia}-\mathcal D_\eta^{-1}(Y_i))$. The same scalar shift of total payoff and positive scaling applies to both sides. In the resulting tests, denoted anew by $X_{ia}$, we have
$$
 X_{ia}=(1-\eta)\alpha_{ia} I-B_{ia},\quad
 B_{ia}\succeq0,\quad \alpha_{ia}=\tau(B_{ia}),\quad
 B_{ia} E_{ia}=0.
$$
Here $B_{ia}$ is the original dual slack and the last equation follows by complementary slackness. Every retained $B$ has a kernel. Set $R_i=\max_a\alpha_{ia}$, normalize $\sum_i R_i=1$, and ignore identically zero settings. All zero is incompatible with strict separation. The compatible dual supplies a Hermitian $Z$ of strictly negative normalized trace with
$$
 Z\succeq\sum_i X_{i a_i}\quad\text{for every tuple}.
$$
Adding $-\tau(Z)I$ gives a traceless $Z$ satisfying all inequalities strictly.

For a pure $P$ choose maximizing labels $a_i(P)$ for $h_{X_i}(P)$. Define $C(P)=Z-\sum_i X_{i a_i(P)}\succ0$,
$L(P)=\sum_i\alpha_{i a_i(P)}$ and $e(P)=\operatorname{Tr}(P C(P))$. We have $0\le L\le1$ and $\tau(C(P))=\eta L(P)$. To bound the mean of $e$, add $t\alpha_{ia}I$ to every test, obtaining $(1-\lambda)\alpha_{ia} I-B_{ia}$. At visibility $\lambda$ the noisy tests become $-\lambda B_{ia}$, with individual optimum zero attained at the retained $E_{ia}$. By (1) the mean of their envelope is nonnegative. Returning to the original tests costs at most $t R_i$ per setting. Hence
$$
 \mathbb E e(P)\le t. \tag{2}
$$

## 3. Selected trace and changes of labels

In a fixed setting take a largest-trace slack $B$ and a unit kernel vector $u$. Condition on $x=\operatorname{Tr}(P uu^*)$. The conditional expectation of $\operatorname{Tr}(PB)$ is $d R_i(1-x)/(d-1)$ by symmetry. Since $h_{X_i}(P)\le (1-\eta)\alpha_{i a_i(P)}$, comparison with the positive part of this particular test followed by conditional Jensen yields
$$
 \mathbb E\alpha_{i a_i(P)}
 \ \ge\ R_i\, \mathbb E\left(1-\frac{1-x}{b}\right)_+
 \ = R_i b^{d-1}/d\ \ge\ R_i q_d,
 \qquad b=(1-\eta)(d-1)/d .
$$
Here $1-x$ has density $(d-1)y^{d-2}$ on the unit interval. Thus $\mathbb E L\ge q_d$. This step also covers zero slacks among other labels.

Take $\rho=q_d/[8 k d^4(d-1)]$. For any nonconstant Hermitian difference $A$ between tests in the same setting divide by its spectral width, so the width is one. Then
$$
 \Pr\{|\operatorname{Tr}(PA)|\le2\rho\}\le4\rho(d-1).
$$
In an eigenbasis condition on the other coordinates and on the sum $s$ of the extreme coordinates of the uniform simplex point. The split between the two is uniform, so the conditional probability is at most $4\rho/s$. The mean of $1/s$ is $d-1$ by the beta density with parameters $2,d-2$ for $d>2$ and $s=1$ for $d=2$. Constant differences create no changes of order, with fixed tie-breaking for identical tests. The union of all exceptional bands has probability at most $2 k d^4(d-1)\rho=q_d/4$.

## 4. Rotate once and average

Write $P=ww^*$, sample a uniform unit $v\perp w$ and let $P'$ project on $\sqrt{1-\rho^2}w+\rho v$. It is again Haar, and $\|P'-P\|_1=2\rho$. Outside the bands no maximizing label changes. Indeed a width-one difference after subtracting its minimum eigenvalue has operator norm one. Conditional on such a good $P$, the mean projector is $(1-\rho^2)P+\rho^2(I-P)/(d-1)$. Since $C(P')=C(P)$ and $1-\rho^2-\rho^2/(d-1)\ge0$,
$$
 \mathbb E[e(P')\mid P]\ \ge\ \rho^2 d\eta L(P)/(d-1).
$$
On bad points keep only nonnegativity. The good points carry at least $3q_d/4$ of the integral of $L$. Therefore
$$
 \mathbb E e(P')\ge\frac{3q_d d\rho^2}{4(d-1)(d+1)}
      =\frac{3c_d}{2k^2}>t ,
$$
contradicting (2). This proves the assertion for arbitrary outcome counts.
