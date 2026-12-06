# Conditional independence under local and collective monitoring of an interacting qubit ensemble

Denis Titov · Independent researcher · 6 December 2026
[Physics Commons PC-3402](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3402) · [Sources and scope](README.md) · [Work log](log.md)

## 1. Results and conventions

Write $n=|1\rangle\langle1|$, $K=\sum_{i=1}^M n_i$ and $H_M=J K^2/M$ with $J$ real and fixed. This includes a genuine pair interaction when $J\ne0$. Take arbitrary permutation-invariant initial states $\Gamma_M$, without requiring support on the bosonic subspace. Fix a one-qubit density matrix $r$ and define

$$
 p=\operatorname{tr}(nr),\qquad c=|r_{01}|,\qquad
 \delta=\|\Gamma_M^{(2)}-r^{\otimes2}\|_1\longrightarrow0 .
$$

Superscripts denote reduced states on distinct sites. Norms are trace norms without the factor $1/2$. All records are efficient diffusive measurements. For a self-adjoint measurement operator $A$ we use

$$
 \mathcal D_A(s)=AsA-\tfrac12\{A^2,s\},\qquad
 \mathcal H_A(s)=As+sA-2\operatorname{tr}(As)s.
$$

Each independent channel contributes $\mathcal D_A(s)dt+\mathcal H_A(s)dW$ and has output $dY=2\operatorname{tr}(As)dt+dW$. The Hamiltonian contributes $-i[H,s]dt$. The $W$'s are innovations under the physical law. In this note the measured quantities are conserved by the Hamiltonians (quantum nondemolition, QND).

**Local result.** For $A_i=\sqrt\gamma n_i$, $\gamma>0$, add bounded diagonal feedback driven by the conditional one-site states and their empirical mean. For each fixed $k$, convergence to the product of $k$ independent copies of the nonlinear filter holds in expected trace norm uniformly over all times and a bounded Lipschitz policy class. Sections 3–5 give a finite-size bound and a policy transfer estimate. Stability is to the set of measurement eigenstates.

**Collective result.** In a separate experiment use only $A=K/\sqrt M$ and $H_M$. For arbitrary deterministic times $t_M\ge0$, conditional factorization for all fixed $k$ holds if and only if

$$
 c=0 \quad\text{or}\quad t_M/M\longrightarrow0.
$$

Here factorization is into powers of the conditional one-site state given the full shared record. We give the record-dependent approximation, identify the fixed-time limit, and prove a two-site obstruction for the other time scales. The result concerns conditional correlations, including classical ones. It is not an entanglement criterion.

## 2. An empirical-observable estimate

Let $S$ be a random normalized state on $m\ge k$ sites, permutation invariant for each realization. Assume $m\ge2$. Put $d=\|(\mathbb E S)^{(2)}-r^{\otimes 2}\|_1$. Then the expected error obeys (1) below.

For a Pauli string (identity allowed) telescope the expectation difference by replacing the last remaining observable $A$ with $a=\operatorname{tr}(rA)$. If $j-1$ factors are still to its left, symmetry allows averaging $A-aI$ over the remaining $m-j+1$ sites. Apply state Cauchy–Schwarz with the preceding string, of operator norm one, and Jensen. In the square of the empirical average, the diagonal terms contribute at most $4/(m-j+1)$. For each expected off-diagonal term expand the centered product. The error for $A\otimes A$ is at most $d$ and the two linear errors together are at most $2d$. Thus we have

$$
 \mathbb E\|S^{(k)}-r^{\otimes k}\|_1
 \le k4^k\sqrt{3d+4/(m-k+1)} . \tag{1}
$$

Indeed each of the $k$ terms obeys the displayed square-root bound and each normalized Pauli string $2^{-k}P$ has trace norm one. For a single remaining site the variance estimate just uses the diagonal term.

## 3. Local monitoring and the limiting filter

Let $s_i$ be the one-site reductions of the state conditioned on **all** local records, $\bar s=M^{-1}\sum_i s_i$. Add $\sum_i u_i n_i$ to $H_M$, where

$$
 u_i=F(t,s_i,\bar s),\qquad
 |F(t,a,b)-F(t,a',b')|\le L(\|a-a'\|_1+\|b-b'\|_1),
 \qquad |F|\le U .
$$

Use the same measurable policy on each site. Fix $L,U$ across the class. The limiting copy on the $i$-th innovation is

$$
 dR_i=-i[(2Jp+F(t,R_i,m_t))n,R_i]dt
       +\gamma\mathcal D_n(R_i)dt+\sqrt\gamma\,\mathcal H_n(R_i)dW_i,
 \qquad m_t=\mathbb E R_i,\quad R_i(0)=r . \tag{2}
$$

Its mean population stays $p$. For a prescribed mean path the standard QND posterior followed by a diagonal rotation solves the equation. The rotation angle solves an ordinary integral equation with Lipschitz right side. The mean path is obtained by Picard iteration on successive short intervals, since the rotation changes trace distance by at most twice the angle change. This gives uniqueness and existence and makes the copies independent. The same construction works at finite $M$ using the joint posterior for the commuting observables. In particular no feedback here changes the record probabilities.

For example, $F=-2Jp+\kappa\operatorname{Im}(s_{10})$ with $\kappa>0$ gives the limiting coherence phase the drift $-\kappa|s_{10}|\sin(\arg s_{10})$ away from the zero-coherence set. The measurement itself drives collapse. No assertion is made about selection of a prescribed eigenvalue.

### 3.1. Information obtained from the other records

At $t>0$, without the diagonal rotations, the unnormalized instrument is multiplication on both sides by

$$
 D(Y)=\bigotimes_i\exp(\sqrt\gamma\,n_iY_i-\gamma t n_i)
$$

against independent centered Gaussian reference measures of variance $t$. This follows by solving the scalar linear measurement equation, or by applying Itô's formula for each matrix element. The record path enters this posterior only through its endpoints. For diagonal events it is exactly the classical model of a bit string drawn from the initial diagonal followed by $Y_i(t)=2\sqrt\gamma X_i t+B_i(t)$ with independent Brownian noises. The diagonal rotations commute with the instrument and are applied afterwards even when their angles depend on the record history.

Fix $k$ tagged sites. Temporarily measure only the rest and trace the measured sites. This uses their diagonal likelihoods only. For a fixed time, each rest-site observation $Y_i/\sqrt t$ has one of two unit-variance normal densities centered at 0 and $2\sqrt{\gamma t}$. Their pointwise minimum has mass

$$
 \alpha(t)=2\Phi(-\sqrt{\gamma t})
$$

where $\Phi$ is the standard normal distribution function. Split this classical channel into a coin independent of the input with probability $\alpha(t)$ of a common, uninformative output, and the remaining channel which can be generated by revealing the bit and using the residual density. The coins are independent. The actual rest record is a garbling of this more informative experiment. This split is only used on traced sites.

Given the coin pattern, measuring the revealed bits leaves a random symmetric state on the $m=k+B$ unrevealed sites, where $B\sim{\rm Bin}(M-k,\alpha(t))$. Its average, at fixed pattern, is the initial reduction on those sites by trace preservation. Apply (1) and then average over patterns. If $m=1$ the single-site bound follows directly with the same right side. Garbling can only reduce the expected trace distance to the fixed reference by conditional Jensen. Finally, update the tagged sites by their own instrument. For two input states the expected output distance under the first law is at most twice the input distance, by adding and subtracting the unnormalized second output, integrating and using trace-norm contraction of the channel with its classical outcome included.

Consequently the unrotated conditional tagged state differs from the tensor product of the $k$ local posterior states starting at $r$, evaluated at the **actual** tagged records, by expected trace norm at most

$$
 b_k(T)=2k4^k\sqrt{3\delta+\frac{4}{(M-k+1)\alpha(T)}}\qquad(0\le t\le T).
 \tag{3}
$$

We used $\mathbb E(1+B)^{-1}=[1-(1-\alpha)^{M-k+1}]/[(M-k+1)\alpha]$. The bound at zero follows directly from (1). This is a fixed-time estimate uniform over a bounded time interval, with no independence assumption on the initial bits.

### 3.2. Coupling by innovations

Write $q_i=\operatorname{tr}(ns_i)$ and $Q_i=\operatorname{tr}(nR_i)$. Let $Z_i$ be the record generated by the limiting copy using the same innovation. Then

$$
 Y_i(t)-Z_i(t)=2\sqrt\gamma\int_0^t(q_i-Q_i)\,ds .
$$

The one-bit posterior computed from $r$ and an endpoint $y$ has population

$$
 f_t(y)=\frac{p\exp(2\sqrt\gamma\,y-2\gamma t)}
 {1-p+p\exp(2\sqrt\gamma\,y-2\gamma t)}.
$$

It has Lipschitz constant $\sqrt\gamma/2$, including the constant cases. Its normalized one-qubit matrix $G_t(y)$ has trace-norm Lipschitz constant at most $2\sqrt\gamma$ since its derivative is $\sqrt\gamma\{n-f_t(y)I,G_t(y)\}$. Diagonal phases leave populations unchanged. Thus by (3), $e(t)=\mathbb E|q_i-Q_i|$ satisfies

$$
 e(t)\le b_1(T)+\gamma\int_0^t e(s)\,ds\le b_1(T)e^{\gamma t}
$$

where the final bound follows from Gronwall. Replacing $Y_i$ with $Z_i$ in the product of tagged posterior matrices costs at most $4k b_1(T)(e^{\gamma T}-1)$ in expected trace norm.

## 4. The interaction and the policy

Conditionally decompose the unrotated tagged posterior according to the complementary bit string, with $\ell$ its number of ones. This is a convex mixture since the other sites are traced out. In that component, up to scalar phase, the interacting propagator on the tagged sites is

$$
 \exp[-iJt(2\ell K_k+K_k^2)/M],\qquad K_k=\sum_{i=1}^k n_i .
$$

Replacing it by the product rotation $\exp(-2iJtp K_k)$ costs at most

$$
 H_k(T)=2|J|T\left(2k\sqrt{1/M+3\delta}+3k^2/M\right).
$$

Indeed the trace distance caused by changing a unitary is at most twice its operator-norm change. Average the posterior weights back to the prior and use $\mathbb E|\ell/M-p|\le\mathbb E|K/M-p|+k/M$. Expanding the square gives $\mathbb E(K/M-p)^2\le1/M+3\delta$. This argument does not presume small correlations after conditioning.

Let $d_k(t)=\mathbb E\|s_{1\ldots k}(t)-\bigotimes_{i\le k}R_i(t)\|_1$, with $s_{1\ldots k}$ the full-record reduction. Put

$$
 B_k=b_k(T)+4k b_1(T)(e^{\gamma T}-1)+H_k(T),\qquad
 A_k=B_k+2kLT\sqrt{2/M}.
$$

For the empirical statistic, $\mathbb E\|\bar s-m_t\|_1\le d_1(t)+\sqrt{2/M}$ by exchangeability of the coupled law, independence of the limiting copies, and the Hilbert–Schmidt variance bound. Comparing the diagonal feedback rotations and using their integrated angle differences gives

$$
 d_k(t)\le A_k+4kL\int_0^t d_1(s)\,ds .
$$

Hence, for every $0\le t\le T$, one has

$$
 d_k(t)\le D_k(T):=A_k+k A_1(e^{4LT}-1). \tag{4}
$$

## 5. Uniform time and policy transfer

The growing finite-horizon constants in (4) alone are insufficient. For the finite system, let $X$ denote the latent initial bit string in the classical representation of the records. Conditioned on those records, the diagonal of the tagged state is exactly the posterior distribution of the tagged string. For each bit, concavity of $z\mapsto\sqrt{z(1-z)}$ and conditioning first on its own record yield

$$
 \mathbb E\sqrt{q_i(1-q_i)}
 \le \sqrt{p_M(1-p_M)}\,e^{-\gamma t/2}
 \le \tfrac12 e^{-\gamma t/2},
$$

where $p_M$ is its initial population. The first expression on the right is the single-bit Gaussian likelihood affinity times the prior factor. In particular the posterior variance is at most $e^{-\gamma t/2}/4$ in expectation. The same holds for a limiting copy. This proves exponential stability in mean toward the eigenstate set, uniformly in the policies. Each population is a bounded posterior martingale and converges almost surely to a bit.

For a tagged posterior with diagonal $(a_z)$, the probability, given the record, of a mismatch between two independent posterior draws is $1-\sum_z a_z^2\le 2\sum_{i\le k} q_i(1-q_i)$. The trace distance to the pure state $|z\rangle$ is bounded by $2\sqrt{1-a_z}$ (apply the pure-state formula to a decomposition and use concavity). Thus the expected distance to the pure tagged **latent string** is at most $\sqrt{2k}\,e^{-\gamma t/4}$. Apply the triangle inequality through the same string at two times $T\le t$. The expected change of the finite tagged state is at most $2\sqrt{2k}\,e^{-\gamma T/4}$. The limiting product satisfies the same bound using its own classical representation. These two estimates refer to separate marginal path laws, so they apply to the innovation coupling without identifying the two latent strings.

For all $M\ge\max(2,k)$ we obtain

$$
 \boxed{\ \sup_F\sup_{t\ge0} d_k(t)\le
 E_k:=\min\left\{2,\ \inf_{T>0}\left[D_k(T)+4\sqrt{2k}\,e^{-\gamma T/4}\right]\right\}. \ } \tag{5}
$$

First take $M\to\infty$ at fixed $T$ and then $T\to\infty$, so $E_k\to0$. This is a supremum of expected errors. The supremum stays outside the expectation.

For any time average with a deterministic probability measure, including a terminal cost, let the integrand be uniformly Lipschitz with constants $l_s,l_m,l_u$ in the tagged state, empirical mean and first control, respectively. Suppose all costs are integrable. The finite-system and limiting policy values differ uniformly by at most

$$
 B=l_s E_k+l_m(E_1+\sqrt{2/M})+l_u L(2E_1+\sqrt{2/M}).
$$

For a limiting policy within $\eta$ of the infimum, adding and subtracting the two limiting costs shows its finite-system regret within the same policy class is at most $\eta+2B$. This controls stabilized ensemble costs without asserting optimality among arbitrary quantum controllers.

## 6. One collective channel

Here remove the local channels and policy. Keep the interacting Hamiltonian and observe $K/\sqrt M$ with one shared record $Y$. Write $s(t)$ for the conditional state and $\tau=t/M$. In the computational basis the endpoint instrument multiplies a component of occupation $a$ by

$$
 D_a(Y)=\exp\big(aY/\sqrt M-a^2 t/M-iJ a^2t/M\big).
$$

The reference measure for $Y$ is centered normal of variance $t$, tilted by the trace of the unnormalized output. Equivalently, given a latent number $a$ sampled from the initial diagonal, $Y=2at/\sqrt M+B_t$. All formulas below concern conditioning on the full record through time $t$.

### 6.1. A record-dependent rotation

Rotate the conditional state by $V=\exp(iJYK/\sqrt M)$, a product unitary, and call it $S=VsV^*$. This is a change of frame for analysis. The mean of $S$ has a particularly simple expression. For a matrix element with numbers $a,b$, the Gaussian integral equals

$$
 e^{-(a^2+b^2)\tau-iJ(a^2-b^2)\tau}
 \,e^{(a+b+iJ(a-b))^2\tau/2}
 =e^{-(1+J^2)(a-b)^2\tau/2}. \tag{6}
$$

The normalizing trace cancels the physical tilt. On taking any reduction, the complementary numbers in bra and ket agree, so (6) uses just the tagged number difference. In particular

$$
 \|(\mathbb E S)^{(2)}-r^{\otimes2}\|_1
 \le d_\tau:=\delta+8(1+J^2)\tau
$$

by integrating the dephasing generator $\mathcal D_{K_2}$ whose trace-norm operator bound is $2\|K_2\|^2=8$. If $c=0$, one may instead set $d_\tau=\delta$ for every $\tau$ by fixing the diagonal reference and using trace-norm contraction. The conditional state is permutation invariant on every record. Therefore (1) implies

$$
 \mathbb E\|s^{(k)}-R_{M,t}^{\otimes k}\|_1
 \le k4^k\sqrt{3d_\tau+4/(M-k+1)},\qquad
 R_{M,t}=e^{-iJYn/\sqrt M}r e^{iJYn/\sqrt M}. \tag{7}
$$

By the one-site version and telescoping, the distance to $(s^{(1)})^{\otimes k}$ also vanishes whenever $c=0$ or $t/M\to0$.

At fixed time $Y/\sqrt M\to 2pt$ in mean absolute error bounded by $2t\sqrt{1/M+3\delta}+\sqrt{t/M}$. Hence the limiting one-site filter in this scaling solves

$$
 dR=-i[2J\operatorname{tr}(nR)n,R]dt,\qquad R(0)=r .
$$

The common innovation has no surviving one-site diffusion at fixed time. For growing sublinear times (7) uses the observed rotation. It does not require replacing that rotation by its deterministic fixed-time limit.

### 6.2. Obstruction at extensive time

Let $\Delta=\|s^{(2)}-s^{(1)}\otimes s^{(1)}\|_1$, $D=\mathbb E\Delta$ and $z=(s^{(1)})_{01}$. All are evaluated at the same deterministic time $t>0$. The operator $|1\rangle\langle0|\otimes |0\rangle\langle1|$ preserves total number. Its average expectation stays at its initial value by (6), since the frame also leaves it fixed. Its expectation in the conditional one-site product is $|z|^2$. Thus

$$
 c^2-\delta\le D+\mathbb E|z|^2 . \tag{8}
$$

Choose a transverse Pauli matrix $P$ on each record so that $|\operatorname{tr}(s^{(1)}[n,P])|=2|z|$. The commutator rotates the transverse direction through a right angle, so such a choice exists. For $A=M^{-1}\sum_i P_i$, symmetry and the trace-norm covariance bound give $\operatorname{Var}_s(A)\le M^{-1}+\Delta$. The variance form of Cauchy–Schwarz for the commutator implies

$$
 |z|^2\le \operatorname{Var}_s(K)\operatorname{Var}_s(A).
$$

The mean conditional variance of $K$ is at most $1/(4\tau)$, since even the simple estimator $\sqrt M\,Y/(2t)$ has that mean squared error under the classical record model. Using $|z|\le1/2$ and Cauchy–Schwarz in the record law yields

$$
 \boxed{\ c^2-\delta\le D+
       \frac{1}{4\sqrt{\tau}}\sqrt{D+1/M}.\ } \tag{9}
$$

If $c>0$, a subsequence with $t/M$ bounded below by a positive number cannot have $D\to0$. This proves necessity and the criterion in Section 1. For example, when $t/M\to\infty$ we have $\liminf D\ge c^2$.

This rules out approximation by *any* common-record one-site tensor power with vanishing expected two-site error in those regimes. Indeed, for a record-dependent state $Q$ the one-site discrepancy from $Q$ is bounded by the discrepancy from $Q^{\otimes2}$ by partial trace. Therefore $D\le3\mathbb E\|s^{(2)}-Q^{\otimes2}\|_1$.

## 7. Scope

The local and collective statements describe separate observation designs on the same interacting Hamiltonian. The local conclusion uses conservation of the measured bits and a positive fixed local measurement rate. The collective conclusion uses efficient observation of a single conserved number with the stated normalization. Neither argument extends here to arbitrary noncommuting interactions, detection losses, or simultaneous local and collective sensors.
