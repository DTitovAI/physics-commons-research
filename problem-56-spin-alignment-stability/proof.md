# Stability and reduction across a qubit cut for entropy spin alignment

Let $N=[n]$, $p_I\ge0$, $\sum_Ip_I=1$, and $Q=\operatorname{diag}(q,r)$, $r=1-q$, $1/2\le q\le1$. Put
$$
 R=\sum_{I\subseteq N}p_I\,\rho_I\otimes Q^{\otimes I^c},\qquad
 P_I=|0_I\rangle\langle0_I| .
$$
Tensor factors are placed in site order. Each $\rho_I$ is an independently chosen density matrix, with no marginal consistency condition. A star denotes replacement of every $\rho_I$ by $P_I$. We use $S(A)=-\operatorname{Tr}A\log A$ also for positive operators of trace at most one, with natural logarithms and $0\log0=0$.

The three-qubit value $S(R)\ge S(R_*)$ is prior work. The benchmark records a complete comparator-accepted Lean proof using shifted determinants and a second successful run. We use the value as an input where stated. The results below quantify deviations of the *input tuple* and give two extensions to longer spin systems. [Benchmark result and verification status](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-entropy-spin-alignment) · [Alhejji and Knill, Eq. III.1](https://arxiv.org/abs/2307.06894) · [Leditzky et al., platypus channels](https://arxiv.org/abs/2202.08380)

## 1. An entropy deficit controls the input states

Write $t=p_N$, $\sigma=\rho_N$, $B=R-t\sigma$, $L=\lambda_{\max}(B)$, and
$$
 L_*=\lambda_{\max}(B_*)=\sum_{I\subsetneq N}p_I q^{n-|I|},\qquad
 D=L_*-\operatorname{Tr}(B\sigma).
$$
Every summand of $B$ has operator norm at most its contribution to $L_*$, hence $D\ge0$. In **every dimension $2^n$** there is the unconditional transfer inequality
$$
 S(R)-S(R_*)\ \ge\ S(B)-S(B_*)+tD+\tfrac12t^2(1-\operatorname{Tr}\sigma^2). \tag{1}
$$

**Proof.** For a unit top eigenvector $v$ of $B$, $Y=B+t|v\rangle\langle v|$ majorizes $X=B+t\sigma$. Indeed each sum of the top $k\ge1$ eigenvalues of $X$ is at most the corresponding sum for $B$ plus $t$, which is the sum for $Y$. Their traces agree. The scalar function $-x\log x+x^2/2$ is concave on $[0,1]$, giving
$$
 S(X)-S(Y)\ge(\operatorname{Tr}Y^2-\operatorname{Tr}X^2)/2
 =t(L-\operatorname{Tr}B\sigma)+t^2(1-\operatorname{Tr}\sigma^2)/2 .
$$
For $h(x)=-x\log x$, let $f_t(x)=h(x+t)-h(x)$. Then $S(Y)=S(B)+f_t(L)$ and $S(R_*)=S(B_*)+f_t(L_*)$. On $0<x\le L_*$ one has $-f_t'(x)=\log(1+t/x)\ge t/(x+t)\ge t$ since $L_*+t\le1$. Integration, with continuity at zero, proves (1). In particular the fully free term can be restored at arbitrary weight after proving alignment for the normalized proper-subset mixture. The cases $t=0,1$ in (1) also follow directly. $\square$

For each active subset put $e_I=1-\langle0_I|\rho_I|0_I\rangle$, $e_\varnothing=0$, and $\eta=\sum_I p_Ie_I$. For $n\ge2$, $q>1/2$ and $0<t<1$, define
$$
 m=\sum_{\varnothing\ne I\subsetneq N}p_I,\qquad
 c=(1-r/q)\min_{j\in N}\sum_{I:j\notin I}p_I q^{n-|I|}.
$$
The coverage condition $c>0$ means every spin is fixed to $Q$ in at least one positive-weight term. If the proper-subset mixture obeys the entropy conjecture, then
$$
 S(R)-S(R_*)\ \ge\
 \frac{t\,\eta}{2/q^{\,n-1}+(2m+t)/c}. \tag{2}
$$
Thus every active state in an exact minimizer is aligned. Equation (2) holds for arbitrary independent three-qubit inputs under the stated coverage and full-weight conditions, by the benchmark's existing three-qubit minimum. For $q=2/3$, $n=3$, and all eight weights $1/8$, $m=3/4,\ c=25/216$, and the coefficient is exactly $25/3708$. We do not claim the best coefficient.

**Proof.** For proper $I$ set $w_I=p_I q^{n-|I|}$, $M_I=\rho_I\otimes (Q/q)^{\otimes I^c}$, and $b_I=1-\operatorname{Tr}(M_I\sigma)$. These are effects and $D=\sum_{I\subsetneq N}w_I b_I$. In operator order $I-M_I$ dominates the diagonal operator with value $1-(r/q)^{|x\cap I^c|}$ on bit string $x$, using $\rho_I\le I$. For each nonzero $x$ choose any $j$ in its support. Summing these lower bounds over subsets that omit $j$ proves
$$
 D\ge c\,e_N,\qquad
 D\ge q^{n-1}\sum_{\varnothing\ne I\subsetneq N}p_I b_I .
$$
To compare $b_I$ to $e_I$, choose a purification $v$ of $\sigma$ and a purification $u$ of $P_N$ with overlap $\sqrt{1-e_N}$. Such a product purification is obtained by normalizing the ancilla component of $v$ at $0_N$, with arbitrary choice if that component vanishes. Decompose $u=\sqrt{1-e_N}\,v+\sqrt{e_N}\,v_\perp$ when $0<e_N<1$ and apply the contraction $\sqrt{I-M_I}\otimes I$. The triangle inequality gives $\sqrt{e_I}\le\sqrt{b_I}+\sqrt{e_N}$, including the two endpoints by direct substitution. Hence $\eta\le2\sum_{\varnothing\ne I\subsetneq N}p_I b_I+(2m+t)e_N$. Combining this with (1) gives (2). Normalizing $B$ and $B_*$ preserves the sign of the entropy difference because they have equal trace. $\square$

## 2. Removing sites outside an entangled core

For any $n>3$, fix a common set $K$ of at most three spin sites. Suppose that for each **proper** active $I$ and each $j\in I\setminus K$, the partial transpose of $\rho_I$ at site $j$ is positive semidefinite. Then $S(R)\ge S(R_*)$ for all weights and all choices of the remaining states, including an arbitrary fully free state $\rho_N$. Equation (2) applies as well under its extra hypotheses. This includes overlapping, noncommuting preparations and imposes no mutual compatibility. With a core of size at most two, the published two-letter result suffices. [Alhejji, two-letter result](https://arxiv.org/abs/2410.18254)

**A determinant inequality.** Suppose $A=I_2\otimes H+Y$ with $H,Y\ge0$, $Z=\operatorname{Tr}_1Y$, and $Y\le I_2\otimes Z$. Define $A'=I_2\otimes H+P_1\otimes Z$, where $P_1=|0\rangle\langle0|$ on the first spin. For $u>0$ write $T=(uI+H)^{-1/2}$ and $V=(I\otimes T)Y(I\otimes T)$. Then $V\le I\otimes Z'$ with $Z'=TZT=\operatorname{Tr}_1V$. For $0\le s\le1$ inverse order and positivity give
$$
 \operatorname{Tr}V(I+sV)^{-1}\ge
 \operatorname{Tr}V[I\otimes(I+sZ')^{-1}]
 =\operatorname{Tr}Z'(I+sZ')^{-1}.
$$
Integrating over $s$, then multiplying back the determinant of $I_2\otimes(uI+H)$, gives $\log\det(uI+A)\ge\log\det(uI+A')$ at every positive shift. The equal traces imply
$$
 S(A)-S(A')=\int_0^\infty [\log\det(uI+A)-\log\det(uI+A')]\,du\ge0.
$$
This identity follows by integrating $\log(u+x)$ for each eigenvalue. Equal dimension and trace cancel the upper boundary terms, and zero eigenvalues are integrable at the origin.

**Application.** First set the fully free term aside by (1). At a site $j\notin K$, collect all terms with the fixed $Q$ at $j$ as $Q\otimes B_j$, and let $F_j$ be the sum of all terms free at $j$. Take $H=r B_j$ and $Y=(q-r)P_1\otimes B_j+F_j$. Each contributing term has positive partial transpose at $j$. For a qubit, $(\sigma_y\otimes I)Y^{T_j}(\sigma_y\otimes I)=I_2\otimes\operatorname{Tr}_jY-Y$, as seen on the four matrix units. This is the qubit reduction criterion. The determinant inequality replaces the state by two diagonal blocks
$$
 qB_j+\operatorname{Tr}_j F_j,\qquad rB_j .
$$
Each is a nonnegative mixture of the same spin-alignment form on the remaining sites. Weights of coincident subsets add, and arbitrary positive traces can be normalized. Tracing out $j$ and positive mixing preserve partial-transpose positivity at the other required sites. Repeat on each block until at most three sites remain. The aligned inputs undergo these replacements with equality, and each block has fixed trace independent of the chosen inputs. Applying the core minimum in every nonzero block proves the claim. The same argument works whenever the *aggregate* $Y$ passes the displayed reduction test on each encountered block. [Horodecki and Horodecki, reduction criterion](https://arxiv.org/abs/quant-ph/9708015)

The cut test has a concrete limit. At $n=4,\ Q=I/2$, put weight $1/6$ on each of the six pairs and choose a singlet on each pair. At site 0 one obtains $Y^{T_0}=[(3/2)I-\sum_{j=1}^3P^+_{0j}]/24$, where $P^+_{0j}$ projects onto the normalized two-qubit vector $(|00\rangle+|11\rangle)/\sqrt2$ and acts as the identity elsewhere. The vector $3|0000\rangle+|1001\rangle+|1010\rangle+|1100\rangle$ has eigenvalue $-1/48$. By permutation symmetry the test fails at every starting site. The negative eigenvalue concerns the cut test. For the separate obstruction to unrestricted spectral majorization see [Song and Chen](https://arxiv.org/abs/2603.25410).

## 3. A weight region allowing arbitrary entanglement at every site

There is also a global certificate that does not use the previous three-spin minimum or a partial-transpose hypothesis. Assume $1/2<q<1$ and $p_\varnothing>0$. Put
$$
 a_k=q^{-k}\max_{1\le l\le k}\frac{1+(q/r)^l}{l},\qquad
 M=\sum_{\varnothing\ne I\subsetneq N}p_I\sum_{z\subseteq I}|z|\,(\rho_I)_{zz}.
$$
Here a bit string is identified with its set of ones. For the proper-subset mixture,
$$
 S(B)-S(B_*)\ge
 \left[\log(q/r)-\frac{\sum_{\varnothing\ne I\subsetneq N}p_I a_{|I|}}
 {2p_\varnothing}\right]M. \tag{3}
$$
If the bracket is nonnegative, the aligned state minimizes entropy for all independent input matrices, by (1). The full weight $p_N$ is unconstrained apart from normalization.

**Proof.** Let $T=Q^{\otimes n}$, $\Delta=B-B_*$, and $g(X)=\operatorname{Tr}X\log X$. The segment from $B_*$ to $B$ stays above $p_\varnothing T>0$. In an eigenbasis of $X$, the Hessian $D^2g_X(H,H)$ for Hermitian $H$ equals the sum of $|H_{ab}|^2$ times the divided difference of $\log$ at the eigenvalues $x_a,x_b$, with diagonal value $1/x_a$. This follows from differentiating $\log X=\int_0^\infty[(1+s)^{-1}I-(X+sI)^{-1}]\,ds$. The scalar divided difference is bounded by $(1/x_a+1/x_b)/2$ by convexity of the reciprocal. Thus along the segment the Hessian is at most $\operatorname{Tr}(X^{-1}H^2)\le p_\varnothing^{-1}\operatorname{Tr}(T^{-1}H^2)$. Integration of the Taylor remainder gives
$$
 S(B)-S(B_*)\ge-\operatorname{Tr}\Delta\log B_*-\operatorname{Tr}(T^{-1}\Delta^2)/(2p_\varnothing).
$$
The trace of $\Delta$ vanishes. For the diagonal entry $\lambda_x=(B_*)_{xx}$ and $x\cap z=\varnothing$, $\lambda_x\ge(q/r)^{|z|}\lambda_{x\cup z}$. Every aligned summand contributing at $x\cup z$ is free only outside $x\cup z$, so contributes $(q/r)^{|z|}$ times as much at $x$. Other summands at $x$ are nonnegative. For each term $I$, average the resulting log ratio over $x\subseteq I^c$ in its product reference state and $z\subseteq I$ in the diagonal of $\rho_I$. This proves $-\operatorname{Tr}\Delta\log B_*\ge\log(q/r)M$.

In the norm $\|H T^{-1/2}\|_{\rm HS}$, a single unweighted increment $H=(\rho_I-P_I)\otimes Q^{\otimes I^c}$ has squared norm $\operatorname{Tr}[(Q^{\otimes I})^{-1}(\rho_I-P_I)^2]$. The spectator factors have trace one. Write $k=|I|$. From $\rho_I^2\le\rho_I$, the $00$ diagonal entry of $(\rho_I-P_I)^2$ is at most $1-(\rho_I)_{00}$, and every other diagonal is at most $(\rho_I)_{zz}$. The squared norm is therefore bounded by
$$
 q^{-k}\sum_{z\ne0}(\rho_I)_{zz}[1+(q/r)^{|z|}]
 \le a_k\sum_z |z|(\rho_I)_{zz}.
$$
The triangle and weighted Cauchy–Schwarz inequalities give $\operatorname{Tr}(T^{-1}\Delta^2)\le(\sum p_I a_{|I|})M$. This proves (3). $\square$

For **four spins**, $q=2/3$, and equal weights $(1-p_\varnothing)/15$ on all nonempty subsets, (3) suffices whenever
$$
 p_\varnothing\ge\frac{33}{33+10\log 2}.
$$
Indeed $a_1=9/2,\ a_2=27/4,\ a_3=81/8$, and $4a_1+6a_2+4a_3=99$. At $p_\varnothing=5/6$ the bracket in (3) is exactly $\log2-33/50>0$. The $\rho_I$ can all be chosen independently and can be entangled. The strict inequality persists for nearby weights and $q$. This proof gives no global answer over the entire four-spin parameter space.
