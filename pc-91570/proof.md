# One-hole marginals and cancellation in photon symmetry tests

## Result and scope

For [PC-91570](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91570) let $\delta$ be the worst false acceptance probability of a one-sided test, with the input chosen before the private random draw. I prove

$$
                    \liminf_{N\to\infty}N^2\beta_N\ \ge\ 3 .             \tag{1}
$$

This holds with no restriction on the unitaries and along arbitrary integers. There is also a stronger obstruction for networks in which many products of two rows have low overlap with all other row products. More precisely, for $e=(r,t)$ with $r\ne t$ put
$$
 v_{e,i}=\operatorname{phase}(U_{ri}U_{ti}),\qquad
 \mu_e=\max_{(u,v)\notin\{(r,t),(t,r)\}}
           \left|\sum_i v_{e,i}\overline{U_{ui}U_{vi}}\right| ,
$$
where $\operatorname{phase}(0)=1$, and otherwise the phase is the number divided by its modulus. Include repeated rows in the maximum. Always $\mu_e\le1$.

**Second assertion.** Suppose for some fixed $\xi>0$ a random network and an independent uniform ordered pair of distinct rows satisfy
$\Pr(\mu_e\le h_N)\ge\xi$, where $0<h_N\le1$. Then
$$
 \delta=\Omega_\xi\!\left(N^{-2}\min\{\sqrt N,1/h_N\}\right).          \tag{2}
$$
In particular a fixed fraction at $O(N^{-1/2})$ overlap forces a lower bound of order $N^{-3/2}$. Equivalently, if $N^2\delta$ stays bounded, the overlap cannot tend to zero on a positive fraction of pairs. This is a structural restriction, not a claim about typical Haar tests.

[Zhang and Cui, §§1–3](https://raw.githubusercontent.com/DelicateNorman/one-sided-photon-symmetry/de01a73a243ed8b0b9c080d7245b10c290588418/proof.md) obtained $1/2$ in place of 3 and gave the flat support identity. [Soga's lower-bound note](https://raw.githubusercontent.com/gawakkyu0603-bit/physics/6c5f401cd1555044dfc636b1b87ea5fb84ae2beb/OpenRSI-Physics/physics-commons-pc91570/lower.md) derives an inverse-$N$ obstruction from large matchings and gives an arithmetic sufficient condition. I use their tag traces and two-hole identity. The new step controls the input marginal for each two-hole outcome in mean square, so that even completions not belonging to a matching have nearly their flat cost outside a small list of pairs. Zero input diagonal then forces cancellation. The question whether a universal inverse-$N$ lower bound holds for primes remains open.

## 1. The two traces

Write $m=N(N-1)$. For fixed $U$ denote the normalized output Fock amplitudes from the all-equal input by $c_s$, and those with inputs $i$ or $i,j$ omitted by $c_i(a)$ and $c_{ij}(b)$, respectively. Occupations $s,a,b$ have sizes $N,N-1,N-2$. Terms with invalid occupations vanish. A symmetric input gives the same spatial statistics as the all-equal input, by factoring the symmetrization in first quantization. One-sidedness forces acceptance on the support of $c_s$ almost surely. Work with this minimal acceptance set.

In one word space a single input carries a different internal label. In another space two inputs carry two distinct different labels. Both have a single symmetric line. Let $T_1,T_2$ be traces of minimal acceptance on the complements of these lines. By taking a **fixed** orthonormal basis in each complement,
$$
  {\bf E}_U T_1\le(N-1)\delta,\qquad {\bf E}_U T_2\le(m-1)\delta .    \tag{3}
$$
Here and below the traces are nonnegative. Put $p_{ri}=|U_{ri}|^2$, $u_i=1/N$, $s_r^2=N\sum_i(p_{ri}-u_i)^2$ (the letter $s_r$ from here on denotes row deviation unless part of an occupation). With $y_r(a)=\sum_i U_{ri}c_i(a)=\sqrt{a_r+1}\,c_{a+e_r}$ and $W_a=\sum_i|c_i(a)|^2$, the tag identity is
$$
 T_1=\sum_a\sum_{r:y_r(a)\ne0}\sum_i|U_{ri}c_i(a)-y_r(a)/N|^2 ,
 \qquad A:=\sum_r s_r^2\le NT_1 .                                     \tag{4}
$$
Indeed, sum over resolved tag exits and subtract the projection of the amplitude vector onto constants. For fixed $r$, the columns $U_{ri}c_i(\cdot)$ are orthogonal with squared norms $p_{ri}$ by unitarity, so their sum has norm one. Taking the inner product of each deviation with this sum gives $p_{ri}-1/N$. This proves the inequality.

Set $R_b(i,j)=c_{ij}(b)$ off the diagonal and zero on it, $B_b=U R_b U^{\mathsf T}$, $Z_b=\|B_b\|_F^2=\|R_b\|_F^2$. Two annihilations give
$$
 B_b(r,t)=\sqrt{(b_r+1)(b_t+1+\mathbf1_{r=t})}\ c_{b+e_r+e_t}.
$$
Use probabilities $Z_b/m$ over $b$ and write $x_e=|B_b(e)|/\sqrt{Z_b}$ for **ordered** pairs, including the diagonal. Ignore zero-weight outcomes throughout. Given $b$, let $P_b(i,j)=|R_b(i,j)|^2/Z_b$, with equal marginals $h_b$. The two-tag formula is
$$
 1+T_2=\frac m{N^2}{\bf E}_b\sum_{e:x_e>0} q_e,\qquad
 q_{rt}=\sum_{ij} P_b(i,j)\,(Np_{ri})(Np_{tj}).                        \tag{5}
$$
The two distinct tags give no extra factor even for a common exit. We also have
$$
 {\bf E}_b x_{rt}^2=
 \begin{cases}
 (1-2\sum_i p_{ri}p_{ti})/m,& r\ne t,\\
 2(1-\sum_i p_{ri}^2)/m,&r=t .
 \end{cases}                                                           \tag{6}
$$
Indeed the omitted-pair states are orthonormal for unordered input pairs. Thus the squared norm before division by $m$ is $\sum_{i<j}|U_{ri}U_{tj}+U_{rj}U_{ti}|^2$, giving (6) by row orthogonality. In particular every entry has mean squared normalized amplitude at most $2/m$.

## 2. From one tag to an input marginal

Define $h^a_i=|c_i(a)|^2/W_a$. The pointwise identity
$$
 W_a(h^a_i-u_i)=
 \sum_{r:y_r(a)\ne0}\overline{y_r(a)}(U_{ri}c_i(a)-y_r(a)/N)
$$
follows from $U^*y=c(a)$, with $\|y\|^2=W_a$. Cauchy–Schwarz and (4) give $\sum_a W_a\|h^a-u\|_2^2\le T_1$. But
$$
 (R_bU^{\mathsf T})_{ir}=\sqrt{b_r+1}\ c_i(b+e_r)
$$
by annihilation in the missing-$i$ input state. Hence $Z_b h_b=\sum_r(b_r+1)W_{b+e_r}h^{b+e_r}$. Jensen's inequality and $\sum_r a_r=N-1$ yield
$$
 \theta_b=\sqrt N\|h_b-u\|_2,\qquad
 {\bf E}_b\theta_b^2\le \frac{N(N-1)}{m}T_1=T_1.                       \tag{7}
$$
This estimate uses the full coupling between the one- and two-tag experiments.

## 3. Cost of a completion

Without any positive lower bound on a matrix entry,
$$
 q_{rt}\ge 1-s_rs_t-2(1+s_r+s_t)\theta_b .                            \tag{8}
$$
Suppress $b$, put $\lambda_i=\min(1,u_i/h_i)$ with value one if $h_i=0$, and trim to $P'_{ij}=\lambda_i P_{ij}\lambda_j$. Both marginals are $u-d$ with
$$
 d_i=(u_i-h_i)_++\sum_j\lambda_i P_{ij}(1-\lambda_j).
$$
The second term has squared norm weighted by $1/u_i$ at most $\sum_j h_j(1-\lambda_j)^2\le\theta_b^2$ by Cauchy–Schwarz and $\lambda_i h_i\le u_i$. Thus $\sqrt N\|d\|_2\le2\theta_b$. Since the factors in $q$ are nonnegative, keep just $P'$. Expand them as $1+(Np-1)$. The constant term loses at most $2\theta_b$, each linear term loses at most $2s_r\theta_b$ or $2s_t\theta_b$, and the mixed term is at least $-s_rs_t$ by the marginal domination and Cauchy–Schwarz.

## 4. Cancellation forces extra completions

Fix $0<\epsilon<1/4$. Call a pair bad if $s_rs_t>\epsilon$. Their number is at most $A^2/\epsilon^2$. For each $b$ write
$$
 k=\#\{e:x_e>0,\ e\text{ not bad}\},\qquad L_b=\sum_{e\text{ bad}}x_e .
$$
Equation (6) gives
$$
 \mathbf E_b L_b\le\sqrt{2/m}\,A^2/\epsilon^2 .                       \tag{9}
$$
Each of the $k$ pairs costs at least $1-\epsilon-2(1+2\sqrt A)\theta_b$ in (5).

Call an ordered pair regular if $r\ne t$ and $s_r,s_t\le\epsilon$. For such a pair,
$$
 \gamma_e=\sum_i |U_{ri}U_{ti}|\ge\sum_i\min(p_{ri},p_{ti})
 \ge 1-\epsilon,
$$
since $\|p_r-u\|_1\le s_r$. Multiply the zero diagonal of $U^*B_b\bar U=R_b$ by the phases $v_{e,i}$ and sum in $i$. Symmetry of $B_b$ makes the two orientations add with coefficient $\gamma_e$. The other coefficients have modulus at most $\mu_e$. Thus for a regular pair with $\mu_e\le h$, $0<h\le1$,
$$
 2(\gamma_e+h)x_e\le h\sum_f x_f\le h(\sqrt k+L_b).
$$
For any set $\mathcal E$ of these pairs, at most $k$ terms are nonzero. Squaring and summing yields
$$
 2(1+(1-\epsilon)/h)\left(\sum_{e\in\mathcal E} x_e^2\right)^{1/2}
                   \le k+\sqrt{k} L_b .                               \tag{10}
$$

## 5. Limits and mixtures

For (1) consider sequences with $N^2\delta$ bounded, taking tests within $N^{-3}$ of the infimum along any finite lower-limit subsequence. Draw $U$ and then $b$ as above. We have $A=O_{\rm p}(1)$ by (3)–(4) and $\theta_b=O_{\rm p}(N^{-1/2})$ by (7), where $O_{\rm p}$ denotes boundedness in probability after dividing by the stated scale. Consequently $(1+2\sqrt A)\theta_b\to0$ and $L_b\to0$ in probability, the latter by first restricting $A$ to a fixed bounded set in (9). At most $A/\epsilon^2$ rows have $s_r>\epsilon$. By (6) all pairs involving them or the diagonal have total expected squared mass at most $2(2N\mathbf E A/\epsilon^2+N)/m=o(1)$. Thus $\sum_{e\ {\rm regular}}x_e^2\to1$ in probability.

Use $h=1$ in (10). Since $4-2\epsilon>3$, the probability that $k\le3$ tends to zero. With probability tending to one at least four ordered completions each cost at least $1-2\epsilon$. Nonnegativity in (5) gives $\liminf(1+\mathbf E T_2)\ge4(1-2\epsilon)$. Letting $\epsilon$ decrease to zero and applying (3) proves (1).

For (2), suppose to the contrary that $K=N^2\delta=o(\min\{\sqrt N,1/h_N\})$ along a subsequence with the stipulated fraction. Now $\mathbf E A\le K$ and $\mathbf E\theta_b^2\le K/N$. Thus $(1+2\sqrt A)\theta_b=o_{\rm p}(1)$ and $A^2/N=o_{\rm p}(1)$. Conditional Markov in (9) still gives $L_b=o_{\rm p}(1)$ by bounding the conditional probability by the minimum of one and the Markov bound. Take $\mathcal E$ to be the regular pairs passing the overlap test. The expected fraction lost to irregular rows is $O(K/(N\epsilon^2))=o(1)$. Also $\sum_{r\ne t}\sum_i p_{ri}p_{ti}\le N$ by column sums. Thus by (6),
$$
 \mathbf E_{U,b}\sum_{e\in\mathcal E}x_e^2\ge\xi-o(1).
$$
The variable is bounded by one. With probability bounded below it exceeds $\xi/2$, $L_b\le1$, and all nonbad pair costs are at least $1/2$. On this event $k\ge1$ and (10) gives $k\ge(1-\epsilon)\sqrt{\xi/2}/h_N$. Then (5) forces $1+\mathbf E T_2\ge c_\xi/h_N$. By (1) our assumption $K=o(1/h_N)$ entails $h_N\to0$, contradicting (3). The sequential contradiction yields the uniform order claim.

## 6. Limitation

For Fourier rows a different ordered pair with the same sum modulo $N$ has unit phase overlap when $N\ge3$ (a repeated row is allowed). Thus (2) alone cannot handle the structured end of the problem. More fundamentally, take disjoint unordered pairs with equal sum, for example $\{0,3\}$ and $\{1,2\}$ for $N\ge5$. Put $+1$ on both orientations of the first and $-1$ on both of the second in a matrix $B$, and zero elsewhere. For Fourier $U$, $U^*B\bar U$ has zero diagonal and a uniform normalized squared row marginal, since $BB^*$ is diagonal. There are exactly four ordered completions. This algebraic example does **not** assert that $B$ occurs in an experiment. It shows why a further proof needs more than marginal uniformity and diagonal cancellation at an isolated outcome. The target in the question is a factor of order $N$ above (1).

