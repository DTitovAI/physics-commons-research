# A single sparsely connected input prevents concentration of the packing fraction

**Revised scope.** Partial result for independent zero-or-one entries with probability $\mu/M$. In the dense source regime both the limiting law and the question of when $S^*/M$ exceeds one half remain open. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10611#issuecomment-8133522686).

Denis Titov, assisted by OpenAI Codex.

[Physics Commons PC-1179](https://openrsi.foundation/openrsi-physics/commons/p/PC-001179/) asks about a limit in probability and its comparison with one half. The number of rows that can use the unique external input has a nondegenerate limiting law. We show that the absence of any such row forces extinction, whereas one or more such rows force a positive fraction of survivors with high probability.

## 1. Statements and probability convention

Take the model of the card, with even $M$, $S/M\to a\in(0,\infty)$, independent entries $C_{ij}$ of law Bernoulli $(\mu/M)$ for fixed $\mu>0$, and independent positive continuous maintenance marks $m_i$ with the stated bounded law. We take the marks independent of the matrix. Only sizes large enough that $\mu/M\le 1$ matter. For bounded support the main separation below only needs a common upper bound on the marks. We also give the proof if boundedness refers to the density and the independent marks have unbounded support. All parameters are fixed as $M$ increases. Put $\eta=1-\ell$ with $0<\ell<1$. Dilution $\omega$ and supply coefficient $\kappa$ are positive.

Index the supplied column by $0$ in group 1. Write $K=\sum_i C_{i0}$ and $p_0=\exp(-a\mu)$. Use the original ensemble, with no resampling of an empty column. For each finite system take the long-time limit first. To avoid assumptions about relaxation, also define

$$
X_M=M^{-1}\#\{i:\liminf_{t\to\infty}N_i(t)>0\}.
$$

On every trajectory converging to a steady state, $X_M=S^*/M$ with the definition on the card. All initial coordinates may be arbitrary strictly positive finite numbers.

**Theorem 1.** There is a fixed $c>0$, independent of the exchange fraction $r$, such that for $0\le r\le1$,

$$
\Pr\{K=0\}\to p_0,\qquad
K=0\ \Longrightarrow\ X_M=0,\qquad
\Pr\{K>0,\ X_M<c\}\to0.
\tag{1}
$$

In particular $\Pr(X_M=0)\to p_0$ and $\Pr(X_M\ge c)\to 1-p_0$. The same high-probability events work for all exchange fractions. Every weak subsequential limit of the laws has mass exactly $p_0$ at zero and remaining mass in $[c,a]$.

Thus **there is no deterministic limit in probability for any of the parameters in the question**, and hence no parameter range with such a limit above one half. The conclusion for $S^*/M$ holds in every regime of relaxation as stated, even if relaxation holds only with probability tending to one. One can fill in the exceptional samples arbitrarily or condition on relaxation of probability tending to one. Both operations change event probabilities by $o(1)$. No classification of relaxation regimes is needed. Selecting only realizations that give the input at least one user changes the question.

Section 2 also gives a diagnostic if one instead selects relaxing realizations from a regime with failures. Write $D_M$ for relaxation to a stable equilibrium. It contains $\{K=0\}$, hence its probability is bounded away from zero for large sizes. By (1), conditional on $D_M$ a deterministic limit is possible only if $\Pr(D_M\cap\{K>0\})\to0$, in which case the limit is zero. Classifying relaxation probabilities outside the assumed regime is separate.

A limit in probability to a *random* variable depends on how different sizes are coupled. With independent redraws there is none, since two large sizes differ by at least $c$ with probability at least $2p_0(1-p_0)-o(1)$. The same failure of the Cauchy criterion holds with a nested array of independent uniform variables thresholded at $\mu/M$. Indeed the event of an empty first column at size $M$ and a hit among the new rows at $2M$ has limiting probability $p_0(1-e^{-a\mu/2})>0$. Equation (1) applies to the second marginal on this event up to error $o(1)$. No coupling-independent assertion about random limits is intended.

**Theorem 2.** An exchange effect survives at the level of probabilities. Take the dimensionless parameters

$$
a=200,\quad \mu=1/100,\quad \omega=\kappa=1,\quad
\ell=1/2,\quad 1/16\le m_i\le 1/8
$$

with independent continuous marks. Then

$$
\lim_{M\to\infty}\Pr(X_M>1/2)=
\begin{cases}
0 & 0\le r<1/32,\\
1-e^{-2} & 1/4<r\le 1/2.
\end{cases}
\tag{2}
$$

The second value is the largest possible at this $a\mu$ by (1). These are two sufficient ranges for a separate probability question. We do not locate a transition in between. Theorem 1 covers the entire interval for the limit asked on the card.

## 2. Dynamics and the empty input

Let $U_j=R_j\sum_i C_{ij}N_i$, let $U_g^{\rm sum}$ denote the sum of $U_j$ in group $g$, and write $U=U_1^{\rm sum}+U_2^{\rm sum}$. Each column in group $g$ receives a recycled input

$$
J_g=\frac{2\ell}{M}\left((1-r)U_g^{\rm sum}+r U_{3-g}^{\rm sum}\right).
$$

With $g(j)$ denoting the group of $j$, the equations are

$$
(\log N_i)'=\eta\sum_j C_{ij}R_j-m_i,\qquad
R_j'=M\kappa\,{\bf1}_{j=0}+J_{g(j)}-\omega R_j-U_j.
\tag{3}
$$

Positivity follows from the multiplicative row equations and scalar variation of constants for the columns. With $V=\sum_j R_j$, summation gives

$$
V'=M\kappa-\omega V-\eta U,\qquad
(V+\sum_i N_i)'=M\kappa-\omega V-\sum_i m_i N_i .
\tag{4}
$$

For each finite system the minimum of $\omega$ and the marks is positive. Hence solutions are bounded and global. We need no lower bound on that minimum uniform in size.

When $K=0$, subtract the equation for $R_0$ from the second identity in (4). Since $U_0=0$, the derivative of $V-R_0+\sum_i N_i$ equals

$$
-\omega(V-R_0)-\sum_i m_iN_i-J_1 .
$$

Consequently all rows and unsupplied columns tend exponentially to zero, and $R_0\to M\kappa/\omega$. This equilibrium is stable: the same estimate controls all other coordinates, and the remaining coordinate is a damped scalar equation with forcing $J_1$ tending to zero. The input count is binomial with $\Pr(K=0)=(1-\mu/M)^S$.

## 3. How an occupied input forces survival

Here is the short argument for a steady limit. At such a limit the growth rate in (3) is nonpositive for every row, since a positive limiting rate forces unbounded growth from positive initial data. It is zero for a surviving row. If $K>0$ and the marks of users of column zero are at most $B_M=M^{1/3}$, then

$$
R_0\le B_M/\eta,\qquad U_0\ge M\kappa-\omega B_M/\eta.
\tag{5}
$$

The event that any such mark exceeds $B_M$ has probability $o(1)$. This is immediate for bounded support, and otherwise follows by the union bound $S(\mu/M)\Pr(m_i>B_M)$. The order $M$ input must therefore be processed even if just one row uses it.

Put $h_1=2\ell(1-r)$ and $h_2=2\ell r$. Then $J_g\ge h_g U_0/M$. Suppose a row uses exactly $k$ columns, all unsupplied and in group $g$, and no other row uses any of them. Call this a private star. If its mark is at most $b$ and

$$
\eta k h_g\kappa>\omega b,
\tag{6}
$$

it must survive for sufficiently large $M$. Indeed its extinction would make its $k$ resources all equal to $J_g/\omega$, contradicting the growth inequality by (5). On survival its abundance is exactly $\eta k J_g/m_i-\omega$. In the more strongly fed group $h_g\ge\ell$, so one fixed $k$ with $\eta k\ell\kappa>\omega b$ works even at the endpoints. Section 4 proves the same implication without assuming a limit. Readers interested only in steady states may go directly to Section 5.

## 4. Persistence without relaxation

Assume $K>0$ and the same bound $B_M$ on input marks. Set $A=\sum_{i:C_{i0}=1}N_i$. Then

$$
(\log A)'\ge\eta R_0-B_M,\qquad
R_0'\ge M\kappa-(\omega+A)R_0 .
$$

**Input lemma.** For every fixed $H>0$ and all sufficiently large $M$, eventually $A\ge H$. On any interval where $A\le2H$, comparison from the left endpoint gives, after time $d_M=(\log 2)/B_M$,

$$
R_0\ge M\kappa\,\frac{1-e^{-(\omega+2H)d_M}}{\omega+2H}.
$$

The right side grows as a positive constant times $M^{2/3}$. For large $M$ the logarithmic derivative of $A$ is therefore at least 1 after this delay throughout that interval. Before the delay $A$ can decrease by at most a factor two. It cannot stay below $2H$ forever, and any subsequent excursion from $2H$ below that level stays above or at $H$. No time uniform in $M$ is asserted.

Use an auxiliary scalar $P(0)=0$ with $P'=M\kappa-(\omega+A)P$. From (3), $0\le P\le R_0$, $AP\le U_0$, and the input lemma implies $\limsup_{t\to\infty}P(t)/M\le\kappa/(\omega+H)$ for the chosen $H$. This comparison avoids any bound on instantaneous recycling spikes.

For the private star put $Y=\sum_{j:C_{ij}=1}R_j$, $N=N_i$ and $h=h_g$ or any fixed positive lower bound on $h_g$. The same argument will apply to a single unsupplied column used only by several degree-one rows. In that case set $k=1$, take $N$ to be its user with the least mark, and $Y$ its concentration. Almost surely there are no ties. For any other user $j$ of that column the ratio $N_j/N$ is its initial ratio times $\exp(-(m_j-m_{\min})t)$. Thus the total abundance $L$ using the column is eventually at most $2N$. In the private case $L=N$ on each of the $k$ columns. In both cases $(\log N)'=\eta Y-m_i$ with $m_i$ the chosen mark, and

$$
Y'=kJ_g-(\omega+L)Y,\qquad
Z:=Y+\frac{kh}{M}P,\qquad
Z'\ge kh\kappa-(\omega+L)Z .
\tag{7}
$$

Indeed the term $kh AP/M$ in the lower bound on $kJ_g$ cancels the corresponding loss in $khP'/M$, leaving an additional nonnegative $LkhP/M$ when written using $Z$.

Suppose $m_i\le b$ and (6) holds with $h$ in place of $h_g$. Pick $\delta>0$ small, $T,H>0$ large and $\varepsilon>0$ small so that

$$
\eta kh\left[\frac{\kappa(1-e^{-(\omega+\delta)T})}{\omega+\delta}
-\frac{\kappa}{\omega+H}-\varepsilon\right]> b .
\tag{8}
$$

Such constants exist by strictness in (6). Eventually $P/M\le\kappa/(\omega+H)+\varepsilon$ and $L\le 2N$. On an interval thereafter on which $N\le\delta/2$, (7) gives after time $T$ a lower bound on $Z$ equal to $kh$ times the first term in brackets. Thus $(\log N)'$ is then bounded below by a strictly positive constant. The row must reach $\delta/2$ if below it, and on any later excursion below this level loses at most a factor $e^{-bT}$ before recovery begins. Hence

$$
\liminf_{t\to\infty}N(t)\ge(\delta/2)e^{-bT}>0 .
$$

The bound is independent of system size and the initial data. The time to reach the persistent regime may depend on both.

## 5. Counting the forced rows

Choose $b>0$ with $f=\Pr(m_i\le b)>0$ (use $f=1$ and a common upper bound when available), and a fixed positive integer $k>\omega b/(\eta\ell\kappa)$. For each group separately let $n$ be its number of unsupplied columns, either $M/2-1$ or $M/2$. Write $p=\mu/M$. The probability for a specified row to form a private star in this group with mark at most $b$ is

$$
u_M=f\binom nk p^k(1-p)^{M-k+k(S-1)}
\ \longrightarrow\ 
u=f\frac{(\mu/2)^k}{k!}e^{-\mu-ak\mu}>0 .
\tag{9}
$$

For two different specified rows the column sets must be disjoint. The ratio of their joint probability to $u_M^2$ is

$$
\frac{\binom{n-k}k}{\binom nk}(1-p)^{-2k}\longrightarrow 1 .
\tag{10}
$$

The exponent in the joint probability is $2(M-k)+2k(S-2)$: each row's zero entries already exclude it from the other star. Consequently the variance of the count divided by $M^2$ vanishes, and the count divided by $M$ tends to $a u$ in probability. This holds simultaneously in both groups. The high-probability count event and the input mark bound can be intersected with $K>0$ without assuming independence of the events. With $c=a u/2$, use the more strongly fed group in Section 4. This proves (1). For the weak-limit statement, the part of each law on $K=0$ converges to $p_0$ times a unit mass at zero, while all but $o(1)$ of the other part lies in $[c,S/M]$.

## 6. Exchange changes the probability of exceeding half

Keep the parameters of Theorem 2. The following two arguments use only the definition through persistence and therefore apply on relaxing samples as well.

### Weak exchange

For fixed size let an overline denote the limsup of the time average from zero. By (4), $\overline U\le M\kappa/\eta$. For $V_2$, the total group-two concentration,

$$
V_2'=-\omega V_2-(\eta+\ell r)U_2^{\rm sum}+\ell r U_1^{\rm sum}.
$$

Integrating and using nonnegativity gives $\overline{U_2^{\rm sum}}\le\ell r\,\overline U/\eta$. Thus $\overline{J_2}\le 2\ell r\kappa/\eta^2$ and for every column $j$ in group two, $\overline{R_j}\le 2\ell r\kappa/(\omega\eta^2)$. For a row using just that column the limsup of its logarithmic growth per time is at most $2r-1/16$. It dies out when $r<1/32$.

Rows of degree zero die out. At most one degree-one row per first-group column can persist, by the ratio formula in Section 4. The fraction of nonempty first-group columns relative to $M$ tends in probability to $(1-e^{-2})/2$ by independence of columns. Count every row of degree at least two as a possible survivor. Their number divided by $M$ concentrates about its expectation by independence of rows, and the limsup of this expectation is at most $a\mu^2/2=1/100$, by counting unordered pairs of entries equal to one in a row. Thus

$$
X_M\le (1-e^{-2})/2+1/100+o_{\Pr}(1).
$$

The constant is strictly below $1/2$ since $e<3$.

### Stronger exchange

For $1/4<r\le1/2$, both $h_g$ are at least $r$, and $\eta r\kappa>\omega/8$. Count unsupplied columns with at least one user and with every user of degree one. On $K>0$ Section 4 forces at least one persistent row per such column for all sufficiently large $M$. Different columns have different witnesses.

For each column the probability of qualifying is

$$
v_M=\left(1-p[1-(1-p)^{M-1}]\right)^S-(1-p)^S
\longrightarrow v=e^{-2(1-e^{-1/100})}-e^{-2}.
\tag{11}
$$

The first term excludes every user with another entry. Subtract the probability of no user. To check concentration, write $d=p(1-p)^{M-1}$ and $w=(1-p)^2$. For two distinct columns the joint probability is
$(w+2d)^S-2(w+d)^S+w^S$.
Indeed each row may miss both or use one alone, and both columns must be hit. The three terms converge to $e^{-4(1-e^{-1/100})}$, $-2e^{-4+2e^{-1/100}}$ and $e^{-4}$ respectively, summing to $v^2$. Hence the normalized count tends to $v$ in probability.

Since $1-e^{-1/100}<1/100$ and $e^2>5$, one has $v>1-2/100-1/5>1/2$. Thus, up to a probability tending to zero, exceeding half is equivalent to $K>0$. Section 2 gives (2).

### A finite-size check of the persistence margin

For $r=1/2$, $M\ge144$ and the parameters of Theorem 2, a qualifying column with $K>0$ gives a persistent row with liminf above $1/16$. In the input lemma use the actual upper bound $B=1/8$ in place of $B_M$, and $H=31$. The post-delay lower bound on $(\log A)'$ is at least $144(1-2^{-504})/(2\cdot63)-1/8>1$. In (8) take $k=1$, $h=1/2$, $\delta=1/4$, $T=4$ and $\varepsilon=1/32$. The left side is $[(1-e^{-5})/(5/4)-1/16]/4>1/8$. The resulting floor is $e^{-1/2}/8>1/16$. These constants control the witness at late times. The column count in (11) is still an asymptotic probability statement.

## 7. Relation to the sources

The [binary prescription of Mehta and Marsland, Appendix, p. 20](https://arxiv.org/pdf/2110.04965#page=20) instead uses an entry of size $c_1$ with probability $p_M=\mu_c/(c_1M)$. For $1/M\le c_1\le10/M$ and fixed $\mu_c>0$ with valid probabilities, $p_M\ge\mu_c/10$. The empty-column probability $(1-p_M)^S\le\exp(-S\mu_c/10)$ then tends to zero. Our extinction event cannot yield nonconcentration in that regime. Conditioning the sparse model on use of the input is another question.

[Mehta and Marsland, arXiv:2110.04965](https://arxiv.org/pdf/2110.04965#page=8), supplementary equations (27)–(31), use a single extensive supply and a mean-field replacement for the distinguished resource flux. Their [binary numerical prescription](https://arxiv.org/pdf/2110.04965#page=20) has nonzero value $c_1$ and probability $\mu_c/(c_1 M)$, with examples using $c_1$ proportional to $1/M$. In our literal binary reading the nonzero value is fixed at one. The zero-input-degree event then has positive limiting probability, and on its complement (5) makes the steady supplied concentration subextensive with high probability. Replacing the input flux by its mean before distinguishing these cases would lose the separation. We make no inference about scaling regimes where the input degree diverges.

[Cui, Marsland and Mehta, arXiv:1911.02595](https://arxiv.org/pdf/1911.02595#page=3) study the half bound with externally supplied resources. [Submission 213, PC-830](https://github.com/OpenRSI-Foundation/physics-commons/issues/213) treats weak Gaussian disorder in another problem. Neither result is used as a premise here. The additional issue for the stated model is to prove that one occupied input forces macroscopically many survivors despite sparse uptake. Equations (5)–(10) do so. The graph count in (11) also distinguishes two exchange ranges with the same law of the original input. No claim is made about uniqueness of the positive conditional limit, finite-time detection thresholds, or a general violation of packing bounds in other models.
