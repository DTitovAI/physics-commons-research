# A packing law with an occupied input in a sparse two-group consumer–resource model

Denis Titov, assisted by OpenAI Codex

## 1. Main results

In [PC-1179](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1179) a single resource receives the external input. With a nonvanishing probability no consumer uses it. [The previous result](https://github.com/OpenRSI-Foundation/physics-commons/issues/10611) separated that extinction event from a positive fraction of survivors. Here we determine the fraction on the **occupied** branch over a range of parameters, including graphs with a giant component. We also prove a unique half-packing transition in a concrete example. This is a partial result. Relaxation is assumed as in the question.

Use the independent Bernoulli matrix $C$ of parameter $\mu/M$, $S/M\to a>0$, positive fixed $\mu,\kappa,\omega$, even $M$, leakage $0<\ell<1$ and $0\le r\le1/2$. The two groups have equal sizes. Column 0 is in group 1. At a steady state with abundances $N_i$ and concentrations $R_alpha$, define the uptake $V_alpha=R_alphasum_i C_{ialpha}N_i$. The recycled supply to **each** column of group $g$ is $j_g=(2ell/M)sum_{k=1}^2(P_r)_{gk}sum_{alphain k}V_alpha$. Put
$$
 T_i=m_i/(1-\ell),\qquad F(t)=\Pr(T_i\le t),\qquad
 P_r=\begin{pmatrix}1-r&r\\r&1-r\end{pmatrix}.
$$
The positive thresholds are iid, independent of $C$, with a continuous distribution function. No positive lower cutoff or density bound is needed. Denote by $K$ the degree of column 0. Define
$$
 \pi=e^{-a\mu},\qquad b=a\mu e^{-\mu},\qquad
 \rho=e^{-a\mu(1-e^{-\mu})},\qquad \tau=1-\rho.
$$
Thus $\pi$ is the limiting empty-column fraction. A fraction $\rho$ have no incident row of degree at least two, including the empty columns.

**Theorem 1.** On $K>0$, the following conclusion holds at the scalar endpoints $r=0,1/2$ for every leakage. In the interior it holds whenever
$$
 (1-\ell)-q(r)+\ell(\pi-\tau/8)>0,\qquad
 q(r)=\frac{u(1-u)}{2(1+u)},\qquad u=\sqrt{\frac r{1-r}}.                 \tag{1}
$$
In particular it holds simultaneously as a parameter criterion for every $r$ if $\ell\le0.81$, with **no** restriction on $a,\mu$. Indeed $q\le(3-2\sqrt2)/2$ by differentiation. The conclusion is pointwise in the fixed parameters.

For the limiting ratio of surviving consumers to **all** columns, the answer on $K>0$ is the deterministic number
$$
 \nu(j)=a\,\mathbb E F\left(\sum_{h=1}^{D} R_{G_h}^{(h)}(j)\right),
 \qquad D\sim{\rm Pois}(\mu).                                           \tag{2}
$$
The labels $G_h$ are independent fair group choices and, given them, the root concentrations are independent draws from the corresponding laws constructed in Section 3. The empty sum is zero. Write $D_g(j)=\omega\,\mathbb E R_g(j)$ for mean dilution and $U_g(j)=j_g-D_g(j)$ for ordinary uptake. The vector of per-column recycled inputs $j$ is the unique admissible solution of
$$
 j=\ell P_r\left(2\kappa e_1+U(j)\right).                              \tag{3}
$$
Here $e_1=(1,0)^t$. Admissible inputs are positive in both groups for $r>0$, with $j_2=0$, $R_2=0$ and $j_1>0$ at $r=0$. In particular the strict comparison with half is given by (2) compared with $1/2$. The root laws use a convergent local iteration with an explicit error estimate, independent of system size. Section 7 gives a threshold without solving an infinite system numerically.

The probability statement is that, conditional on $K>0$, with probability tending to one **every** steady limit from positive data has $|S^*/M-\nu(j)|<\epsilon$ for each fixed $\epsilon>0$. In a regime of relaxation with probability tending to one this gives convergence in probability conditionally and
$$
 S^*/M-\mathbf1_{\{K>0\}}\nu(j)\ \longrightarrow\ 0
 \quad\text{in probability in the original ensemble}.                \tag{4}
$$
Consequently the distribution tends to $\pi\delta_0+(1-\pi)\delta_{\nu(j)}$. Here $\nu(j)>0$ since unused ordinary columns can have positive concentrations, and the Poisson sample can contain arbitrarily many of them. The vanishing input-degree event precludes a deterministic unconditional limit. We do not infer a limit for the probability of a strict inequality when $\nu(j)=1/2$.

In fact the equilibrium assertions on the occupied branch apply to all non-invadable equilibria, defined by (5) and actual recycling, whether or not the dynamics converges. Such equilibria exist with high probability conditional on $K>0$. In the interior under (1) the finite recycled inputs and concentrations are also unique there with high probability. We make no assertion here about attraction to these equilibria.

For **all** parameters in the stated range, even without (1), the distance of the pair of recycled inputs and survivor ratio from the compact set of $(j,\nu(j))$ satisfying (3) tends to zero in the same sense on $K>0$. Thus any other proof of uniqueness for (3) suffices. We leave uniqueness or selection outside our bounds open.

**Theorem 2.** In the family
$$
 a=200,\quad \mu=1/100,\quad \kappa=\omega=1,\quad\ell=1/2,\quad
 m_i\text{ uniform on }[1/16,1/8],
$$
there is a unique $r_*$ in $(0.085,0.090)$ such that the conditional limiting fraction is $1/2$. It is smaller for $0\le r<r_*$ and larger for $r_*<r\le1/2$. The earlier work gave probability bounds on $[0,1/32)$ and $(1/4,1/2]$ for arbitrary continuous laws supported on this maintenance interval. The unique crossing here uses the specified uniform law. We do not claim global monotonicity or a universal crossover.

## 2. A frozen supply and two deterministic comparisons

At a steady limit, write $N_i$ for consumer abundance, $R_\alpha$ for concentration and $g(\alpha)$ for the group of a column. Consumer log growth is $(1-\ell)((CR)_i-T_i)$. A positive limiting growth rate is impossible from positive data, and a positive survivor must have zero growth. With the per-column recycled fluxes held at $j$, write $s_\alpha=j_{g(\alpha)}+M\kappa\mathbf1_{\{\alpha=0\}}$. The resource balances and consumer conditions are
$$
 R_\alpha=\frac{s_\alpha}{\omega+(C^t N)_\alpha},\qquad
 CR\le T,\qquad N\ge0,\qquad N_i((CR)_i-T_i)=0.                        \tag{5}
$$
At $r=0$ group 2 is empty of resources at equilibrium by summing its balances, since leakage is below one. Omit those columns throughout the calculations and give them value zero. The remaining $s_\alpha$ are positive on the occupied branch for large systems with high probability, by the input estimate below.

For any trial positive supply on the retained columns the concentration in (5) is the unique maximizer of
$$
 \sum_\alpha(s_\alpha\log R_\alpha-\omega R_\alpha)
 \quad\text{over}\quad R>0,\quad CR\le T .                            \tag{6}
$$
Existence follows from the logarithmic barrier at zero and coercivity at infinity. There is a strictly feasible small positive vector. Strict concavity and the multiplier conditions give the assertion. This frozen optimization is an instance of the effective-supply approach in [Marsland, Cui and Mehta](https://arxiv.org/abs/1901.09673). We use (6) only after fixing the fluxes. No global convergence of the ecological dynamics follows from it.

On $K>0$, $R_0\le\min_{i:C_{i0}=1}T_i=O_{\Pr}(1)$. Summing all resource equations shows total uptake at most $M\kappa/(1-\ell)$, hence $0\le j_g\le 2\ell\kappa/(1-\ell)$. Column 0 alone contributes $M\kappa+j_1-\omega R_0$ to group 1 uptake. After division by $M/2$ this is $2\kappa+o_{\Pr}(1)$. In particular, at any fixed $r>0$ both $j_g$ are bounded below away from zero with high probability, and at $r=0$ this holds for $j_1$. When $K=0$ summation over all ordinary columns forces zero uptake there, since recycled input totals only $\ell$ times uptake. All consumers die at a steady limit. Also $\Pr(K=0)=(1-\mu/M)^S\to\pi$.

**A response bound.** On a finite graph vary the positive supplies along a smooth path on a compact parameter interval. Along the path the solution of (6) is locally Lipschitz. Indeed it is continuous by compactness and uniqueness, with a common positive coordinate floor for that finite graph by the barrier and a fixed test vector. Subtract the two variational inequalities and use the uniform negative Hessian bound on the bounded region of solutions. At almost every parameter value put $p_\alpha=\dot s_\alpha/s_\alpha$ and $v_\alpha=\dot R_\alpha/R_\alpha$. The normal inequality
$$
 \langle s/R-s'/R',R-R'\rangle\ge0
$$
gives, after division by squared parameter increment,
$$
 \sum s_\alpha v_\alpha^2\le\sum s_\alpha p_\alpha v_\alpha,\qquad
 \sum\frac{(\omega\dot R_\alpha)^2}{s_\alpha}\le
 \sum\frac{\dot s_\alpha^2}{s_\alpha}.                               \tag{7}
$$
For the second bound use Cauchy and $\omega R_\alpha\le s_\alpha$. These bounds apply separately on any union of connected components. In particular ordinary concentrations are Lipschitz in root mean square on compact positive input boxes, with constant independent of the size and of all thresholds. The term for column 0 on the right costs at most the same as for one ordinary column.

**Insensitivity to the few supplied rows.** Compare (6) with the bulk program on the ordinary columns after removing all users of column 0 and column 0 itself. Write $B$ for the ordinary retained neighbors of those users and $A$ for the other retained ordinary columns. The size of $B$ is tight because its unconditional mean is bounded by $S(\mu/M)(M-1)\mu/M$. Write $R,R'$ for full and bulk allocations at the same trial $j$, and $g,g'$ for their gradients from the ordinary-row multipliers alone, meaning $C_{\rm ord}^t N_{\rm ord}$ for rows not using column 0. Testing those rows against $R'$ with $B$ put to zero yields
$$
 \langle g_A,R_A-R'_A\rangle\ge-\langle g_B,R_B\rangle\ge-J |B|,
$$
where $J$ bounds ordinary supplies. The test is feasible for those rows, and $g_\alpha R_\alpha\le j_{g(\alpha)}$. Interchange the tests and add. On $A$ both gradients are the entire gradients from (5). Thus
$$
 \sum_{\alpha\in A}j_{g(\alpha)}
 \frac{(R_\alpha-R'_\alpha)^2}{R_\alpha R'_\alpha}\le2J|B|.           \tag{8}
$$
Concentrations on $B$ are bounded by $J/\omega$. This comparison holds uniformly, even if some user of column 0 has an abundance of order $M$. The same estimate holds when an ordinary row has first been deleted.

## 3. Local construction of the bulk law

We give the details since a tree approximation without a uniform error estimate could miss a global constraint. Work first in any finite bulk graph. Omit rows of degree $d_i=0$ in the retained graph. Set $z_i=T_iN_i$, $B_i=Jd_i$, and
$$
 Q_\alpha(z)=\omega+\sum_{i\sim\alpha}z_i/T_i,\quad
 R_\alpha(z)=j_{g(\alpha)}/Q_\alpha(z),\quad
 L(z)=\sum_i z_i-\sum_\alpha j_{g(\alpha)}\log Q_\alpha(z).
$$
The dual minimizer over $z\ge0$ exists by (5) and satisfies $0\le z_i^*\le B_i$, by multiplying the binding equality by $N_i$ and using each column balance. The derivative is $L_i'=1-\sum_{\alpha\sim i}R_\alpha(z)/T_i$. Start at $z_i^0=B_i$ and update simultaneously by
$$
 \frac1{z_i^{k+1}}=\frac1{z_i^k}+\frac{L_i'(z^k)}{B_i}.                \tag{9}
$$
The right side is at least $1/B_i$ since $\sum_{\alpha\sim i}R_\alpha(z)/T_i\le B_i/z_i$.

For $H(z)=-\sum_i B_i\log z_i$ one has $\nabla^2 L\le\nabla^2 H$ in quadratic form order. Each column contributes
$$
 j_{g(\alpha)}
 \left(\sum_{i\sim\alpha}\frac{z_i}{T_i Q_\alpha}\frac{w_i}{z_i}\right)^2
 \le j_{g(\alpha)}\sum_{i\sim\alpha}(w_i/z_i)^2
$$
since the coefficients inside sum to at most one. This is relative smoothness as in [Lu, Freund and Nesterov](https://arxiv.org/abs/1610.05708). For completeness let $D_H(u,v)=H(u)-H(v)-\nabla H(v)\cdot(u-v)$. Integrate the Hessian bound, use convexity of $L$ at $z^k$ and substitute $\nabla H(z^{k+1})=\nabla H(z^k)-\nabla L(z^k)$. For every $w>0$ this gives
$$
 L(z^{k+1})-L(w)\le D_H(w,z^k)-D_H(w,z^{k+1}).
$$
Taking $w=z^k$ gives descent. Sum the inequalities up to step $k$ for $w=z^*+B/k$. The log terms can only lower $L(w)-L(z^*)$ relative to $\sum B_i/k$. Each $w_i/B_i$ lies in $[1/k,1+1/k]$. Hence for $k\ge1$
$$
 L(z^k)-L(z^*)\le (\log k+2)\sum B_i/k.
$$
The first-order term at $z^*$ is nonnegative in this displacement. The remaining gap is a sum of $j_{g(\alpha)}(t-1-\log t)$ with $t=Q_\alpha(z^k)/Q_\alpha(z^*)$. By the second derivative bound on the interval with endpoints 1 and $t$, the parentheses are at least $(t-1)^2/(2\max(1,t)^2)$. Also $|R_\alpha(z^k)-R_\alpha(z^*)|\le (j_{g(\alpha)}/\omega)|t-1|/\max(1,t)$. Thus, with $E$ the number of retained incidences,
$$
 \frac1M\sum_{\alpha}|R_\alpha(z^k)-R_\alpha(z^*)|^2
 \le \frac{2J^2}{\omega^2}\frac EM\frac{\log k+2}{k}.                 \tag{10}
$$
This needs neither a degree cutoff nor a lower bound on $T_i$.

For a root column in group $g$ grow a tree. A column has independent $\mathrm{Pois}(a\mu)$ new row children. A row has independent $\mathrm{Pois}(\mu/2)$ new column children of each retained group. Each row has a fresh threshold of law $F$. Degrees in (9) include the parent. Run $k$ steps at the root, writing $R_{g,k}$ for its concentration. This takes a finite neighborhood, including the neighbors needed to compute the initial row degrees. Omitted group-2 columns at $r=0$ always return zero.

Here are the convergence details. Given the input column and the indices of its users, the remaining bulk entries are still independent. The bulk row count divided by $M$ tends to $a$. A fixed-depth exploration from a uniform column of a specified retained group converges to the tree above by binomial to Poisson convergence. After stopping exploration at $L_0$ exposed vertices the probability of a collision of discovered labels, or an extra edge among them, is $O(L_0^2/M)$ at fixed parameters. The expected explored size to a fixed depth is bounded by a finite sum of products of bounded mean offspring numbers. Let $L_0\to\infty$ after $M$. Two uniform roots give independent trees in the limit by the same argument. Thresholds can be sampled identically on coupled neighborhoods. Thus averages of bounded functions of a fixed neighborhood converge in probability to the tree averages by the second moment. The same holds with any one distinguished ordinary row removed.

On the same tree the $R_{g,k}$ are Cauchy in mean square. Indeed compare two fixed iteration numbers in the finite graph through the common exact optimizer using (10), pass to the limit in the bounded left-hand comparison, and use $\mathbb E(E/M)\to a\mu$ or $a\mu/2$ if only one group is retained. Define $R_g$ as this mean-square limit. In particular, by the triangle inequality in the joint root norm and sending the other iteration number to infinity,
$$
 \frac12\sum_{g=1}^2 \mathbb E|R_{g,k}-R_g|^2
 \le \frac{2J^2a\mu}{\omega^2}\frac{\log k+2}{k}.                   \tag{11}
$$
It follows by (10), then (8), that at each fixed $j$ the empirical group laws of ordinary equilibrium concentrations converge in probability to these laws. This follows first for Lipschitz test functions, which suffice on a compact interval. The limit does not depend on the choice of $J\ge\max j_g$. Different trial supplies can be coupled on the same tree by taking the joint limit of finitely many iterates. The bounds from (7) on mean square increments pass to this coupling by the same comparison. In particular the group means are continuous, and their empirical convergence is uniform on compact positive supply boxes by a finite net and (7).

## 4. Counting survivors at a data-dependent supply

First fix $j$. In the full frozen program remove an ordinary row $i$, meaning a row missing column 0. At the resulting optimum $R^{(-i)}$ reinsert that row. It must have positive multiplier if $C_i R^{(-i)}>T_i$. Otherwise a zero multiplier would certify the unchanged deleted optimum, which is infeasible. If $C_i R^{(-i)}<T_i$, the old optimum remains and the row is slack. Equality has probability zero by independence of its threshold. This works simultaneously for every row at a fixed deterministic $j$ and at every point of any finite deterministic net.

Let $B_M(j)$ count binding ordinary rows divided by $M$ in the full program. The contribution of input users to a survivor ratio is bounded by $K/M$. For fixed $j$,
$$
                         B_M(j)\ \xrightarrow{\Pr}\ \nu(j).           \tag{12}
$$
To see concentration as well as expectation, replace the deleted solution in the row test by the $k$-step bulk calculation with that row deleted. Conditional on the remaining array, its tested row has independent Bernoulli entries on the ordinary columns. The expected error of the tested sum is bounded by $(\mu/M)$ times the sum of absolute column errors. Equations (8),(10) and Cauchy make the limsup of this expectation tend to zero with $k$. The chance that the test flips is at most the chance the sum error exceeds $\delta$ plus $\sup_t(F(t+\delta)-F(t-\delta))$, which tends to zero in the successive limits. This controls the average discrepancy by exchangeability and Markov's inequality. The approximate indicator is a bounded local function. One- and two-row exploration as in Section 3 gives the limit of its empirical average. The deleted root has $\mathrm{Pois}(\mu)$ sampled columns with fair group labels, each with an independent descendant tree without the tested row. At $r=0$ the group-2 sample contributes zeros. Letting $k$ increase gives exactly (2) by continuity of $F$. Thus (12) holds even in a percolating graph. The same coupling and continuity show $\nu$ continuous on each compact positive box.

A random fixed point cannot simply be substituted in (12). We provide a uniform argument that also handles zero multipliers on a binding constraint. Fix any compact box of retained supplies bounded away from zero. For each $\epsilon>0$ there is a $\delta>0$ such that with probability tending to one, **at every input in the box and for every choice of optimal multipliers**, fewer than $\epsilon M$ ordinary rows of zero multiplier have slack between 0 and $\delta$.

Indeed if such a set exists, remove $k=\lceil\epsilon M\rceil$ of the rows simultaneously. Their zero multipliers certify the same optimizer for the reduced program. Approximate $j$ by a deterministic mesh of spacing $M^{-2}$ in the box. By (7), the Euclidean change on ordinary columns is at most $C\sqrt M\,M^{-2}$, uniformly even for this reduced program. Each tested sum therefore changes by at most $C/M$. For a fixed choice of indices and a fixed mesh point, condition on the whole incidence matrix and all thresholds except the removed ones. Their thresholds must each lie within $2\delta$ of the corresponding reduced-program sum for large $M$. The probability is bounded by
$$
 \left[\sup_t(F(t+2\delta)-F(t-2\delta))\right]^k.
$$
A polynomial mesh size times $2^S$ choices is beaten by taking $\delta$ sufficiently small. One may take $0<\epsilon<a$ throughout. Conditioning on $K>0$ preserves the estimates.

For nearby inputs $j,j'$ the sum over ordinary rows of $|C_i(R(j)-R(j'))|$ is at most $\sum_{\alpha\ne0}\deg(\alpha)|\Delta R_\alpha|$. With high probability $\sum_{\alpha\ne0}\deg(\alpha)^2\le C M$ by independence of columns and bounded fourth moments. Therefore the sum is at most $C'M|j-j'|$ by (7). If a row has positive multiplier at one input but zero at the other, it has either small slack at the latter or a tested sum change larger than $\delta$. The preceding bound controls both directions. Comparing to a sufficiently fine **fixed** net, then applying (12) on the net, proves uniform convergence of the positive-multiplier count divided by $M$ to (2), for every optimal choice. This is the step that permits a supply selected using the same thresholds. For those uniform statements one can first choose the deterministic net, then impose simultaneous fixed-net convergence and the two high-probability bounds. No conditioning on the value of the random supply is involved.

## 5. Closing the two balances

Each ordinary column contributes uptake $j_g-\omega R_\alpha$. Summing over groups in (5), dividing by $M/2$ and using the column-0 estimate of Section 2 gives (3) with an error tending to zero in probability, uniformly at the relevant trial inputs, by Section 3. Equivalently one may include the $j_1$ part of column 0 with the ordinary supplies and take the separate term $2\kappa-2\omega R_0/M$. All possible equilibrium inputs on $K>0$ lie with high probability in a deterministic compact box of the kind used above. The limiting equation has a solution even without assuming relaxation. Indeed $0\le U(j)\le j$ componentwise. For $r>0$ the right side of (3) maps the closed rectangle with lower corner $2\ell\kappa P_r e_1$ and both upper coordinates $2\ell\kappa/(1-\ell)$ into itself. Apply Brouwer there. At zero exchange keep just the first coordinate. Every admissible root lies inside these bounds by (3). Compactness and uniform convergence of the two balances imply the set-valued assertion of Theorem 1, since the residual has a positive minimum off every neighborhood of its zero set within the compact box. Section 4 supplies the count at the same inputs.

To see that the finite non-invadable equilibria used in this statement exist, put $B_0=\min_{i:C_{i0}=1}T_i$ on $K>0$. With high conditional probability $\omega B_0\le M\kappa/2$. For any trial $j$ in the box with lower corner $\ell\kappa P_r e_1$ and both upper coordinates $2\ell\kappa/(1-\ell)$, compute the full optimum (6). As throughout, at $r=0$ fix $j_2=0$. Column 0 uptake is at least $M\kappa/2$, so the exact recycling map stays above the lower corner. Each group has average uptake at most $2\kappa+\max j_g$, proving the upper bound after recycling. The map is continuous by (7). Brouwer and (5) give a non-invadable equilibrium. All such equilibria satisfy the same box bounds by Section 2.

At $r=0$ or $1/2$ all retained ordinary supplies at a root equal a scalar $s$. The total ordinary dilution is nondecreasing in $s$. Indeed in the finite bulk program divide the objective by $s$ and compare the optimizers at two positive values. The two inequalities add to give monotonicity of $\sum R_\alpha$ as $\omega/s$ decreases. Pass to the group limit. The scalar balance in either case is
$$
 (1-\ell)s+\ell\,\overline D(s)=\ell\,\overline k ,
$$
where the averages are over retained groups and $\overline k=2\kappa$ at zero exchange and $\kappa$ at equal exchange. Thus the root is unique.

## 6. Uniqueness inside the interval

For $0<r<1/2$ multiply (3) by $(\ell P_r)^{-1}$. We need injectivity at the right side $2\kappa e_1$ of
$$
 G(j)=A j+D(j),\quad
 A=tI+c\begin{pmatrix}1&-1\\-1&1\end{pmatrix},\quad
 t=(1-\ell)/\ell,\quad c=r/(\ell(1-2r)).
$$
Any positive root obeys $r/(1-r)\le j_2/j_1\le(1-r)/r$ since (3) mixes a nonnegative vector. This cone is convex.

First use the **finite bulk** dilution $D^M_g=(2/M)\sum_{\alpha\in g}\omega R_\alpha$ in $G^M$. In the family of columns incident to a row of degree at least two, called mixed columns here, apply (7) separately. Indeed a row incident to a nonmixed column has degree one and joins no other column. Give vectors on mixed columns the inner product with weights $s_\alpha=j_{g(\alpha)}$. Write $d_\alpha=\omega R_\alpha/s_\alpha\in[0,1]$. Equation (7) says $\|v-p/2\|\le\|p\|/2$. Hence
$$
 \langle dp,v\rangle\ge
 \tfrac12\|dp\|^2-\tfrac12\|dp\|\|p\|\ge-\|p\|^2/8 .                 \tag{13}
$$
This controls negative response to a change of the **two** supplies. On an unused column $\omega R_\alpha=s_\alpha$ and on any other nonmixed column $\omega R_\alpha$ is the smaller of $s_\alpha$ and $\omega$ times its smallest adjacent threshold. Their contributions to the same left-hand side are respectively $s_\alpha p_\alpha^2$ and nonnegative.

Fix two putative roots $j,j'$ and put $w=\log j'-\log j$, coordinatewise. Use $j_g(h)=j_g\exp(hw_g)$, $0\le h\le1$. This stays in the ratio cone. Put $\Delta=\dot j(h)$. Let $W(h)=\operatorname{diag}(1/j_g(h))$. With empty and mixed fractions $\pi_g^M,\tau_g^M$ measured relative to $M/2$ in each bulk group, multiplying (13) by $2/M$ and adding the other columns gives
$$
 \Delta^t W(h)\frac{dD^M}{dh}
 \ \ge\ \min_g(\pi_g^M-\tau_g^M/8)\ \Delta^t W(h)\Delta .
$$
The fractions converge to $\pi,\tau$ by the finite-neighborhood argument. The symmetric part of $W^{1/2}AW^{-1/2}$ has least eigenvalue
$$
 t+c-\tfrac c2
 \left(\sqrt{j_2(h)/j_1(h)}+\sqrt{j_1(h)/j_2(h)}\right)
 \ \ge\ t-q(r)/\ell .
$$
This follows by inserting the two extreme ratios in the cone.

Now $W(h)\Delta=w$ **is constant**. Add the inequalities for $A$ and $D^M$, integrate in $h$, then take the limit in probability at the two fixed endpoints. We obtain
$$
 w^t(G(j')-G(j))\ \ge\
 \left(t-q(r)/\ell+\pi-\tau/8\right)
 \sum_g w_g(j'_g-j_g).                                                \tag{14}
$$
Under (1) this is strictly positive for distinct inputs in the cone. This proves uniqueness. The proof integrates the finite-dimensional comparison before taking limits, so no differentiability of the infinite tree law is required.

**Finite check with the distinguished input.** In the interior the same log comparison gives uniqueness of the finite inputs under (1) with high conditional probability. Use $G^M$ now with all columns of the full program. Its equilibrium right side is still $2\kappa e_1$ since the distinguished supply is included separately from $j_1$. Count mixed and empty columns in that full graph. Their fractions have the same limits by the finite neighborhood calculation. Column 0 is mixed or has only singleton users on $K>0$. In the mixed set (13) tests the dilution derivative on column 0 with $p_0=j_1 w_1/(M\kappa+j_1)$ instead of $w_1$. The lower bound there still costs at most $j_1 w_1^2/8$ since $s_0 p_0^2\le j_1 w_1^2$. In the singleton case the test with $w_1$ already gives a nonnegative contribution. In the mixed case the normalized absolute change of test is at most
$$
 (2/M)\,\omega B_0 |w_1|\,|v_0|
 \le (2/M)\,\omega B_0 |w_1|
      \left(\frac{M\max_g j_g}{M\kappa}\right)^{1/2}\|w\|.
$$
Use (7) for the last inequality. This cost is $o_{\Pr}(1)\|w\|^2$ uniformly along all log segments in the finite box. There $\sum_g j_g w_g^2$ dominates a fixed positive multiple of $\|w\|^2$ for fixed interior $r$. Every root still lies in the ratio cone. Thus strict positivity in (14) persists for the finite comparison with high conditional probability. Uniqueness of the concentrations follows from (6).

There is also a residual test. On a box in the cone with supplies at least $m>0$, the right side is at least the coefficient in parentheses times $m\|w\|^2$. Thus a residual of norm $\epsilon$ controls log-distance to a root in that box by $\epsilon/[m(t-q(r)/\ell+\pi-\tau/8)]$. Equation (11) bounds group mean errors. For (2), replacing the roots by their iterates incurs at most
$$
 a\left(\sup_t(F(t+\delta)-F(t-\delta))
   +\frac{\mu}{\delta}\sqrt{\frac{2J^2 a\mu}{\omega^2}\frac{\log k+2}{k}}\right).
$$
This follows by coupling the same Poisson samples. These are convergence estimates, with no efficiency claim for large trees or equality cases.

## 7. A unique transition for a fixed maintenance law

Now take the parameters of Theorem 2. Write $x=j_1,y=j_2$. The threshold is uniform on $[1/8,1/4]$. The limiting law of each root has probability $\rho$ of seeing no mixed user, where a mixed user is a row of degree at least two. Conditional on this event the number of singleton users is $\mathrm{Pois}(b)$, independently of the absence of mixed users, by Poisson splitting. With supply $s$ its concentration is the minimum of $s$ and all singleton thresholds. Thus define
$$
 h(s)=1-e^{-b F(s)},\qquad L_0(s)=\int_0^s h(t)\,dt,\qquad
 f_-(s)=\rho L_0(s),\qquad f_+(s)=f_-(s)+\tau s.
$$
The nonmixed columns contribute $f_-(s)$ to mean uptake and $\rho h(s)$ to the number of surviving rows per column of that group. Alternatively the count follows directly from the degree-one contribution to (2), since
$b\int_0^s e^{-bF(t)}\,dF(t)=h(s)$. The other columns consume between zero and $s$ each. They support at most one survivor per column **on average across those columns**. Indeed in a finite bulk program any binding row supported there satisfies a linear equality with its own independent continuous right side. Almost surely no dependent subset of rows can be binding, by conditioning on all marks but one with a nonzero dependence coefficient and then taking a finite union. This holds for every $j$ at once. Hence at most the number of mixed columns can be occupied by such independent constraints. The bulk binding law is also (2) by the proof of (12) with no input users and no column 0. Consequently
$$
 f_-(j_g)\le U_g(j)\le f_+(j_g),\qquad
 N_-(x,y)=\tfrac\rho2(h(x)+h(y))\le\nu(j)\le N_-(x,y)+\tau=N_+(x,y). \tag{15}
$$
At $r=0$ the bounds follow by retaining group 1 and ignoring group 2. In that group one may still classify rows by their **original** degrees. Erasing group 2 can only leave extra singleton users on columns previously classified as mixed, whose contribution was already bounded by their number.

For either sign let $(x_\pm,y_\pm)$ solve
$$
 (x_\pm,y_\pm)^t=\tfrac12 P_r\,(2+f_\pm(x_\pm),f_\pm(y_\pm))^t.        \tag{16}
$$
Each right side is increasing in the coordinatewise order and contracts sup distances by at most $1/2$. Iteration from the true inputs traps them between the two solutions. For fixed sign $y_\pm$ increases and $x_\pm$ decreases with $r$. To see it, iteration from zero gives $x_\pm\ge y_\pm$. Adding the two equations gives $(2x_\pm-f_\pm(x_\pm))+(2y_\pm-f_\pm(y_\pm))=2$, so one coordinate determines the other. If two exchange fractions gave the same second coordinate, both inputs would agree, contradicting the second equation because $2+f_\pm(x_\pm)-f_\pm(y_\pm)>0$. Continuity and $y_\pm(0)=0$ imply the asserted direction. In particular $x\ge1-r\ge1/2$ so $h(x)$ is always on the upper plateau.

The following four comparisons use exact decimal rationals. To integrate the exponential take $w=\min(1/8,(s-1/8)_+)$ and write $L_0(s)=w-h(s)/(8b)+h(1/4)(s-1/4)_+$. The first and third rows are subsolutions of the minus equation, the other two supersolutions of the plus equation. The two coordinate inequalities are strict. See [check.py](check.py) for rational enclosures.

| $r$ | sign | first coordinate | second coordinate | bound used |
|---|---|---|---|---|
| 0.085 | minus | 1.385 | 0.128 | lower |
| 0.085 | plus | 1.407 | 0.1322 | upper, $N_+<0.496$ |
| 0.090 | minus | 1.373 | 0.1362 | lower, $N_->0.502$ |
| 0.090 | plus | 1.395 | 0.140 | upper |

Equations (15)–(16) already prove the strict sides outside the bracket. The true inputs are continuous inside by uniqueness, continuity of the bulk response and compactness. Throughout the bracket
$$
                   1.37<x<1.41,\qquad 0.128\le y\le0.141.             \tag{17}
$$

**Uniqueness within the bracket.** Take any two solutions there, at possibly different exchange fractions. Denote their coordinate increments by $X,Y$ and put
$$
 A_0=\sqrt{X^2/1.37+Y^2/0.128},\qquad J_1=1.41,\quad J_2=0.141.
$$
On the straight segment between the input pairs, apply (7) on the mixed columns only. Their limiting fraction in each group is $\tau$. Cauchy, integration and the same joint convergence as in Section 3 yield
$$
 \mathbb E[\mathbf1_{\rm mixed}|\Delta R_g|]\le \tau \sqrt{J_g}\, A_0. \tag{18}
$$
Indeed the per-group sum of squared derivatives on that subset, normalized by $M/2$, is bounded by $J_g$ times the sum over groups of the mixed fractions times squared input increments divided by the lower input bounds. The second factor from Cauchy is the square root of the group mixed fraction. This also proves (18) for the coupled roots, with the same incidence event before and after the change.

The total balance is $2(x+y)=2+U_1+U_2$. Let $s_i$ be divided differences of $f_-$, in $[0,0.87]$. The mixed uptake increment is bounded using (18), $\tau<0.02$ and $\sqrt{J_1}+\sqrt{J_2}<1.57$. Therefore
$$
 |(2-s_1)X+(2-s_2)Y|
 \le 0.02(|X|+|Y|+1.57 A_0)
 \le 0.05|X|+0.11|Y| .
$$
In particular $|X|\le2.1|Y|$ and $A_0\le3.4|Y|$. Equal second coordinates force identical inputs and hence identical exchange fractions, since $2+U_1-U_2\ge 2-y>0$. Thus $y$ varies strictly monotonically in the bracket by continuity. The disjoint endpoint bounds force it to increase.

Finally in (2) the event of one sampled column with no mixed user contributes exactly $N_-$. This term increases by more than $5Y$ when $Y>0$, since $\rho b\,8 e^{-8b(y-1/8)}/2>5$ on (17). Bound the change in the complementary term using the Lipschitz constant 8 of $F$. When the row has degree one and samples a mixed column use (18). For degree at least two use $\mathbb E[D\mathbf1_{\{D\ge2\}}]=\mu(1-e^{-\mu})<0.01\mu$, and on a nonmixed column the concentration is 1-Lipschitz in its own supply. Since $8a\mu/2=8$, the absolute change is at most
$$
 8\big[0.02\cdot1.57 A_0+
 0.01\big(|X|+|Y|+0.02\cdot1.57 A_0\big)\big]<1.2 Y.
$$
Thus the conditional fraction increases strictly throughout the bracket. Continuity and the endpoint tests prove Theorem 2.

All claims about the dynamics use only the consequences of a steady limit. In particular no relaxation theorem for the example or for the general model is implicit here. See [sources and scope](sources.md) and [internal checks](review.md).
