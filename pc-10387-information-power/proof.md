# When information flow raises the best attainable output power

Denis Titov · Independent researcher · [PC-10387](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10387)

## 1. Answer and comparison class

Can a design with nonzero information current beat **every** zero-current design with the same drive, load and kinetic constraints? We answer this for finite irreducible, autonomous bipartite Markov jump networks. The question is about the power of the best designs. It does not assign the increase causally to information independently of the rate changes.

* Sections 2–3 give a necessary and sufficient test with arbitrary prescribed rate restrictions, in terms of branching probabilities and holding times. At fixed branching the test involves a linear section. For compact rate restrictions, Section 2.1 gives a finite certificate for strict advantage. For independent bounds a single scalar gives its cost. The general criterion is variational. Arbitrary restrictions can encode difficult optimization.
* Sections 4–7 eliminate all rate choices from the **strict advantage test** for a broad physical model with local detailed balance. The user specifies the graph, work increments and maximum total escape rate at each vertex. The coupling energies and kinetic barriers are tunable. A finite list of directed cycles, scalar equations and a compatibility test on mixtures suffice. Equal caps imply zero advantage on every such network. The gain factor is always less than two. Two is sharp.
* Section 8 gives the exact power frontier on alternating rings. Section 9 shows why the freedom to choose branching matters. Even with identical caps, sharing rates between equivalent channels can allow an arbitrarily large advantage factor across a family of finite networks.

The comparison uses suprema, so it requires a positive margin even if a benchmark is approached only at a boundary. Time is measured in a common unit, energy in units of the single bath's $k_B T$, information in nats. A machine with no admissible zero-current design has no such benchmark. We assume one exists when making comparisons. We seek **positive** output exceeding its supremum. The cycle results below automatically give a strictly positive benchmark if there is a productive cycle.

## 2. An exact test for a given specification

Vertices $i=(x,y)$ are allowed joint states. Transitions change precisely one component. Parallel channels may be distinguished. Use directed channels $e:i\to j$, rates $k_e$, and fixed output increments $w_e$, zero for X moves. Drive acts through X. Zero rates for absent channels are allowed. Write
$$
s_i=\sum_{e:i\to j}k_e,\quad p_e=k_e/s_i,\quad
\nu_j=\sum_{e:i\to j}\nu_i p_e,\quad \sum_i\nu_i=1 .
$$
Use an irreducible embedded chain with at least two states. Put $q_e=\nu_i p_e$. The following data depend only on the route probabilities $p$:
$$
R=\sum_e q_e w_e,\qquad
g_i=\sum_{e:j\to i,\ X} q_e-\sum_{e:i\to j,\ X}q_e .
$$
For this $p$, transform the **actual** admissible rates to
$$
\mathcal Z(p)=\{z\in\mathbb R^V:\ k_e=\nu_i p_e e^{-z_i}\ \text{is admissible}\}.
$$
This includes any constraints tying different rates. Put $u_i=e^{z_i}$ and $T(z)=\sum_i u_i$. The stationary law is $\pi_i=u_i/T$, since $\pi_i k_e=q_e/T$ is balanced. Power and the signed contribution of X jumps to the mutual information derivative are
$$
P=R/T,\qquad \dot I_X=g\cdot z/T. \tag{1}
$$
Indeed, differentiating the mutual information gives the pairing of the partial probability derivative with $\log \pi_{xy}-\log\pi_x-\log\pi_y$. The Y marginal is unchanged by X jumps. The X marginal has zero partial derivative because of stationarity and because Y moves never change X. Thus both marginal terms vanish, as does the common normalization. Reversing the sign convention leaves the test unchanged.

For productive routings $R>0$ set
$$
T_*=\inf_{z\in\mathcal Z(p)} T(z),\qquad
T_0=\inf_{z\in\mathcal Z(p),\,g\cdot z=0}T(z).
$$
Use $+\infty$ for an empty set. Assume finite power suprema in the comparisons. Define
$$
B=\sup_{p:R>0}R/T_*,\qquad
B_0=\sup_{p:R>0}R/T_0, \tag{2}
$$
with zero for an empty positive-power supremum. These are the nonnegative parts of the respective optima. A strict positive-power advantage exists exactly when $B>B_0$. More structurally, if $B>0$ it occurs **if and only if** there are $\delta,\eta>0$ with $\delta<B$ such that
$$
R/T_*> B-\delta \quad\Longrightarrow\quad
T_0\ge(1+\eta)T_* \qquad\text{for every productive routing}. \tag{3}
$$
In fact this bounds $B_0$ by $\max(B-\delta,B/(1+\eta))$. Conversely choose $B-\delta>B_0$ and $(B-\delta)/(1+\eta)>B_0$. The proof uses (1) and the bijective rate parametrization. For compact admissible families of irreducible machines, one can equivalently test whether the fastest choices at any power-maximizing routing hit the hyperplane. For noncompact families a pointwise failure to hit it need not give a strict gap.

For a compact convex log-time set, test a time budget $T\le b$ by minimizing and maximizing $g\cdot z$ there. The zero section is feasible iff the set is nonempty and the interval contains zero. This gives a pair of convex tests without a stationary-information equation. Nonconvex disconnected sets need the actual section. Interpolating between disconnected components would give a false positive.

### 2.1. A finite witness for strict advantage under joint rate constraints

For a compact set of admissible irreducible rates, there is a useful alternative to optimizing on an exact transcendental level set. It also applies when different barriers have to move together. Let $\pi$ be the stationary law and $G_i$ the actual X arrival excess per unit time, so that $\dot I_X=\sum_i G_i\log\pi_i$. Put $\kappa_i$ equal to any fixed upper bound on total rate out of $i$. Choose certified lower bounds $0\le a_i\le\pi_i$, allowing zero. Define
$$
L_M(x)=-\sum_{j=1}^M (1-x)^j/j,\quad
D_M=\sum_i G_i L_M(\pi_i),\quad
e_M=\sum_i\kappa_i(1-a_i)^{M+1}/(M+1).
$$
At stationarity $|G_i|\le\kappa_i\pi_i$ because both the total inflow and outflow are bounded by $\kappa_i\pi_i$. The positive log series tail gives
$x|L_M(x)-\log x|\le (1-x)^{M+1}/(M+1)$ for $0<x\le1$. Thus $|\dot I_X-D_M|\le e_M$ uniformly, including for very small probabilities.

**Finite certificate.** There is a strict positive-power advantage if and only if, for some integer $M$ and positive rational $p_0$, both tests succeed:

* some feasible stationary pair of rates and probabilities gives power $>p_0$,
* no feasible stationary pair gives both power $\ge p_0$ and $|D_M|\le e_M$.

Indeed every true zero-current point passes the polynomial filter. Conversely choose $p_0$ strictly between the two optima in (2). If the second test failed at arbitrarily high degrees, compactness would supply a feasible zero-current limit with power at least $p_0$, a contradiction. In fact the filtered optima converge to the zero benchmark by the same argument, and intersecting successive filters makes the upper bounds monotone. This provides a certificate even for a disconnected design set. At each degree the tests use only polynomial operations in stationary probabilities and rates in addition to the original constraints. With semialgebraic data over the real algebraic numbers they can in principle be decided by real quantifier elimination. This is a one-sided termination guarantee for strict advantage. No efficiency claim is made. Compactness here concerns the actual feasible family, without adjoining reducible machines at will. Sections 4–7 handle a significant noncompact case by a different argument.

## 3. The time cost at fixed branching

Suppose $\ell_i\le u_i\le h_i$, $0<\ell_i\le h_i\le\infty$, independently at fixed routing. Upper escape caps $\kappa_i$ alone give $\ell_i=\nu_i/\kappa_i$. Set $b=g\cdot\log\ell$. For $b=0$ the optimum is unchanged. Otherwise let $D=\{i:b g_i<0\}$. At zero information the least-time choice keeps $u_i=\ell_i$ off $D$, and on $D$ uses
$$
u_i=\min(h_i,\max(\ell_i,\theta |g_i|)),\qquad
\sum_{i\in D}|g_i|\log(u_i/\ell_i)=|b|. \tag{4}
$$
If the left side at all upper endpoints falls short the zero section is empty. Otherwise continuity supplies the common multiplier. The choices of $u$ are unique even if the multiplier is not. To prove this, use nonnegative log increments $\log(u_i/\ell_i)$. Increments of the wrong sign only increase time and the required compensation. Drop those increments and decrease the useful ones continuously to the target. On $D$, minimizing each $u_i-\theta|g_i|\log u_i$ on its interval proves (4) after summation, since the log constraint is then constant.

For example, a small information current can come from small $g$ even when the cost of imposing zero stays large. Equation (3) directly measures this time cost.

## 4. Fully adjustable barriers and couplings under escape caps

Take a finite connected graph with positive rates in both directions of each allowed edge. Write $\bar e$ for the reverse. Work $w_e$ delivered by Y and drive $d_e$ supplied to X are antisymmetric under reversal. The following are the only restrictions:
$$
A_e=d_e-w_e,\qquad
\log(k_e/k_{\bar e})=A_e+E_i-E_j,\qquad
s_i\le\kappa_i=1/c_i,\quad c_i>0. \tag{5}
$$
Here state energies $E_i$ may be chosen, including interaction energies. No common lower bound on rates is imposed. All realizations used below have finite energies and strictly positive allowed rates. The boundary is used only to calculate suprema. Fixing the landscape or tying barriers can change the answer.

Let $F_e=\pi_i k_e$ be stationary one-way fluxes, $r_i=\sum_{e:i\to j} F_e$, $J_e=F_e-F_{\bar e}$, and $G$ the X arrival excess computed with $F$ in place of $q$. The forces on fluxes satisfy
$$
a_e=\log(F_e/F_{\bar e})=A_e+H_i-H_j,\qquad H_i=E_i+\log\pi_i. \tag{6}
$$
Conversely take any positive balanced fluxes satisfying (6) and arbitrary relative residence masses $u_i\ge c_i r_i$. Set $k_e=F_e/u_i$, $E_i=H_i-\log u_i$. The stationary law is $u/\sum u$, power is $\sum F_e w_e/\sum u$, and information current is $G\cdot\log u/\sum u$. In particular changing the masses with $F$ fixed preserves every prescribed work increment and (5), with the indicated energy adjustment.

## 5. Price each productive cycle

Use directed simple cycles $C$, including distinct channels where appropriate. A cycle is productive for the test if $A_C=\sum_{e\in C}A_e>0$ and $W_C=\sum_{e\in C}w_e>0$. Suppose there is at least one. Write $b(a)=1/(e^a-1)$ for $a>0$ and define
$$
T_C=\min_{\alpha_e>0,\ \sum_C\alpha_e=A_C}
\left[\sum_{i\in C}c_i+\sum_{e:i\to j\in C}(c_i+c_j)b(\alpha_e)\right]. \tag{7}
$$
The second sum runs over directed cycle edges. The unique minimizer has
$$
\alpha^C_e=2\operatorname{arsinh}\sqrt{(c_i+c_j)/(4\mu_C)}. \tag{8}
$$
Here the unique $\mu_C>0$ fixes the sum. Indeed $b$ is strictly convex, diverges at zero and has derivative $-1/(4\sinh^2(a/2))$.

Define $F^C$ by placing $1+b(\alpha^C_e)$ forward and $b(\alpha^C_e)$ backward on the cycle, with zero elsewhere. Put $r^C_i=\sum_{e:i\to j} F^C_e$ and $u_i^C=c_i r_i^C$. On the cycle $r^C_i=1+b(\alpha^C_{\rm in})+b(\alpha^C_{\rm out})$. Let $G^C$ be the X arrival excess of $F^C$. Its entries are $+1$ at X-to-Y turns, $-1$ at Y-to-X turns and zero elsewhere.

**Theorem 1.** The unrestricted power supremum under (5) is
$$
B=\max_C W_C/T_C, \tag{9}
$$
over the productive cycles. If none exists, positive output is impossible.

**Upper bound.** Orient every nonzero net current positively. The resulting nonnegative circulation is a positive sum of directed simple cycle currents $j_C$ by successive subtraction of a smallest current on a cycle. On a used edge the forward and reverse fluxes are $J_e(1+b(a_e))$ and $J_e b(a_e)$. All $a_e$ there are positive and sum to $A_C$ on each cycle. Edges with zero net current may cost residence mass but give no output. Hence
$$
1\ge\sum_i c_i r_i
\ge \sum_C j_C\left(\sum_{i\in C} c_i+\sum_{e:i\to j\in C}(c_i+c_j)b(a_e)\right).
$$
Power is $\sum_C j_C W_C$. This proves the upper bound, including nonproductive cycles. The construction below gives the converse.

## 6. The equality case and its realization

Call cycles optimal if they attain (9). A set of optimal cycles is **compatible** if there is a single real vector $H$ on their union such that (6) holds with $a_e=\alpha^C_e$ on every oriented edge of every member. This checks signs, shared edges and any extra loop made by splicing parts of different cycles.

For each compatible set take nonnegative weights $j_C$ with $\sum_C j_C T_C=1$ and form
$$
F=\sum_C j_C F^C,\qquad u=\sum_C j_C u^C,\qquad G=\sum_C j_C G^C.
$$
Use only cycles with positive weights in the support. Define
$$
D(j)=\sum_{i:u_i>0}G_i\log u_i. \tag{10}
$$

**Theorem 2.** Under (5), a strict power advantage exists exactly when **no compatible optimal mixture has $D(j)=0$**. For a unique best cycle it suffices to compare the products of $u^C_i$ over the two types of turns. For ties one can take the minimum and maximum of (10) on each compatible simplex and test whether its interval contains zero. These are finite-dimensional tests. They do not require that the extrema lie at vertices.

**Necessity of the mixture for zero gap.** Suppose zero-current machines approach $B>0$. Pass to a subsequence on which $\pi$ and the stationary fluxes converge, using the caps. For every simple loop the products of forward and backward fluxes differ by the fixed ratio $\exp(A_{\rm loop})$ before taking limits. The polynomial equality of products survives. Any positive edge of the limiting balanced flow lies on a directed positive-flow cycle. This follows by reachability from its target and summing the balance equations over reachable vertices. By the product equality, every reverse on that cycle is also positive. On each remaining connected component the log ratios therefore obey (6), by path integration.

All inequalities in the upper bound must be tight on this limit. Every used vertex saturates its cap, unused vertices have zero mass, and there is no edge carrying only balanced traffic. Every contributing cycle is optimal with the split (8), by strict convexity. Thus the limit is one of the stated compatible mixtures. Information is continuous at this boundary: $|G_i|\le r_i\le \pi_i/c_i$ by balance, and $s|\log s|\to0$ as $s\downarrow0$. Consequently (10) vanishes. This estimate also proves continuity on each simplex. Its continuous image is an interval.

**Realization lemma.** Start with any nonempty union of positive, bidirected, balanced fluxes on a subgraph satisfying (6) there. Set $u_i\ge c_i r_i$ on the support and zero elsewhere. Suppose the total output is positive. We can approximate the pair by positive full-graph fluxes and residence masses satisfying (5)–(6). If $G\cdot\log u=0$ on its support, the approximants can have **exactly** zero information at every step.

To see this, treat each unused vertex as a separate component. Select a tree of connecting edges between components and shift the component constants in $H$ to make each tree force zero. Put preliminary traffic $\epsilon$ in each direction on these tree edges. On every other missing edge put traffic $\epsilon^2\exp(\pm a_e/2)$ with (6). Leave the old fluxes unchanged. This positive array $L$ may be imbalanced. Multiply each row by the positive stationary vector $m$ of the continuous-time generator with off-diagonal rates $L$ (sum channels), normalized to $\max_i m_i=1$. Now $F^\epsilon_e=m_i L_e$ is balanced and (6) holds with potential $H+\log m$.

Every limit of $m$ is constant within each original component since its internal fluxes were balanced and irreducible. Sum stationarity over a component, divide by $\epsilon$ and take the limit. The constants satisfy the zero Laplacian equation on the connecting tree. All are one. Thus $F^\epsilon\to F$. Take $u_i^\epsilon=c_i r_i^\epsilon+(u_i-c_i r_i)$. These are positive, meet the caps, and the information numerator converges by the same continuity bound.

When the limiting numerator vanishes, there are opposite nonzero entries of $G$ on the support. Indeed, summing once per Y edge in any orientation,
$$
0\le\sum_Y J_e a_e=-\sum_e F_e w_e+G\cdot H.
$$
This uses the Y arrival excess $-G$. Positive output implies $G\ne0$, and $\sum G_i=0$. Pick one of two persistent opposite-sign entries $i$ to oppose the residual $b_\epsilon=G^\epsilon\cdot\log u^\epsilon$. Multiply $u_i^\epsilon$ by $\exp(|b_\epsilon/G_i^\epsilon|)$ if needed. This factor tends to one and enforces zero exactly. The rate construction in Section 4 completes the realization.

A single cycle is compatible by its total affinity. Applying the lemma to it proves the lower bound in Theorem 1. A compatible mixture satisfies (6) because all contributions on a shared edge have the same ratio. The lemma at $D=0$ now proves sufficiency for zero gap and completes Theorem 2.

## 7. A sharp factor and its mechanism

When all $c_i$ are equal, each optimal cycle has a uniform force split and constant $u^C$ on its vertices. Thus **$B_0=B$**, even if the graph has many cycles. The approximating couplings can have exactly zero information.

With arbitrary positive $c_i$, take one optimal cycle. Each turn set has the same size $m\ge1$. If the geometric means of its masses at the two turn sets differ, add the larger set's arithmetic mean to each mass on the smaller-geometric-mean side. Here “larger” means the group with larger geometric mean. The resulting geometric mean there exceeds the target. By interpolation, equalization can be achieved with strictly less added mass than the total mass of the other group. This operation is permitted by (5). The resulting time is below $2T_C$, with zero information and unchanged output per revolution. Apply the realization lemma. In all cases
$$
1\le B/B_0<2. \tag{11}
$$
The gain is limited by the time required to remove the imbalance of residence masses at the changes of moving component.

## 8. Exact power frontier on alternating rings

Consider a single $2m$-vertex ring, $m\ge2$, alternating X and Y steps, total affinity $A>0$, work $W>0$ per forward revolution. An example is the cyclic sequence $(i,i)\to(i+1,i)\to(i+1,i+1)$ with indices modulo $m$. Let the inverse caps on vertices with $G^C=\pm1$ be $c_\pm$ respectively. Every net current flows forward, by stationarity and the affinity. Use unit net flux and write $q$ for the signed X information per revolution, so $\dot I_X=q/T$.

Set $K=\coth(A/(4m))$, $z=\exp(q/m)$. Then
$$
P_{\max}(q)=\frac{W}{m K(1+z)\max(c_-,c_+/z)}. \tag{12}
$$
To verify this, at edge force $\alpha_e>0$ write $h_e=\coth(\alpha_e/2)$. The vertex traffic at unit current is $(h_{\rm in}+h_{\rm out})/2$. On each parity group separately the geometric mean of traffics is at least the geometric mean of all $h_e$, by pairing incident edges. This is at least $K$ by convexity of $\log\coth(a/2)$, whose derivative is $-1/\sinh a$. Hence geometric means of masses satisfy $U_\pm\ge c_\pm K$, $U_+/U_-=z$, and $T\ge m(U_++U_-)$. Equal edge forces and masses constant on each group at the minimizing values attain all bounds. Section 4 realizes them with the fixed increments.

In particular $B/B_0=2\max(c_+,c_-)/(c_++c_-)$. This approaches two on a fixed graph. With fixed drive and load and $c_+=3,c_-=1$ it gives exactly $3/2$. No assumption of uniform splitting was made in the zero-current comparison.

## 9. Shared kinetics can remove the factor bound

Take $h\ge1$, $N=2h+1$, indices modulo $N$. Allow $D_i=(i,i)$ and $B_{ij}=(j,i)$ for $j-i=1,\ldots,h$ modulo $N$. For each such ordered pair allow a driven X step from $D_i$ to $B_{ij}$ followed by a loaded Y step to $D_j$, and the two reverses. Each forward X step takes work $d$, each forward Y step delivers $w$, where $d>w>0$. One component always moves at a time. The graph is connected.

The specified design freedom consists of four positive rates shared across routes:
$$
k(D_i,B_{ij})=F/h,\quad k(B_{ij},D_i)=r,\quad
k(B_{ij},D_j)=f,\quad k(D_j,B_{ij})=R/h.
$$
Impose $s=F+R\le\kappa$, $t=f+r\le\kappa$ and $Ff/(Rr)=e^{d-w}$. These are precisely the shared-rate cap and detailed-balance constraints. With $E_D=0$, take $E_B=d-\log(F/(hr))$. This gives the Y ratio too. The interaction energies can vary with design and need not be uniformly bounded as $h$ grows.

The stationary probabilities per state are $t/[N(s+t)]$ on D and $s/[Nh(s+t)]$ on B. Direct substitution gives the total forward net step-pair current and signed information flow
$$
J=\frac{st}{s+t}(p+v-1),\quad
p=F/s,\quad v=f/t,\qquad
P=wJ,\quad \dot I_X=J\log\frac{s}{ht}. \tag{13}
$$
The sum of the two logits of $p,v$ is $d-w$. Their sum minus one is $(e^{d-w}-1)/[(1+e^a)(1+e^{d-w-a})]$ at first logit $a$. This is positive and maximal at equal logits, with value $\tanh((d-w)/4)$. Thus unconstrained optimum clocks have $s=t=\kappa$, while zero information forces $s=ht$ and is optimized at $s=\kappa,t=\kappa/h$. Consequently
$$
\frac{B}{B_0}=\frac{h+1}{2}. \tag{14}
$$
The output stays finite. The zero-current benchmark decreases as the number of equally served branches grows. Free the individual barriers and energies on exactly this graph, keeping all the same work increments and caps, and Section 7 gives ratio one. These contrasting conclusions concern two precisely specified kinetic design sets.

**A certificate with finite positive rate floors.** In (13) set $h=2$, $p=v=3/4$, $1/2\le s,t\le1$ and measure output in units of $w$. The best output is $1/4$, and zero information requires $s=1,t=1/2$, giving $1/6$. The Section 2.1 certificate also works without imposing the log equation. For $J\ge1/5$ we have $5st\ge2(s+t)$, hence $s/(2t)\le (5s-2)/4\le3/4$. Thus $\dot I_X\le-1/20$ by $\log u\le u-1$. There are fifteen states, $\pi_i\ge1/30$ and $\kappa_i=1$. With $M=79$, $2e_M=30(29/30)^{80}/80<1/20$, excluding every such machine from the polynomial filter. The threshold $p_0=1/5$ separates the optima.

## 10. Scope

This is a finite-network answer to the comparative question in [Leighton and Sivak, Section IV](https://arxiv.org/abs/2406.10355). The information current in (1) is the partial mutual-information derivative of [Horowitz and Esposito](https://arxiv.org/abs/1402.3276). The current decomposition in Section 5 is standard, see [Pietzonka, Barato and Seifert](https://arxiv.org/abs/1605.07542). The [literature comparison and checks](review.md) distinguish these ingredients from the design tests above. The results make no claim about a bath with two different temperatures, a continuous diffusion, a model with simultaneous jumps, or arbitrary hidden memory in waiting times.
