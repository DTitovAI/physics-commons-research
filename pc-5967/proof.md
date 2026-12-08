# When spin memory defeats a diagonal photonic XZZX link

Denis Titov (DTitovAI), Independent researcher · 8 December 2026  
Research contribution to [PC-5967](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5967) · [Scope and sources](README.md)

## 1. Model and result

This is an analytic threshold for a specified biased-noise memory. Its costly idealizations are reliable optical storage, ideal deterministic Bell projections, fresh independent sources across lines and rounds, and noiseless syndrome extraction. The noisy locations are on the sequential spin emitters. There is no conditioning on the success of an entire array of probabilistic projections.

Take an even $d\ge4$, an integer $T\ge1$, and a $d$ by $d$ periodic XZZX memory, with $T$ successive encoded teleportation layers. In each layer a separate spin module supplies a sequence of $d$ two-photon Bell graph states (up to local Clifford gates) along each periodic diagonal. Choose a start and read the sites in their open time order. A diagonal wraps in space, with no extra transition in the noise law from its last to its first site.

At location $i$ on one line the phase fault bit is $x_i$. It starts with law $\pi=(q,p)$, $q=1-p$, and follows

$$
P_i(s,t)=(1-u_i){\bf1}_{s=t}+u_i\pi_t,\qquad 0\le u_i\le1,\quad i=1,\ldots,d-1.
$$

All lines and rounds have the same known schedule and independent noise histories. Both the rate $p$ and schedule can vary with $d$. With waiting times $\Delta_i$ and bath correlation time $\tau$, use $u_i=1-e^{-\Delta_i/\tau}$. The covariance of faults $i<j$ is $pq\prod_{k=i}^{j-1}(1-u_k)$. An active reset which refreshes the hidden noise state sets $u_i=1$. If it refreshes with probability $s_i$, independently, use $1-u_i=(1-s_i)e^{-\Delta_i/\tau}$. Repreparing the spin alone need not refresh its environment. Only the schedule is known to the decoder, not the random refresh events.

Write $P(x)=\pi_{x_1}\prod_i P_i(x_i,x_{i+1})$, let $\bar x$ be the bitwise complement, and define

$$
e=\tfrac12\sum_x\min(P(x),P(\bar x)),\qquad
c=2\sqrt{pq},\quad
\rho(u)=\sqrt{(1-pu)(1-qu)}+\sqrt{pq}\,u,
$$
$$
I=-\log c-\sum_{i=1}^{d-1}\log\rho(u_i).
$$

**Theorem.** The minimum probability of a residual nonidentity logical Pauli under syndrome-based maximum-likelihood recovery is

$$
F_{d,T}=1-\left[\frac{1+(1-2e)^{dT/2}}{2}\right]^2. \tag{1}
$$

For any fixed $0<\epsilon<1/2$, uniformly in $\epsilon\le p\le1/2$, $d,T$ and every schedule, there are positive comparison constants depending only on $\epsilon$ such that

$$
e\asymp_\epsilon\frac{\exp(-I)}{\sqrt{1+I}}. \tag{2}
$$

In particular, as $d$ tends to infinity (with $T$ allowed to grow), put

$$
W= I+\tfrac12\log(1+I)-\log(dT).
$$

Then $F_{d,T}\to0$ **if and only if** $W\to+\infty$. For $W\to-\infty$ the failure tends to $3/4$. Bounded $W$ keeps it bounded away from both endpoints. This is an asymptotic suppression criterion. It does not promise a monotone finite-size curve.

## 2. Propagation and the two logical parities

At each cycle prepare the emitter in $|+\rangle$ and the two photons in $|00\rangle$. Apply two spin-controlled NOTs onto the successive photons. Insert $Z^{x_i}$ on the spin between the gates. Measure the spin in the $X$ basis and apply the corresponding $Z$ frame update to photon one. Before readout the joint state is $(|000\rangle+(-1)^{x_i}|111\rangle)/\sqrt2$. The spin outcome is a fair bit and the corrected resource is $(|00\rangle+(-1)^{x_i}|11\rangle)/\sqrt2$. Bell-fusing the data photon with the first half, followed by the usual Pauli correction, transfers $Z^{x_i}$ to the second half up to a global phase. Every Bell outcome has input-independent probability $1/4$, even for reference-entangled data and conditional on the whole fault string. The spin and fusion records give no extra fault information. The full outgoing Pauli distribution is the product of the above line laws, with correlations within each line intact.

On the output block read the commuting face checks

$$
S_{i,j}=X_{i,j}Z_{i+1,j}X_{i+1,j+1}Z_{i,j+1}
$$

with indices modulo $d$. An explicit ideal fusion implementation uses the local Clifford circuit for these checks: prepare one $|+\rangle$ control per face, apply its four controlled Paulis, finish each face before starting another that overlaps it, then read the controls in $X$. Disjoint faces can run in parallel by four-coloring the lower-left corners. Each controlled Pauli can in turn be teleported by Bell projections into the two input ports of its ideal four-qubit Choi resource, obtained by applying that gate to one half of each of two Bell pairs. Clifford corrections are tracked. These auxiliary resources and measurements are ideal by assumption. This realizes the stated projective measurement without reading out the encoded data. The noisy resources occur once per data site per layer. Frames from successive perfect syndromes can be subtracted, so each layer gives its own error syndrome.

Applying Hadamards on one checkerboard sublattice turns the checks into alternating all-$X$ and all-$Z$ faces of a toric code. Its primal and dual edges step by $(\pm1,\pm1)$ between same-color face centers on the cover. Any winding path takes at least $d$ steps, and a straight diagonal realizes $d$. The two checkerboard relations give two encoded qubits.

A phase syndrome is $x_{i,j}\oplus x_{i+1,j+1}$. Thus one learns every line word up to complement. Write $D_r$ for the full diagonal $Z$ string on $i-j=r$. A product of checks is purely $Z$ only when the selection bits of faces are constant along each diagonal, by cancellation at the two $X$ corners. A full face diagonal at $r$ contributes $D_{r-1}D_{r+1}$. These generate exactly the vectors of even parity separately on even and odd line indices, since steps of two connect each parity class. There are precisely two remaining logical ambiguity bits.

Given the syndrome, different lines and times remain independent because each observation constrains a single word. The posterior bias of each logical parity equals the product of its component posterior biases. Its optimal guess is the parity of the more likely words. The two classes are independent. The mean absolute posterior bias of one component is $1-2e$, by summing the greater and lesser masses in each complementary pair. Each logical parity has $dT/2$ factors. This proves (1), including ties. Equivalently the best entanglement fidelity for this Pauli mixture is the largest conditional class probability averaged over syndromes. For any recovery with Kraus matrices $K_j$ on the decoded logical space of dimension $D$, the fidelities against distinct logical Paulis $L$ sum to at most one by orthogonality, since $\sum_{L,j}|\operatorname{tr}(K_j L)|^2/D^2=1$ for a complete Pauli basis. A most likely Pauli correction attains the bound.

## 3. The exact change of probability law

Use spins $z_i=1-2x_i$, $h=\log(q/p)$, and $j_i=\log((1-pu_i)/(1-qu_i))$. On common support, direct division of the four transition entries yields

$$
L=\log\frac{P(x)}{P(\bar x)}
=\frac h2(z_1+z_d)+\sum_i\frac{j_i}2(z_i+z_{i+1}).\tag{3}
$$

In particular, inter-block boundaries change the correct weights even at fixed marginal rate. At $u=0$ impossible transitions are omitted for both words.

The matrix of geometric means of complementary transition entries has identical diagonal entries $\sqrt{(1-pu_i)(1-qu_i)}$ and identical off-diagonals $\sqrt{pq}\,u_i$. Its row sum is $\rho(u_i)$. Thus the affinity of the path laws is $e^{-I}$. The normalized geometric mean law $Q$ starts with a fair spin and independently at edge $i$ refreshes to a fresh fair spin with probability

$$
r_i=c\,u_i/\rho(u_i).
$$

This is a representation of the tilted law, not a record supplied to the decoder. In particular $0\le r_i\le1$ since the diagonal is at least the off-diagonal. Exactly,

$$
e=\tfrac12 e^{-I}\mathbb E_Q e^{-|L|/2}. \tag{4}
$$

The last expectation matters at the critical scale. An affinity upper bound alone does not give the logarithmic correction.

## 4. Uniform control of the prefactor

Throughout, comparison constants may depend on $\epsilon$ only. Put $a=1-2p$, $M=1+\sum_i u_i$. The case $a=0$ gives $e=1/2$ immediately. For $a>0$,

$$
h\asymp a,\qquad j_i\asymp a u_i,\qquad r_i\asymp u_i,\qquad I\asymp a^2 M. \tag{5}
$$

The first two estimates follow by integrating $1/t$ on subintervals of $[\epsilon,1]$. For the last use $1-c=a^2/(1+c)$ and

$$
1-\rho(u)=\tfrac12(\sqrt{1-pu}-\sqrt{1-qu})^2+
\tfrac12 u(\sqrt q-\sqrt p)^2.
$$

Also $\rho(u)\ge c$ by retaining the $u\sqrt{pq}$ contribution from both entries plus $1-u$ from the diagonal (Cauchy–Schwarz). Logs are comparable to their deficits on this compact interval.

Condition on the independent refresh indicators under $Q$. The resulting $K$ constant-spin pieces have independent fair signs $\xi_b$, even when two successive signs happen to agree. Equation (3) is $L=\sum_b w_b\xi_b$ with nonnegative weights. Write $S=\sum_b w_b$, $V=\sum_b w_b^2$, $H=\sum_b w_b^3$. Then

$$
S=h+\sum_i j_i\asymp aM,\qquad
\mathbb E V\le C a^2 M,\qquad \mathbb E H\le C a^3 M. \tag{6}
$$

Indeed, conditional on a piece starting at a specified site, let $Y$ be the sum of $u_i$ over interior edges before the next refresh. To have $Y\ge t>0$ all edges up to the first deterministic cumulative sum at least $t$ must fail to refresh. This has probability at most $\exp(-c_0t)$ by (5), or zero if the end comes first. The weight is at most $Ca(1+Y)$ including both boundary contributions. Sum the conditional second and third moments against the start probabilities, which sum to $1+\sum_i r_i\le CM$. This proves (6) for arbitrary unequal schedules.

Since $K$ is one plus a sum of independent indicators, $\mathbb E \exp K\le\exp(1+(\exp(1)-1)\sum r_i)$. On an event $G$ of probability at least $1-\exp(-M)$ we have $K\le C_1M$ and $V\ge S^2/K\ge c_1 a^2 M$. Conditional on the indicators, the [Berry–Esseen bound for independent summands, Theorem 0.1](https://arxiv.org/pdf/2602.06234) bounds the uniform CDF error against $N(0,V)$ by $C H/V^{3/2}$. Averaged on $G$, this error is at most $C'/\sqrt M$ by (6).

For the upper bound, on $G$ each interval of length one has conditional probability at most $C/\sqrt{a^2M}$ plus twice the CDF error. Partition both half-lines into such intervals and weight by the summable exponential envelope. The exceptional event costs at most $e^{-M}$. Together with the trivial bound one this gives $O((1+a^2M)^{-1/2})$.

For the lower bound, intersect $G$ with $V\le C_2a^2M$. By (6) this intersection has probability at least $1/2$ for large $M$ with fixed sufficiently large $C_2$. If $a^2M\ge R^2$, the Gaussian mass of $[-R,R]$ there is at least $c_2 R/\sqrt{a^2M}$, where $c_2$ is independent of $R$ (use the upper variance bound and $R/\sqrt{a^2M}\le1$). After averaging, the error is at most $2C'/\sqrt M$. Choose $R$ a sufficiently large fixed constant so the Gaussian term dominates even at $a=1$. Multiplying by $\exp(-R/2)$ proves the required lower bound. For bounded $a^2M$, Jensen and $\mathbb E_Q L^2=\mathbb E V\le Ca^2 M$ give a positive constant directly. This proves (2) via (4)–(5).

Finally $dT e\asymp_\epsilon e^{-W}$. In (1), $(1-2e)^{dT/2}$ tends to one exactly when $dT e\to0$, and tends to zero when $dT e\to\infty$. If $dT e$ stays between two positive constants then $e\to0$ and the power stays strictly between the endpoints. This completes the proof.

## 5. Timing, reset rate and model comparisons

For fixed $p<1/2$ with $p>0$, $B$ independent blocks per line (including the initial one), and within-block refresh $u$,

$$
I=B\log(1/c)+(d-B)[-\log\rho(u)]. \tag{7}
$$

This formula depends on the number of hard resets. The exact finite failure can also depend on their positions. For iid errors $u=1$, $I=d\log(1/c)$, recovering the familiar asymptotic $1/2$ threshold for fixed rates and polynomial storage times. The same fixed-rate threshold holds for any fixed positive refresh. In contrast, a single frozen spin environment with $u=0$ gives $e=p$ for all $d$.

With $T=d$, $u=\lambda\log d/d$ and $B=\beta\log d+O(1)$, fixed $p$ and natural logarithms, Taylor expansion gives

$$
I=\left[\beta\log(1/c)+\frac{1-c}{2}\lambda\right]\log d+O(1).
$$

The failure vanishes for bracket at least 2, **including equality**, and tends to $3/4$ below 2. For example at $p=0.1$ with $B=1$, $\lambda=10$ is the dividing value. At the finer scale, $I=2\log d-\tfrac12\log\log d+O(1)$ keeps failure bounded away from both extremes. A finite-distance curve can rise before it falls, including at the leading-order threshold.

At fixed total waiting time and fixed hard reset boundaries, among the other gaps equal time per gap maximizes $I$. In fact, for $v=\Delta/\tau$,

$$
-\log\rho(1-e^{-v})=v/2-\operatorname{asinh}(c\sinh(v/2)).
$$

The second derivative is $-c(1-c^2)\sinh(v/2)/(4(1+c^2\sinh^2(v/2))^{3/2})$. Apply concavity to the free gaps. This optimizes the information and therefore the vanishing-error criterion, without claiming a finite-distance optimum of (1).

## 6. What the decoder gains

Let $p=0.1$ and take one perfectly correlated block of length $d-k+1>d/2$, then $k-1$ singletons separated by complete refreshes. For odd $k$, ML votes on the $k$ independent representatives. Its row error is $\Pr[\mathrm{Bin}(k,p)>k/2]$. A decoder assuming iid faults gives the long block the majority, hence row error $p$. Both use the same syndromes.

For $d=T=100,k=25$, the ML row error is exactly $101302135011629041/625000000000000000000000$. The memory failure from (1) is about $0.0016188659$ versus $1-[(1+0.8^{5000})/2]^2$ for the iid decoder. The latter rounds to $0.75$.

The asymptotic separation persists with nonzero within-block refresh. Put $u=1/d$ there and let $k$ be an odd integer within two of $5\log d$, with $T=d$. One can always decode using just the first site and the singletons since the syndrome fixes each selected bit up to the same complement. That decoder has row error at most $c^k/2$ by affinity, and $5\log(1/c)>2$. ML does at least as well. By contrast the blind majority has row error at least $p(1-1/d)^{d-k}$ by the event of no refresh and a faulty long block. Its error is also bounded away from one by the analogous event starting with the correct bit. With independent fair tie breaks the parity formula still applies, and its memory failure tends to $3/4$.

These comparisons isolate the information gained from correlations. They do not estimate a loss threshold, a general circuit-level threshold, or a rate for a specific laboratory emitter.
