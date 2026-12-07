# Postselection in a two-layer monitored chain

## Claims and scope

Use the open chain in [PC-90011, proposal #300](https://github.com/OpenRSI-Foundation/physics-commons/issues/300). Each of $L$ steps on $L$ qubits consists of independent Haar gates on odd bonds, then even bonds, then independent $Z$ measurements with probability $p$ per site. Initially the state is a product of zeros. The even length $L$ tends to infinity. A circuit $\mathcal C$ fixes gates and locations for all preparations. Denote by $p_m$ the conditional Born record probabilities, by $\rho_m$ the pure trajectories and by $\bar\rho$ their average. The two parties are the two spatial halves. All logarithms are natural.

Write $E(\rho)=\ln\min\{\operatorname{Tr}X:X\succeq\rho,\ X^{T_B}\succeq0\}$. A trajectory is good if $E(\rho_m)\ge E(\bar\rho)+rL$. Admissibility means their total Born probability is at least $1/2$ with probability tending to one over circuits. The optimal acceptance probability $P_L^*$ allows arbitrary record-dependent acceptance, discards the record, and requires the accepted mixture to meet that same target. Write $q=1-p$.

**Theorem.** For every fixed $0<p<1$ there are computable constants $\gamma_k(p)$ for integer $k\ge1$ with

$$
0\le\gamma_{k+1}(p)<\gamma_k(p),\qquad
\gamma_1(p)=\frac{2q(1+p)^2}{1+3p+p^2+p^3}<2q.
$$

Every admissible pair satisfies $r<\gamma_k(p)\ln 2/4$ for **each** fixed $k$. At $p=1/2$ we obtain $\gamma_2=3144738/4460503$, replacing the proposal's necessary condition $r<\ln 2/4$ by

$$r<\frac{3144738}{4460503}\frac{\ln 2}{4}.$$

Moreover put $a=(2p+p^2)/5$. For every admissible pair and each $\epsilon>0$,

$$
\Pr_{\mathcal C}\left\{rL\le-\ln P_L^*\le
 \left[p\ln2-\frac{p(2a+a^2)}{30}+\epsilon\right]L^2\right\}\longrightarrow1.
$$

The original quadratic coefficient was $p\ln2$. At $p=1/2$ the saving is $3/320$. No admissible pair is assumed to exist in deriving the exclusion bounds. The results leave existence, the optimal order of the cost, and the possibility of a linear log cost open.

## 1. A strip of the final circuit

For a fixed nonzero record, every measured wire splits into a bra and a ket. Its dimension across a cut is one. Every other wire costs one binary index. Label tensors 0 on the exterior and 1 on the side of the chosen output half. A contracted network with $b$ crossing binary indices has Schmidt rank at most $2^b$, by expanding the index sum. This is only an upper bound. For Schmidt rank $R$, the sum of the $R$ paired product projectors in the Schmidt basis is PPT, has trace $R$ and dominates the pure state. Thus $E(\rho_m)\le b\ln2$. Also $E(\bar\rho)\ge0$.

Keep the last $k$ entire steps in one output half. Put the older circuit and the other half on side 0. In spatial cell $i$ of step $h$ use a vertex $F_i^h$ for the gate on $(2i-1,2i)$ and $G_i^h$ for the gate on $(2i,2i+1)$. The strip has the following undirected edges. The cost of any edge is its capacity times the indicator of unlike labels.

* Within step $h$, $F_i^h$ joins both $G_i^h$ and $G_{i-1}^h$ with capacity one.
* Between steps, $G_i^h$ joins $F_i^{h+1}$ and $F_{i+1}^{h+1}$ with independent Bernoulli($q$) capacities, from the measurements on the two outgoing sites.
* Two input wires join $F_i^1$ to label 0, and two output wires join $G_i^k$ to label 1. Their capacities are also independent Bernoulli($q$), including those at the input because step $L-k$ ends with measurements. All these random capacities refer to different site-time pairs.

Take $n$ consecutive complete cells, omit the two lateral boundaries and minimize the cost over all labels. Write $B_{k,n}$ for the answer. In the physical half one can take $n=L/4+O(1)$ cells away from the open ends and the center, fixing omitted gates to side 0. Restoring omitted edges and output legs costs at most $O(k)$, since only a bounded number per layer touch either side. The Schmidt bound is uniform over the records and gate values.

Let $b_n=\mathbb E B_{k,n}$. Splitting after $n$ cells removes at most $2k-1$ unit-capacity edges. Thus
$b_n+b_m\le b_{n+m}\le b_n+b_m+2k-1$.
Tiling by equal blocks (and then taking the block size to infinity) gives a limit $\gamma_k=\lim b_n/n$ and
$b_n/n\le\gamma_k\le(b_n+2k-1)/n$. These finite bounds already give an approximation procedure. Changing a single independent capacity changes the optimum by at most one. Revealing the $O(kn)$ capacities successively gives a martingale with bounded differences and variance $O(kn)$. Hence $B_{k,n}/n\to\gamma_k$ in probability for fixed $k$. In particular admissibility requires $r\le\gamma_k\ln2/4$. In fact the same ceiling applies to **every accepted mixture**. Average the trajectory PPT majorants with the conditional weights of the accepted records. This is feasible for the mixture, and its trace is at most the same uniform bound. Thus if $r>\gamma_k\ln2/4$, with high probability $P_L^*=0$. Section 2 also rules out equality for any fixed strip height.

## 2. Strict improvement with depth

Couple a strip of height $k$ to one with one additional step **below** it. The old cut extends at the same cost by assigning all new vertices label 0. Partition the width into blocks of $m=4k+3$ cells. Consider the following local location event in one block.

* Both input sites of every new $F$ are measured immediately before the additional step.
* For each of the $m$ even sites the wire after each of the $k+1$ steps is unmeasured, including the final output.

It has probability $\pi=p^{2m}q^{(k+1)m}>0$. In the old cut each even site carries a path from the old bottom terminal to the top terminal through the same cell, along edges of capacity one. These $m$ paths are edge-disjoint. They contributed at least $m$ to the extended cut. Change every vertex of the block in all $k+1$ steps to label 1. The new bottom contributes zero, and all the internal edges and top edges contribute zero. At most $2(k+1)+2k=4k+2$ lateral edges can now cost anything. Thus the saving is at least one. Doing this for all successful blocks still saves at least one per success, since the old path sets are disjoint and charging both sides of a shared boundary only overestimates the new cost.

Take expectations, divide by the width and pass to the limit. This gives $\gamma_{k+1}\le\gamma_k-\pi/m$. Applying the necessary condition at $k+1$ makes the condition at $k$ strict without a fluctuation assumption. This argument compares upper bounds on rank. It gives no matching lower bound on entanglement.

## 3. Computing the cut coefficients

For $k=1$ the labels form an alternating path. Let $X,Y$ independently count unmeasured input and output legs of a cell, both binomial $(2,q)$. Keep the two partial minimum costs just before $F$ in the form $(C,C+d)$ for labels 0 and 1. Start with $(0,0)$, hence $d=0$. After $F$ and the edge to $G$, the difference is $e=\min(1,d+X)$ and the first cost stays $C$. After $G$ and the edge to the next $F$ the first cost increases by $\min(Y,1+e)$ and $d'=\max(-1,e-Y)$. This follows by minimizing over the previous label with unit mismatch cost. A free final edge affects the answer by at most one.

On $(-1,0,1)$ the stationary law of $d$ is proportional to $(1,2p/(1+p),p^2)$. Indeed the update to $e$ reverses these three weights, and the second update is its reflection. The event $Y=2$ resets $d'$ to $-1$, so initialization does not change the limiting mean. If the normalized weights are $(u,v,w)$, the mean increment is $2q-2qw-q^2v$, giving the stated $\gamma_1$.

For $k=2$, let $w(a,b)$ be the incoming cost at the two $F$ labels with its minimum subtracted. Let $e,o$ be the independent unmeasured indicators after the first step on the even and odd outgoing wires of $G_i^1$. For the current $G$ labels $c,d$ and next $F$ labels $a',b'$ compute

$$
z(c,d)=\min_{a,b}\{w(a,b)+Xa+Y(1-d)+|a-c|+|b-d|+e|c-b|\},
$$

$$
v(a',b')=\min_{c,d}\{z(c,d)+|c-a'|+|d-b'|+o|c-b'|\}.
$$

Each label is binary. Pay $u=\min v$ and continue with $w'=v-u$. The column variables $(X,Y,e,o)$ are independent between cells. The extra edges to dummy next labels at the right change the final answer by at most three. The update has 16 reachable normalized states starting at zero, as checked by closure in [verify.py](verify.py).

At $p=1/2$ the exact witness in [verification.txt](verification.txt) gives a potential $H$ on these states satisfying, for every reachable $w$,

$$
3144738/4460503 + H(w) = \mathbb E[ u+H(w')\mid w ].
$$

This uses only 36 possible transitions per state, with multiplicities $\binom2X\binom2Y$ out of 64. Summing telescopes and the bounded endpoint terms vanish after division by width. The verifier also checks the finite graph against direct enumeration for one and two columns with free ends. These checks are independent of any claim of rank saturation.

## 4. A record of sufficiently large Born probability

First sample a circuit and then a Born record. Equivalently reveal one step at a time, including its outcomes. Let $\mathcal F_{t-1}$ denote the whole past and let $Z_t$ be minus the logarithm of the conditional probability of the actual outcomes at step $t$, given the past, the new gates and the new locations. Its sum is $-\ln p_m$ by causality. Its conditional mean given the past is the expected joint Shannon entropy of this step. Subadditivity bounds this by the sum of one-site entropies. A site with premeasurement polarization $z=\langle Z\rangle$ contributes at most $\ln2-z^2/2$ when selected, by the binary entropy formula. Selection is independent with probability $p$.

Consider an interior output site, away from the two idle ends of the even-bond layer. The second gate acts on one qubit from each of two distinct first-layer pairs. Let $s_1,s_2$ count the sites measured in those input pairs at step $t-1$ and set $a_j=(2^{s_j}-1)/5$. We claim

$$
\mathbb E[z^2\mid\mathcal F_{t-1}]\ge (a_1+a_2+a_1a_2)/15. \tag{2}
$$

For any nonidentity two-qubit Pauli, conjugation by a Haar gate makes its coefficients in the 15 traceless Paulis have second moments $\delta_{ij}/15$ in the inner product $\operatorname{Tr}(AB)/4$. For two different Pauli strings there is a Pauli conjugation flipping their relative sign, which cancels mixed moments by Haar invariance. All the strings have the same spectrum, so their diagonal moments agree, and their sum is one. Averaging the second gate thus sums squared input Pauli expectations divided by 15. Three single-qubit Paulis on each side give two groups. Each of the three, averaged through its first-layer gate, retains at least $(2^{s_j}-1)/15$ from the nonempty strings of $Z$ on the just-measured sites. These strings have expectation $\pm1$ on the conditional input. The nine two-sided Paulis each retain at least $(2^{s_1}-1)(2^{s_2}-1)/15^2$ by independent first-gate averages. No factorization of the unmeasured input is needed. Adding these contributions proves (2).

For $t\ge2$, the previous locations are independent Bernoulli($p$) across sites under the joint experiment. Thus the two $a_j$ have mean $a$ and are independent for each such pair. The sum over all interior sites and all these steps of the right side of (2), divided by $L^2$, tends in probability to $(2a+a^2)/15$. For example, the spatial sums are bounded by $O(L)$ and independent between location layers, so their total variance is $O(L^3)$. Omit the first step and end sites only from the **saving**.

For the actual record, $\Pr(Z_t>u\mid\mathcal F_{t-1})\le\min(1,2^L e^{-u})$ by counting possible strings for each fixed current gate and location choice. Therefore the conditional second moment is $O(L^2)$, and the sum of the martingale differences $Z_t-\mathbb E[Z_t\mid\mathcal F_{t-1}]$ has variance $O(L^3)$. This proves the stated upper coefficient for the self-information of a joint sample, with any fixed positive slack.

Finally, the conditional Born mass of violations has expectation tending to zero. By Markov's inequality it is below $1/2$ with high probability over **fixed circuits**. On the admissibility event at least one good record survives. Accept just that record, which requires no conditional operation. This proves the upper bound. The proposal's lower bound follows from $P(w)\rho_w\preceq\bar\rho$ by scaling any feasible PPT majorant of $\bar\rho$ by $1/P(w)$. None of the argument selects new gates on repeated preparations.
