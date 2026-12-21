# The entropy cost of approaching static quadratic transport on a graph

## 1. Statement and conventions

Keep the protocols of [Liu, #1048](https://github.com/OpenRSI-Foundation/physics-commons/issues/1048) on a nontrivial finite connected undirected simple graph. Edges have fixed positive lengths $\ell_e$ with minimum $b$, $d$ is the shortest-path metric, $p\ne q$ are positive probability vectors, and the duration is fixed and positive. Rates are deterministic, piecewise continuous, positive and bounded above and away from zero on every edge for each protocol. They may vary freely across protocols. The state variable is the current vertex. Require exact endpoint laws and instantaneous detailed balance with some positive, possibly time-dependent law. All logarithms are natural.

Let $S$ be the total distance travelled, $N$ the jump count and $A=\mathbb E N$. At time $t$ let $u$ be the law and $f_{ij}=u_i k_{ij}$ the one-way flux. On an oriented representative of an edge write $f,g$ for the two fluxes, $F=\log(f/g)$, $m=(f-g)/F$ with continuous extension. Put
$$
 \Sigma_e=\int m F^2,\quad M_e=\int m,\quad
 \Sigma=\sum_e\Sigma_e,\quad
 B=\sum_e\ell_e M_e G(\Sigma_e/M_e),
 \qquad G(z)=\sqrt z\coth(\sqrt z/2),\quad G(0)=2.
$$
Consider both costs from #1048,
$$
 C_1=\mathbb E S^2,\qquad C_2=\operatorname{Var}S+B^2 .
$$
Let $W=\min_{\pi\in\Pi(p,q)}\sum\pi_{ij}d(i,j)^2$. Let $h(i,j)$ be the fewest hops on a shortest path from $i$ to $j$. Define
$$
 H=\min_{\pi:\ \sum\pi_{ij}d(i,j)^2=W,\ \pi\in\Pi(p,q)}
                 \sum\pi_{ij}h(i,j)>0,\qquad D_i=(C_i-W)/b^2.
$$

**Theorem.** For either cost,
$$
 \inf_{D_i\le x}\Sigma=H\log(1/x)+O(1)\quad(x\downarrow0).
$$
Equivalently, under an entropy budget $B_0\to\infty$ the infimum of $D_i$ is $\Theta(\exp(-B_0/H))$. Under an edgewise bound $|F|\le L$ on the **flux** force the infimum is $\Theta(e^{-L})$. No fixed finite budget gives zero infimal excess. Constants can depend on the fixed data. Both lower bounds hold even without reversibility. This is a resource refinement of a known variational identity.

For $p=q$, small equilibrium rates suffice with zero entropy, so the inverse formula with $1/H$ is excluded. No cost of changing the energy landscape is included.

## 2. Necessary dissipation from consecutive reversals

The jump compensator and Jensen give $\mathbb ES\le B$, since $f+g=mG(F^2)$ and $G$ is increasing and concave. Indeed the partial fraction expansion of coth gives $G(z)=2+4\sum_{k\ge1}z/(z+4\pi^2 k^2)$. Thus $D_2\ge D_1\ge0$ by the endpoint coupling. Write $D=D_1$.

On one trajectory let $J$ count consecutive jump pairs across an edge and straight back. At least $J/2$ disjoint pairs can be erased greedily. Thus $S-d(X_0,X_T)\ge bJ$, and if $J>0$ then $S\ge2b$. Consequently $2\mathbb E J\le D$.

Let $r_{ij}(t)$ be the probability conditional on $X_t=i$ of the event that a jump has occurred and the last jump was from $j$. Write $I_i=\sum_j f_{ji}$ and $O_i=\sum_j f_{ij}$. Markov control gives
$$
 (u_i r_{ij})'=f_{ji}-r_{ij}O_i,\qquad u_i r'_{ij}=f_{ji}-r_{ij}I_i,
 \qquad \sum_{i\to j}\int f_{ij}r_{ij}=\mathbb E J .
$$
Here and below the arrow sum includes both orientations. For $s>0$ put $\psi(v)=s(1-e^{-v/s})$. Then
$$
 (u_i\psi(r_{ij}))'=f_{ji} e^{-r_{ij}/s}
        +I_i(\psi-r_{ij}\psi')-O_i\psi .
$$
The middle term is nonnegative by concavity. The initial term is zero, the terminal sum is at most $s d_*$ for maximum degree $d_*$, and the summed outflow term is bounded by $s d_*A$. In particular
$$
 \sum_{i\to j}\int f_{ji} e^{-r_{ij}/s}\le s d_*(1+A).
$$
Apply the log-sum inequality to the measure with densities $f_{ij}$ and the tilted reverse densities on the left. The resulting relative log integral is $\Sigma+\mathbb E J/s$. Thus
$$
 \Sigma\ge A\log\frac{A}{s d_*(1+A)}-\frac{D}{2s}. \tag{1}
$$

We have $\mathrm{TV}(p,q)\le A\le\sqrt{W/b^2+D}$. If $D=0$, send $s$ to zero. For $D\le x\le1$ take $s=x$. The right side is at least $A\log(1/x)-O(1)$. To identify its coefficient, consider the finite polytope of laws on simple paths (including singletons) with the prescribed marginals. Minimizing mean squared length and then mean hop count gives $(W,H)$. Comparing finitely many vertices gives a finite $\lambda\ge0$ such that the minimum of mean hop count plus $\lambda$ times mean squared length equals $H+\lambda W$. Erasing cycles in any trajectory reduces both quantities, so $A\ge H-\lambda b^2D$. This proves the entropy lower bound. If $|F|\le L$, then $\Sigma\le LA$. Divide (1) by $A\ge\mathrm{TV}(p,q)>0$ with $s=D$ to get $D\ge c e^{-L}$ for $0<D\le1$. This argument also rules out arbitrarily small excess at any fixed entropy budget.

## 3. A recovery family with common principal force

We adapt the routing and harmonic construction of [#1048, sections 1 and 2](https://github.com/KangqiaoLiu/physics-commons-solutions/blob/f46f7ebf9d3289b14e843a23417c071b4c4ed897/PC-3070/submission/proof.md) and the quantitative reserve and rare-jump estimates in [Zhang and Cui, #1706](https://github.com/OpenRSI-Foundation/physics-commons/issues/1706). Two choices are essential here. Minimize hops *within* the quadratic optimum, and use the same force drop on every principal edge, independent of length.

Choose one such optimal plan and one hop-minimal geodesic per atom. Use optimal source and destination prices $\alpha,\beta$ with $\alpha_x+\beta_y\le d(x,y)^2$ and equality on the plan. Order whole routes by increasing $\alpha_x$. At each step transfer the route mass as a fraction of the entire current population at its tail. An ideal transfer is a directed stochastic update. A diagonal route books a delivery without a jump.

For clarity, at departure from $v$ on $x\to y$, let prefix and remaining lengths be $a,c$ with $c>0$. If $a>0$, original mass at $v$ was already processed, since $\alpha_v\le c^2-\beta_y<\alpha_x$. An earlier delivery $z\to v$ of length $a'$ obeys $(a')^2=\alpha_z+\beta_v\le\alpha_x+\beta_v\le a^2$. Swapping equal portions of the two destinations cannot improve the cost, so $(a+c)^2+(a')^2\le a^2+(a'+c)^2$, whence $a\le a'$. All mass at departure has the right accumulated length by induction. In detail, between routes one can book each population as unsent starts and completed deliveries. The incoming amount at an intermediate vertex suffices for the next pulse, and interchanging portions of equal length preserves the length histogram. Thus the ideal protocol ends at $q$ with squared cost $W$. Its pulse masses sum to $H$.

Put $\epsilon=e^{-L}$ with $L$ large. First execute the prescribed transfers scaled by $1-\epsilon$ against a background $\epsilon p$, ending at $(1-\epsilon)q+\epsilon p$. Then repeat them scaled by $\epsilon$ against background $(1-\epsilon)q$. These backgrounds describe marginals only. The physical rates act on all particles alike. Every coordinate of the prescribed law $v$ stays above $c_0\epsilon$ for some fixed $c_0>0$. Total prescribed transferred mass remains exactly $H$.

On a pulse from $i$ to $j$ prescribe $v$ linear in time with current $J_0>0$ integrating to the scaled mass. Give each pulse the same duration. On the graph without $ij$ put $h_i=1,h_j=0$, extending harmonically with unit conductances. Every component meets a prescribed vertex, including for a bridge, and $0\le h\le1$. Write $C=\sum_{a\sim i,a\ne j}(1-h_a)$ and $z=\epsilon/(1-\epsilon)$. Set
$$
 w_a=z+h_a,\qquad c_{ij}=J_0(1-\epsilon^3 C),\qquad
 c_{ab}=J_0\epsilon^3\text{ on all other edges},\qquad
 k_{ab}=c_{ab} w_a/v_a
$$
with symmetric conductances. The rates are positive and reversible with weights proportional to $v_a/w_a$. The current at law $v$ is $c_{ab}(h_a-h_b)$. Its divergence is exactly $J_0$ at $i$, $-J_0$ at $j$ and zero elsewhere, so the master equation realizes $v$. This gives the required endpoints. All forces have magnitude at most $L$, with equality on the principal edge. Summing current times log-potential difference by parts gives **exactly**
$$
 \dot\Sigma=J_0(\log w_i-\log w_j)=J_0 L,\qquad \Sigma=H L. \tag{2}
$$

## 4. Both costs have excess of order at most epsilon

Use a reference chain with only the forward pulse rate $J_0/v_i$. It also has law $v$. In the first stage, when unscaled ideal tail mass is $r>0$ and original transfer mass is $m_0$, the reference probability of moving is $(1-\epsilon)m_0/((1-\epsilon)r+\epsilon p_i)=m_0/r+O(\epsilon)$. There are finitely many such fixed pulses. Couple the two splitting schemes successively to get disagreement probability $O(\epsilon)$. The second stage has expected reference count $\epsilon H$. Both reference and ideal counts are bounded by the number $P$ of pulses.

Couple the actual and reference chains at common rates until their first disagreement. Its probability is bounded by the integral of the rate differences weighted by $v$, since still-coupled mass at any site is at most $v_a$. The principal forward flux differs from $J_0$ by $O(\epsilon J_0)$, reverse flux is $O(\epsilon J_0)$, and all side fluxes are $O(\epsilon^3 J_0)$. The integral is $O(\epsilon)$.

Let $R$ count reverse and side jumps of the actual chain. Then $\mathbb ER=O(\epsilon)$. Its maximal statewise intensity has integral bounded independently of $\epsilon$ by the lower bound on $v$ and the flux estimates. Conditional on its first occurrence, the remaining count is dominated by a Poisson variable of bounded mean by thinning. Thus $\mathbb E R^2=O(\epsilon)$. Every repeat forward jump in a pulse requires an intervening exceptional jump. Hence $N\le P+2R$. On the mismatch event, squared length is bounded by a constant times $P^2+R^2$, yielding $C_1-W=O(\epsilon)$.

Finally $0\le \Sigma_e/M_e\le L^2$. In $M_e G(L^2)$ the principal intervals contribute exactly their traffic, since $|F|=L$ there. The side intervals have integrated mobility $O(\epsilon^3)$ because the logarithmic mean is bounded by the larger flux. By monotonicity and Jensen,
$$
 0\le B-\mathbb E S\le O(\epsilon^3)G(L^2)=O(L\epsilon^3).
$$
Thus $C_2-W=O(\epsilon)$ as well. Taking $\epsilon$ a sufficiently small fixed multiple of $x$ proves the upper estimate by (2). Inverting the two inequalities gives the budget claim. No entropy minimizing protocol at an exactly prescribed nonzero error is asserted.
