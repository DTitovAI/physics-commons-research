# Cooling with equally noisy controllers under a single Hamiltonian norm budget

## 1. Benchmark and results

[PC-1432](https://openrsi.foundation/openrsi-physics/commons/p/PC-001432/) asks for terminal bounds and their best size scaling with identical local systems and baths. We solve this for the following qubit benchmark. There are $N=K+1$ qubits, one plant and $K$ controller copies. Each has the same bare Hamiltonian $\omega |1\rangle\langle1|$, $\omega>0$. The common finite positive temperature gives Gibbs excitation $0<p<1/2$. Start from $\pi^{\otimes N}$, $\pi=\operatorname{diag}(1-p,p)$. In the interaction picture of the bare sum,
$$
 \dot\rho=-i[H(t),\rho]+\sum_{i=1}^N\mathcal L_i\rho,\qquad
 \mathcal L=\Gamma[(1-p)\mathcal D[\sigma_-]+p\mathcal D[\sigma_+]],
 \qquad \mathcal D[L]\rho=L\rho L^\dagger-\tfrac12\{L^\dagger L,\rho\}.
$$
Here $\sigma_-=|0\rangle\langle1|$, $\sigma_+=\sigma_-^\dagger$, $\Gamma>0$. All baths act independently throughout the controls. Rotation back into the laboratory frame preserves the bound and the local dissipators.

Allow any preprogrammed measurable Hermitian $H$ with $\|H(t)\|_{\rm op}\le g$ on the **whole** register. This includes driven many-body couplings and auxiliary gates. No free pulses, measurements, extra pure inputs or resets are supplied. We do not impose spatial locality, circuit complexity or energy conservation on the drive. A high-weight permutation generator costs its actual operator norm. This assumption matters for the size upper bound.

Let $x(t)$ be the plant excitation. Write $\epsilon_K(g,T)=\inf_H x(T)$ at fixed $T>0$. The best terminal ground population is $1-\epsilon_K$. Use $G=g/\Gamma$, $\theta=\Gamma T$ and $c_p=-\log(2\sqrt{p(1-p)})>0$.

**Theorem.** For this benchmark the following hold.

1. For all $K$, no amount of extra memory at fixed $g$ overcomes the two lower bounds
$$
 \epsilon_K\ \ge\ \max\left\{
 2^K p^{K+1} e^{-(K+1)(1-2p)\theta},\
 \frac{9p}{32}\min\left(\theta,\frac1{4(1+G)}\right)\right\}. \tag{1}
$$
2. For $K\ge2$ the attainable improvement at fixed total budget has the uniform order
$$
 p-\epsilon_K=\Theta_p\!\left(\min\{1,\,G^2\min(\theta,1)^2\}\right). \tag{2}
$$
Explicit constants below apply at every horizon. The optimal ground probability is nondecreasing in $K$ by ignoring extra qubits. At fixed positive $G,\theta$ it approaches a limit strictly between $1-p$ and one.
3. If $gT\ge2\pi$ and $n$ is any positive odd integer with $3n\le K$, then
$$
 \epsilon_K\le 3\left(e^{-c_p n}+\frac{3\pi n}{2G}\right)^2+\frac{2\pi}{G}. \tag{3}
$$
Consequently, for fixed $p,\theta$ as $G\to\infty$, **order $\log G$ helpers are necessary and sufficient to attain order $1/G$ terminal error**. For example $G=G_0 K^\alpha$ with any fixed $G_0,\alpha>0$ gives $\epsilon_K=\Theta(K^{-\alpha})$. In particular an extensive total norm permits inverse-size error. This conclusion concerns an increased *total* norm with the same allowed many-body controls. It makes no assertion that a star of bounded two-body gates realizes those controls.

More generally the uniform logarithmic scale for all sizes and budgets is
$$
 \log(1/\epsilon_K)=\Theta_{p,\theta}\!\left(1+\min\{K,\log(1+G)\}\right). \tag{4}
$$
We give finite brackets and matching orders. The optimum constant of the fast-control error and the exact rate of approach to the fixed-budget plateau are not claimed.

## 2. Last heating event and finite register

Let $r=\Gamma p$, $d=\Gamma(1-p)$. For the minimum-eigenvalue estimate, the full propagator is positive and the generator applied to the identity is bounded below by $-N(d-r)I$. The Hamiltonian commutator vanishes on the identity. Thus $p^N e^{-N(d-r)t}I$ is a matrix subsolution, by variation of constants for its difference from $\rho(t)$. Taking the trace against the rank-$2^K$ excited projector gives the first term of (1).

For the second bound, the last **plant** jump matters. The controller can have any number of intervening jumps. In plant block order $0,1$ let $V=H_{10}$, $B=\rho_{10}$. Positivity gives $\|B\|_1\le\sqrt{x(1-x)}$ by factoring the blocks through $\sqrt\rho$ and using Hilbert-Schmidt Cauchy-Schwarz. Hence
$$
 |\dot x-\Gamma(p-x)|\le2g\sqrt{x(1-x)}\le g. \tag{5}
$$
On the last interval of length $\delta=\min(T,1/[4(\Gamma+g)])$, if $x(T)\le1/4$ then $1-x(t)\ge1/2$ throughout.

Remove the two plant jump gains from the generator but keep the negative anticommutators and the entire controller evolution. Its propagator $\mathcal V$ is completely positive and trace nonincreasing, as seen by composing no-jump evolutions with the controller dissipators or expanding in the controller jumps. Duhamel's formula applied just to the two removed gains, dropping the initial and last-downward contributions, gives
$$
 \rho(T)\succeq\int_{T-\delta}^T
   \mathcal V(T,s)\left(r|1\rangle\langle1|\otimes\rho_{00}(s)\right)\,ds . \tag{6}
$$
In particular no survival factor exponential in $K$ occurs in this estimate.

Start this no-plant-jump propagation with a normalized state supported on plant level 1. Write $y(u)$ for its **unnormalized** excitation after elapsed time $u$. The total trace stays at most one. The analogue of (5) gives $\dot y\ge-dy-2g\sqrt y$. Until any first zero,
$$
 (\sqrt y)'\ge-(d/2)\sqrt y-g\ge-(\Gamma+g).
$$
Thus $y\ge9/16$ throughout the window, also excluding a first zero there. Each source in (6) has trace at least $r/2$ if $x(T)\le1/4$. This proves $x(T)\ge9r\delta/32$. If $x(T)>1/4$ this inequality holds immediately. This proves (1) uniformly over all controllers in the class.

## 3. Gain at small control strength

The $10$ block satisfies an inhomogeneous equation with decay $\Gamma/2$, controller dissipation, the two diagonal Hamiltonians on the left and right, and source $-i(V\rho_{00}-\rho_{11}V)$. The source trace norm is at most $g$. Apart from the decay the homogeneous propagator contracts trace norm. Indeed, place the block and its adjoint in a Hermitian off-diagonal matrix of trace norm $2\|B\|_1$. Block-diagonal Hamiltonians and the controller bath preserve that subspace and contract its trace norm. Therefore
$$
 \|B(t)\|_1\le (2g/\Gamma)(1-e^{-\Gamma t/2}).
$$
Integrating the plant population equation with current bounded by $2g\|B(t)\|_1$ yields
$$
 0\le p-\epsilon_K \le \min\{p,4G^2(1-e^{-\theta/2})^2\}. \tag{7}
$$

Conversely put $\Delta=p(1-p)(1-2p)>0$. For $g>0$ leave the register at equilibrium until the last
$s=\min(T,1/\Gamma,\Delta/(4g))$
units of time. Use just two helpers, with $H$ coupling $100$ to $011$ at matrix element $ig$ in the forward direction and $-ig$ in reverse. During the pulse, at elapsed $v$,
$$
 \|\rho(v)-\pi^{\otimes3}\|_1\le 2gv
$$
on the three active sites by Duhamel's formula using the dissipative evolution and the commutator norm. The difference of the $100$ and $011$ populations therefore stays at least $\Delta/2$. The real part of the coherence $\rho_{011,100}$ starts at zero, is sourced by $g$ times this difference and decays at $3\Gamma/2$, because all three bits differ. Its current removes plant excitation at twice $g$ times this real part. A second integration gives
$$
 p-\epsilon_K\ \ge\ g^2\Delta\int_0^s\int_0^u e^{-\Gamma(s-u)-3\Gamma(u-v)/2}\,dv\,du
 \ \ge\ \tfrac12 e^{-3/2}\Delta\, g^2 s^2 . \tag{8}
$$
This and (7) prove (2), including the zero-budget endpoint by continuity. The two helpers here supply an actual population imbalance that an exchange between equally warm single qubits would lack.

## 4. Cooling without a clean ancilla

All idle qubits remain in their Gibbs product until used. For a group of $n$ odd bits there is an involution $P_n$ whose first output bit is the majority of its inputs. If the first bit already matches the majority, leave the string fixed. Otherwise complement every bit. The complemented string is still mismatched, so this rule really is an involution. As a permutation matrix it is Hermitian unitary. For independent Gibbs bits its output error is the binomial tail
$$
 b_n=\sum_{j>n/2}{n\choose j}p^j(1-p)^{n-j}
 \le [2\sqrt{p(1-p)}]^n.
$$
The bound follows by applying Markov's inequality to $((1-p)/p)^{j-n/2}$.

Here is the noise cost used twice below. For an $m$-qubit unitary gate of duration $s$ run under the specified baths, the difference in any output probability from the ideal gate is at most $m\Gamma s$. Indeed each one-site dissipator has induced trace norm at most $2\Gamma$ even on a register with spectators. Integrate by variation of constants and use half the trace norm for probabilities of equal-trace states. If omitted sites are initially correlated but remain spectators for the gate, take their partial trace first. Their trace-preserving local noise cannot affect the active marginal.

Use three disjoint groups of $n$ helpers and the following two stages ending at $T$.

* Run the three $P_n$ in parallel with Hamiltonian $(g/3)\sum_{j=1}^3 P_n^{(j)}$ for $3\pi/(2g)$. The norm is at most $g$ and each ideal group unitary is $-iP_n$. The three groups remain independent, including their noise. Each output qubit has excitation at most $b_n+3\pi n/(2G)$.
* On the three output qubits let $P_3$ compute their majority as above. For the plant and those three qubits take $Q=P_3\,\mathrm{SWAP}_{S,1}\,P_3$ (identity extensions implicit). This is **one** Hermitian involution. Apply $gQ$ for $\pi/(2g)$. In the ideal gate the plant receives the majority bit, because the final $P_3$ acts only on helpers. Even with coherent errors the pulled-back excitation projector is diagonal on the helper triple. By independence the probability of two or more wrong bits is at most three times the squared single-group bound. Noise during this gate adds at most $2\pi/G$.

The time needed is exactly $2\pi/g$. This proves (3). A single large majority gate might charge an error of order $n/G$. The independent first layer and one small final gate remove this logarithmic loss. All three blocks are prepared simultaneously under the common budget.

For instance, let $p=1/10$, $G=10^4$, $\theta=1$ and $K=39$. Using $n=13$ in (3), $e^{-c_p}=3/5$ and $\pi<22/7$ gives $\epsilon_K<10^{-3}$. Thus at least $99.9$ percent ground population is guaranteed in this example. The count is sufficient. The minimal count for these finite parameters could be smaller.

For large $G$ choose the smallest odd $n\ge(\log G)/(2c_p)$. Then $e^{-2c_p n}\le1/G$ and $n^2/G^2=o(1/G)$. This proves sufficiency. Conversely error at most $C/G$ entails
$$
 K\ge\frac{\log G-\log(2C)}{-\log(2p)+(1-2p)\theta}-1
$$
by (1), and (1) also forbids order $o(1/G)$ at any size. For (4), when $K\ge3$ truncate the chosen $n$ to the largest odd integer at most $K/3$ if needed. Then (3) gives $\epsilon_K\le C_p(e^{-2c_p K/3}+1/G)$ for sufficiently large $G$ at fixed $\theta$. Taking logs, using $\epsilon_K\le p$ for bounded ranges, and applying (1) proves both inequalities in (4). These order statements are at fixed positive temperature. At $p=1/2$ the entire state stays maximally mixed, and at $p=0$ staying idle is perfect.

## 5. Finite-size refinement

For each finite $K$ the bounds can be made arbitrarily tight by a finite, potentially huge search. Here are explicit discretization errors. Work in units of $T$ and put $M=2(gT+N\theta)$. On each of $m$ equal cells replace the Hamiltonian by its mean. Its norm remains feasible. The time-ordered and averaged evolutions agree to first order on each cell. Bounding both Dyson tails on the Hermitian trace norm and telescoping by channel contraction costs at most $M^2 e^{M/m}/m$ in final trace norm.

For dimension $D=2^N$ round real and imaginary parts of a normalized Hermitian contraction on a mesh $1/j$, preserving Hermiticity, then divide by $1+2D/j$. This finite grid, restricted before division to norm at most $1+2D/j$, covers all such contractions to operator error at most $4D/j$ by the Frobenius bound. Use $g$ times the resulting grid. The additional final trace norm error is at most $8gTD/j$ by integrating the commutator difference. The smallest grid excitation is feasible and differs from the infimum by at most half the sum of those trace errors. Matrix exponentials can be enclosed by their Taylor series with remainder $e^u u^{h+1}/(h+1)!$ through degree $h$ at norm bound $u$. For computable inputs and a rational tolerance one can choose upper bounds for the parameters in these error estimates. Grid eligibility can be tested exactly on the rational grid by positive semidefiniteness of the two shifted matrices. A minimum of interval enclosures suffices, even for ties.

## 6. What is being compared

This addresses [Jacobs, Problem 15](https://arxiv.org/pdf/1304.0819) in the specified thermal model. The collision setting of [Harwood, Brunelli and Serafini](https://arxiv.org/pdf/2204.00479) differs from continuous independent baths throughout a norm-bounded control. Thermal sorting and reversible majority are established ideas, see [Kaye](https://arxiv.org/pdf/quant-ph/0703194), [Xuereb et al.](https://arxiv.org/pdf/2506.10059) and [Reda et al.](https://arxiv.org/pdf/2607.23641). The point here is their cost during noisy execution and the matching necessity of logarithmically many warm copies.

The ideal-auxiliary dynamical limits in [Wang et al.](https://arxiv.org/pdf/1205.3456) and the improved construction in [PC-6974, #6605](https://github.com/OpenRSI-Foundation/physics-commons/issues/6605) do not supply this equal-bath resource law. For comparison with the slow-control estimate in [PC-2574, #6767](https://github.com/OpenRSI-Foundation/physics-commons/issues/6767), (7) is an order bound, with no claim to a better coefficient. [PC-1431, #8968](https://github.com/OpenRSI-Foundation/physics-commons/issues/8968) discusses finite-horizon control grids and a cold damped helper. [PC-1427, #8973](https://github.com/OpenRSI-Foundation/physics-commons/issues/8973) uses a cold port for sustained cooling. Here no helper starts cold and the aim is terminal population.
