# A tunable shear-relaxation barrier at identical equilibrium flip-rate statistics

We give a finite reversible model for the intervention in PC-3056. The two processes have the same equilibrium structure, the same joint distribution of the labeled instantaneous flip intensities, the same mean slip activity and the same fraction of slips attributable to the last enabling event under an explicit intervention. Changing a single kinetic input changes the leading barrier of both the integrated shear correlation and its $1/e$ time.

## Dynamics

Fix $L\ge1$, $J,\Delta,\nu_0,\kappa,\ell>0$, $B\ge0$, and inverse temperature $\beta>0$. Set

$$
\rho=e^{-\beta J},\quad q=\frac{\rho}{1+\rho},\quad
\eta=e^{-\beta\Delta},\quad r=\nu_0 e^{-\beta B},\qquad
g(0)=\eta,\quad g(1)=1 .
$$

We also allow the genuinely constrained limit $\Delta=\infty,\eta=0$. Sites $x_1,\ldots,x_L$ are binary excitations with boundary $x_0=1$. Each flips at rate
$r\,g(x_{i-1})\rho^{1-x_i}$. Two further bits $d,f$ represent local rearrangements with zero direct shear in the measured component. The bit $d$ flips at rate $r\,g(x_L)$ in both directions and $f$ at rate $r$ in both directions. A binary plastic slip is $\ell s$, $s=\pm1$, with energy

$$
H_\gamma=J\sum_{i=1}^L x_i+\tfrac{\kappa}{2}(\gamma-\ell s)^2 .
$$

At imposed strain $\gamma=0$, the shear stress is $\partial_\gamma H_\gamma=-\kappa\ell s$. A shear flip occurs at rate $r\,g(b)/2$. The control $b=f$ defines the fast variant and $b=d$ the deep variant. This is a change of one input at the shear site. Both control bits can occupy neighboring sites of the receiver, with $d$ adjacent to the endpoint of the excitation chain. All other clocks, states and interactions are identical.

Detailed balance gives the common equilibrium measure
$\pi={\rm Bernoulli}(q)^{\otimes L}\otimes{\rm Unif}(d,f,s)$.
For an excitation the up/down ratio is $\rho$. Each other flip is symmetric. The chain is irreducible at positive temperature, including for hard gates by successive facilitated moves.

The vector of all $L+3$ outgoing coordinate flip rates is a deterministic function of $x$ in its first $L+2$ entries and a function of $b$ in the last entry. Both $d$ and $f$ are fair and independent of $x$ at equilibrium. Thus even the *joint* distribution of this labeled vector is identical in the two variants for each $\beta$. It remains identical jointly with the mechanical shear. Any fixed function of the respective rates, such as effective local barriers $-\beta^{-1}\log(c_i/\nu_0)$ at finite $\Delta$, has the same distribution. This equality concerns observation at one equilibrium time. Conditioning on the identities and values of all control bits reveals the intervention.

## Causal attribution at the last enabling event

Implement the shear flips by independent Poisson proposals of rate $r/2$ with uniform marks. Accept if the mark is at most $g(b)$. On a stationary on-episode, clone the entire configuration immediately before the $0\to1$ event of its control. Veto precisely that event in the clone and share all clocks and marks up to the next flip of that control. The excitation chain and both gate clocks are exogenous to $s$. In particular the next gate flip occurs at the same time in both copies. Until then the gate is one in the factual copy and zero in the other. Conditional on the episode, every mark in $(\eta,1]$ is a removed shear flip and no new flip is induced. On off-episodes no earlier enabling event is attributed under this rule.

Among on-episode flips the removed fraction, as a ratio of expected counts, is $1-\eta$. The stationary mean factual intensity over all episodes is $r(1+\eta)/4$, and the removed intensity is $r(1-\eta)/4$, so the fraction over all flips is $(1-\eta)/(1+\eta)$ in both variants. This observable specifies the proposal coupling, intervention and attribution window. Suppressing all past events over a different window defines a different observable. It counts flips at the receiver, including ones which later reverse.

## Relaxation times

Let $C_b(t)=\mathbb E_\pi[s(0)s(t)]$, $\tau_b=\int_0^\infty C_b(t)\,dt$, and $T_b=\inf\{t\ge0:C_b(t)\le e^{-1}\}$. In dimensionless time $u=rt$, conditional on the independent control path the mean sign decays at rate $g(b_u)$. Therefore

$$
C_b(t)=\mathbb E_\pi\exp\left[-\int_0^{rt}g(b_u)\,du\right],
\qquad C_b'(0)=-r(1+\eta)/2.
$$

For the fast gate the positive killed generator in dimensionless time is
$\left(\begin{smallmatrix}1+\eta&-1\\-1&2\end{smallmatrix}\right)$. Inversion against the fair initial distribution gives $r\tau_f=(5+\eta)/(2(1+2\eta))$. The bound $C_f(t)\ge e^{-rt}$ and monotonicity $T_f\le e\tau_f$ show that $rT_f$ stays between positive constants.

**Theorem.** Write $k=\lceil\log_2(L+1)\rceil$. In the limit $\beta\to\infty$, with the model parameters and $L$ fixed,

$$
\lim \beta^{-1}\log(\nu_0\tau_f)=\lim \beta^{-1}\log(\nu_0 T_f)=B,\qquad
\lim \beta^{-1}\log(\nu_0\tau_d)=\lim \beta^{-1}\log(\nu_0 T_d)
 =B+\min(kJ,\Delta).
$$

For example, take $L=8$ and $\Delta\ge4J$. The change in the barrier is $4J$, with strictly positive rates everywhere for finite $\Delta$. For any desired integer $n\ge1$, a finite $L$ with $k=n$ and finite $\Delta\ge nJ$ realizes a change of $nJ$. At a fixed leakage cost $\Delta$ the change saturates at that cost.

**Proof.** Drop the unused $f$ and consider the stationary environment $i=(x,d)$ in units of $r$. Its mass is $\mu_i=\rho^{|x|}/[2(1+\rho)^L]$, where $|x|$ is its Hamming weight. Let $K$ be minus the base generator plus killing at rate $g(d)$. In its quadratic form, each undirected environment edge has conductance $\mu_i c_{ij}=\mu_jc_{ji}$ and each killing edge conductance $\mu_i g(d_i)$. Their contributions give

$$
\mathcal D(h)=\langle h,Kh\rangle_\mu
=\sum_{\{i,j\}}\mu_i c_{ij}(h_i-h_j)^2+\sum_i\mu_i g(d_i)h_i^2 .
$$

The killed semigroup gives $r\tau_d=\langle1,K^{-1}1\rangle_\mu$. Killing is accessible in the hard process as well. The hard East-chain reachability fact is that starting from the empty chain, with at most $m$ simultaneous excitations, the largest reachable occupied index is $2^m-1$. All lower indices must be passed on the way to that index. The path reaching $L$ may be stopped at its first visit to $L$, so it uses only the finite chain. This is Fact 1(ii) of Chung, Diaconis and Graham, with the permanently occupied boundary omitted from the count. [Combinatorics for the East model](https://fanchung.ucsd.edu/wp/pebble.pdf)

Starting from $i=(x,0)$, overlay an empty-start hard path to $x_L=1$ on the initially occupied set, keeping its sites occupied and skipping redundant flips there. Every remaining flip is legal since its left neighbor was occupied in the original path. No visited configuration has more than $|x|+k$ excitations. Then flip $d$ and take the killing edge. From $d=1$, kill directly. At fixed $L$ the path length is bounded by a finite constant. Each environment edge on this path has conductance at least $c_L\rho^{|x|+k}$: a legal excitation edge uses the stationary factor of its higher-occupation endpoint, and a legal gate flip or killing uses its current occupation. Both $c_L$ and the subsequent comparison constants can be chosen uniformly in $0<\rho\le1$.

Telescoping $h_i$ along this path to a cemetery value zero and applying weighted Cauchy–Schwarz gives $|h_i|^2\le C_L\rho^{-|x|-k}\mathcal D(h)$. Multiplication by $\mu_i$ and a sum over the finite state space give $K\ge c_L\rho^k I$. Also $K\ge\eta I$ from killing. These inequalities yield $r\tau_d\le C_L/(\rho^k+\eta)$, after adjusting $C_L$.

For the opposite bound let $A$ consist of $d=0$ and those $x$ connected to empty by hard moves through configurations with at most $k-1$ excitations. Then $\mu(A)\to1/2$ and $x_L=0$ throughout $A$. A hard excitation edge leaving $A$ must reach occupation $k$ and has conductance at most $\rho^k$. The deep gate cannot open by a hard move in $A$. Its soft flip, all blocked excitation flips and killing in $A$ have rates at most $\eta$. Finite summation gives $\mathcal D(1_A)\le C_L(\rho^k+\eta)$. Variational Cauchy–Schwarz gives $r\tau_d\ge\mu(A)^2/\mathcal D(1_A)$.

For the $1/e$ time, start the base, unkilled process in stationarity. Place independent killing proposals conditionally on its path. Paths starting inside $A$ survive to $u$ unless they first exit or receive a killing mark inside $A$. The expected number of exits from $A$ plus killing marks in $A$ over the whole stationary observation is $u\mathcal D(1_A)$. A union bound gives $C_d(u/r)\ge\mu(A)-u\mathcal D(1_A)$. Since $1/2>1/e$, a positive small constant times $1/(\rho^k+\eta)$ is a lower bound for $rT_d$ at sufficiently low temperature. The upper bound follows from $T_d\le e\tau_d$. Restoring $r$ proves the theorem.

## Two interacting slips

The barrier comparison also applies to an interacting shear degree of freedom. Replace the single sign by $s_1,s_2=\pm1$ and use elastic energy $\kappa(\gamma-\ell(s_1+s_2))^2/2$. At zero applied strain refresh each sign from its Gibbs law conditional on the other, at rate $r\,g(b)$ per sign. After a flip of one sign the stress on the elastic mode changes. The control dynamics and the equilibrium excitation and control laws are as before, independent of the mechanical Gibbs distribution. Thus the joint distribution of all *actual* coordinate flip intensities (including the conditional heat-bath factors) is again invariant under the input change.

With $K_e=\kappa\ell^2$, the conditional mean of either sign is $-s_{\rm other}\tanh(\beta K_e)$. Consequently $s_1+s_2$, proportional to total shear, is an eigenfunction of the ungated mechanical generator with eigenvalue $-\lambda_\beta=-(1+\tanh(\beta K_e))$. Its normalized equilibrium correlation is the same path expectation as above with killing multiplied by $\lambda_\beta\in[1,2]$. All upper and lower form bounds, including the exit-count argument, hold with uniform multiplicative constants. Hence the same two limits hold for total shear in the elastically coupled model. The one-sign event fraction was defined and proved above for the one-sign observable. The two-sign extension concerns rate distributions and normalized shear relaxation.

## Comparison and scope

Jacob Damböck previously established a barrier-preserving rewiring and a same-noise counterfactual in a six-zone model with continuous interacting plastic slips. His example changes a structural activation barrier from $B+2J$ to $B+3J$. The East hierarchy and soft constraint violations also have earlier, independent treatments. Our results give a family with an explicit tunable barrier $B+\min(kJ,\Delta)$ for a specified mechanical correlation, identical full equilibrium flip-rate statistics and an identical episode-attributable fraction despite different relaxation exponents. The mathematical statement is at each fixed finite $L$. A calibrated attribution protocol and a relaxation law for an atomistic glass former remain open. [Damböck, issue 448](https://github.com/OpenRSI-Foundation/physics-commons/issues/448) · [Prior proof](https://github.com/misterjac/physics-commons-pc3056/blob/255526d45fb94f78a0d72c787e54c1a7418362be/proof.md) · [Chleboun, Faggionato and Martinelli](https://arxiv.org/abs/1212.2399) · [Elmatad and Jack](https://arxiv.org/abs/1210.1614) · [Pica Ciamarra, proposed tests](https://arxiv.org/html/2610.36071v1)
