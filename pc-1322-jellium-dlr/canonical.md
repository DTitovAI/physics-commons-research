# Removing the soft number constraint

This is a second route to [Theorems A and B](proof.md), starting with an exactly fixed total number. It also gives additional information on canonical limits.

**Theorem C.** Let $L\to\infty$ with deterministic integers $n=n_L$ and $n_L/L^3\to\rho>0$. Use the ordinary canonical periodic jellium of Section 2, with its neutralizing background of density $n_L/L^3$. The side lengths can be real, in particular $L=(n_L/\rho)^{1/3}$. Every subsequential local limit of the point laws is a mixture of stationary laws of intensity $\rho$ satisfying (1)–(2) of the main proof and the two-sided surface bounds of Theorem B. The activity may depend on the component. It can be chosen measurably from translation averages outside every bounded set. This does not prove a common activity across phases, nor that each phase arises as an unmixed periodic subsequential limit.

## 1. Two adjacent sectors

Fix the convergent subsequence of point laws. By (3)–(5) and the compactness proof, extract further so the joint laws of configuration and mean-zero potential in the sectors $n$ and $n+1$ converge, respectively, to $P$ and $P^+$. By passing farther obtain a limit
$$
 \frac{n+1}{V}\frac{Z_n}{Z_{n+1}}\ \longrightarrow\ b\in(0,\infty).
$$
Both limiting laws are stationary, concentrated on simple locally finite configurations with potentials in $L^1_{\rm loc}$ satisfying the same Poisson equation. They have the same intensity $\rho$ and finite local second moments of counts and potentials. None of this requires equality of the laws.

The labeled-particle integration used for (6), now from the $(n+1)$-sector to the $n$-sector, gives
$$
 \mathbb E_{P^+}\sum_{x\in X}
 F(x,X-\delta_x,\phi-g(\cdot-x))
  =b\,\mathbb E_P\int F(x,X,\phi)e^{-\beta\phi(x)}\,dx.          \tag{C1}
$$
At finite volume the coefficient is exactly $(n+1)Z_n/(V Z_{n+1})$ since the labeled uniform integrals are normalized by $V^{-n}$. To pass to (C1) apply the voltage cutoff in Section 4 separately to the convergent laws on each side. The omitted-point potential on the left has source density $n/V$ and converges uniformly on a neighborhood of the omitted point. The same monotone argument applies after taking the limit. In particular (C1) with a unit-volume test in $x$ shows $\mathbb E_P e^{-\beta\phi(0)}=\rho/b$.

## 2. A common component variable unchanged by deletion

On the Polish state space of pairs $(X,\phi)$ denote translation by $T_y$. Use a bounded compatible metric for vague convergence plus local $L^1$ convergence, built from summably weighted truncated differences of integrals against a countable determining family of compactly supported continuous functions (including local mass cutoffs) and truncated $L^1$ distances on concentric integer balls. Define
$$
 \Pi(X,\phi)=\lim_{R\to\infty}\fint_{B_R}\delta_{T_y(X,\phi)}\,dy
$$
as a weak limit, assigning a fixed dummy value on failure. Here integer radii suffice. The pointwise ergodic theorem gives the limit almost surely under both laws, equal to the conditional law on invariant information. Indeed apply it to a countable convergence-determining family of bounded continuous functions and use the conditional probability kernel for that information. Translations preserve $\Pi$ by the vanishing relative volume of the symmetric difference. In particular, given $\Pi=\pi$, the conditional law of the pair under either law is $\pi$ for almost every tag under that law, by conditioning once more on $\Pi$. Each typical $\pi$ is stationary, by invariance and continuity. This defines the same measurable tag on the two underlying spaces.

For every fixed pair for which this limit exists, deleting **any** of its points $x$ and subtracting $g(\cdot-x)$ leaves the limit unchanged. At translating centres $y$ tending to infinity the two configurations eventually agree on each fixed compact, and the two potentials have difference tending to zero in each local $L^1$ seminorm. Thus the metric distance tends to zero. Ball averages of every bounded Lipschitz test have the same limits, which proves the assertion. The argument works for any finite addition or deletion and the corresponding potential change. It is a deterministic statement which also applies to the Campbell sum.

Both laws have locally integrable potentials in expectation conditional on almost every tag. Taking the expectation of the Poisson equation at a typical stationary tag again gives intensity $\rho$, with no reweighting by a variable density.

## 3. Comparing the tag laws

Write $\nu,\nu^+$ for the two laws of $\Pi$. In (C1) use a unit cube for $x$ and a bounded nonnegative function of the **input tag** for the remaining test. By the deletion property,
$$
 \rho\,\nu^+(d\pi)=b\,m(\pi)\,\nu(d\pi),\qquad
 m(\pi)=\mathbb E_\pi\int_{[0,1]^3}e^{-\beta\phi(x)}\,dx .     \tag{C2}
$$
This weight is strictly positive and finite $\nu$-almost everywhere by local finiteness almost everywhere and (C1). The two tag laws are therefore equivalent. Now multiply any test of (C1) by a function of the input tag. Disintegrating and cancelling (C2) gives on each typical common component
$$
 \mathbb E_\pi\sum_{x\in X}F(x,X-\delta_x,\phi-g(\cdot-x))
 =\frac{\rho}{m(\pi)}\mathbb E_\pi\int F(x,X,\phi)e^{-\beta\phi(x)}dx . \tag{C3}
$$
Use a countable determining class as in Section 5. The spatial mean $A_\pi$ is constant on a typical tag. To see this, apply the ergodic theorem to bounded truncations of the unit-cube voltage integral, then conditional integrability and the theorem for that integral. Equivalently it is $\mathbb E[\int_{[0,1]^3}\phi\mid\Pi]$ since the conditional law on invariant information is $\Pi$. The mean of the field itself over balls has the same limit, by (7) applied to $|\phi|$ to control a bounded-width shell. Thus (C3) gives (8) with
$$
                   a_\pi=\rho e^{-\beta A_\pi}/m(\pi).
$$
Sections 5–6 of the main proof give the required conditional kernel. The fluctuation proof uses only the local second moments, stationary reconstruction and (8), so applies on almost every tag.

Finally $a_\pi=\rho/\mathbb E_\pi\int_{[0,1]^3}e^{-\beta U_X(x)}dx$. The normalized voltage $U_X$ is a measurable function of the point configuration. Its translation averages of the displayed exponential can be obtained using the point-process exterior alone. Indeed delete the finitely many interior points in computing (1), including the background term as there. At large translating centres this changes $U_X$ by $O_X(1/|y|)$ uniformly on the translated unit cube. The relative change in the exponential then tends uniformly to zero. On every fixed compact the changed exponential is integrable by the lower bound on the reduced potential. For each positive integer $j$ apply the spatial ergodic theorem to the unit-cube exponential integral truncated above at $j$. This is a bounded Borel observable whose conditional mean given the invariant information is its integral under $\pi$. The reconstruction is translation covariant since (7) and its annular proof hold with any fixed translated origin. The bounded truncations have vanishing change on distant cubes by the uniform multiplicative comparison, independently of integrability over the mixture. Pass to the monotone limit in $j$ on the tag to recover the finite denominator. Hence the activity is determined by the exterior. For any fixed window (2) consequently also disintegrates the mixture with this exterior-measurable activity. Neither equality of the neighboring sector laws nor uniqueness of thermodynamic limits was used.
