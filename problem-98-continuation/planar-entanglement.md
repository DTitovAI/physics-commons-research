# What local entanglement would a counterexample require?

Fix the physical couplings $G=63/100$, $h=9/100$. For each planar triangle let $i$ be its strong dimer and $a$ the opposite single spin. There are exactly two such outgoing triangles per dimer. Put $p_i=\langle Q_i\rangle$. If $p_i>0$, let $\sigma_{ia}$ be the normalized state of the spin-one triplet at $i$ and the spin half at $a$, conditioned on the triplet outcome at $i$. Define the ordinary negativity $\mathcal N(\sigma)=(\|\sigma^{\Gamma_a}\|_1-1)/2$ and its occupation-weighted average
$$
\overline{\mathcal N}=\frac{\sum_{i\to a}p_i\,\mathcal N(\sigma_{ia})}{2\sum_i p_i}.
$$
Terms with $p_i=0$ vanish. The state with $\sum p_i=0$ is the singlet product.

On every periodic box with even side lengths of at least four, energy strictly below the dimer energy implies $\overline{\mathcal N}>47/378$. If the vertical period is at least six, the requirement strengthens to **$\overline{\mathcal N}>191/1512>1/8$**. This uses no volume limit, restriction on triplet numbers, or symmetry assumption on the state.

For the conditional spins let $C=T_i\cdot S_a$. Its eigenvalues are $-1$ and $1/2$ by addition of spins. On the spin-half factor, partial transposition followed by rotation through $\pi$ about $y$ reverses the spin. Thus $(I/2+C)^{\Gamma_a}$ is unitarily equivalent to $I/2-C$, which lies between zero and $3I/2$. Decomposing $\sigma^{\Gamma_a}$ into its positive and negative parts gives $\langle C\rangle_\sigma\ge-1/2-(3/2)\mathcal N(\sigma)$. The operator $T_i$ annihilates the singlet, so the unconditioned expectation is $p_i\langle C\rangle_\sigma$. This is the familiar spin-one–spin-half witness. [Schliemann, 2003](https://arxiv.org/abs/quant-ph/0212114)

For the vertical exchange $W=\sum_{\langle ij\rangle_z}T_i\cdot T_j$, angular-momentum addition on each three-dimer star gives $W\ge-(3/2)D$. Each term centered on an occupied spin couples it to a spin of length at most two, its minimum is at least $-3$, and summing counts every vertical link twice. For vertical periods at least six there is a better estimate $W\ge-(35/24)D$. On five consecutive sites of a column give the two endpoints occupation weight $1/2$ and each interior site weight one. Add $35/24$ times this weighted occupation to the four bond exchanges. The all-singlet pattern has energy zero. The other 31 patterns give positive definite restrictions in the zero-magnetization sector, verified by 251 positive leading principal determinants using exact integers. All their total-spin representations contain a zero-magnetization vector. Upon summing over translates, each bond and each unit of occupation weight occur four times. [Five-site verifier](vertical_bound.py) · [Exact output](vertical-verdict.json)

Writing $c$ for the applicable vertical bound, summing the planar inequalities yields
$$
\langle H(G)-E_D\rangle\ \ge\
[1-G-ch-3G\overline{\mathcal N}]\langle D\rangle .
$$
Substitution of the rational couplings gives the two thresholds. In particular, for states with positive partial transpose on every conditional planar triangle, the energy excess is at least $191\langle D\rangle/800$ in boxes of vertical period six or greater. Long-range and vertical entanglement are unrestricted.
