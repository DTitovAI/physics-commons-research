# Coupling disjoint grand-canonical cells

Use the notation and active cubes of §§2–4 of [the main proof](proof.md), including $M\ge h^3$, $L=h^{-5/2}$, $t=\min(1,M^{1/3})$. We convert near minimizers on the finitely many disjoint cores of densities $v_i$ and integer total mean $n$ to a mixed $n$-body state of density $v=\sum v_i$ with
$$
 E\le\sum_i E_{\rm gc}(v_i)+CB .
$$

## 1. Variance budget at the correct length

Take normalized grand-canonical states with total error at most $B$. Decompose each by its number sectors. Let $\sigma_i$ be the density of a random normalized sector and $T_i$ its kinetic energy, with spin summed out in the density. The sectors can themselves be mixed. Let $S_i$ convolve with a smooth radial probability bump of radius $r_i=a_i^{-1/3}\le h^{-1}$. Then
$$
 U=\sum_i\mathbb E\left[T_i+D(S_i(\sigma_i-v_i))\right]\le C t B/h. \tag{8}
$$
For a configuration of $k$ points, Newton's theorem gives $P\ge D(S_i\sum_j\delta_{x_j})-Ck/r_i$, counting each pair once. Positivity of $D$ gives the conditional bound after replacing the empirical charge by $\sigma_i$. Also
$$
 0\le D(v_i)-D(S_i v_i)\le C r_i^2 \|v_i\|_2^2
$$
since the kernel difference is nonnegative, zero outside $2r_i$ and bounded by $1/|x|$. Use the quadratic variance identity and average. The two losses are at most $C a_i^{4/3}L^3$. Equation (4) of the main proof bounds the sum of initial subtracted energies by $C(B+\sum_i L^3w(a_i))$. This proves (8) since $w(\rho)\le Ct W(\rho)$ and $t\ge h$. One must keep the smearing in (8). A bound by a constant times the particle count alone could lose a power at small $M$.

## 2. Two distant opposite increments

For two signed cell-density changes $u_i,u_j$ of opposite total integrals (equal in magnitude), let $d$ be the distance between cube centers, $d\ge 20L$. Then
$$
 \iint\frac{u_i(x)u_j(y)}{|x-y|}\,dx\,dy
 \le C(L/d)^3\left[D(S_i u_i)+D(S_j u_j)\right]. \tag{9}
$$
The left side is unchanged by both radial smearings since the enlarged supports are disjoint. Write $A_i=D(S_i u_i)^{1/2}$ and similarly for $j$. If a signed density $\nu$ on a ball of radius $2L$ has norm $A=D(\nu)^{1/2}$, testing against a smooth function $g$ minus its value at the center $o$ costs at most $CA L^{3/2}\sup_{B(o,3L)}|\nabla g|$. Multiply by a cutoff at $3L$ and use Coulomb duality. Likewise $|\int\nu|\le C A L^{1/2}$. Write each smeared charge as its mass at the center plus the functional that tests differences. With masses $q_0,-q_0$ the interaction is bounded above by
$$
 -q_0^2/d+C|q_0|L^{3/2}(A_i+A_j)/d^2+C L^3 A_iA_j/d^3.
$$
For the last term use the difference estimate in both variables on the mixed derivative scale $C/d^3$. Completing a square gives (9).

## 3. Rounding and the last cluster

First express each cell law of particle number as a mixture of laws on at most two counts each with the same mean. For example couple the equal total deficits below and excesses above the mean, measured as probability times absolute distance from the mean. A matched amount $z$ at distances $a,b>0$ uses masses $z/a,z/b$ at the two counts. Keep an atom at the mean unchanged. This works also for countable laws of finite mean. Choose the resulting pairs independently and keep the fixed sector states. Mean densities remain unchanged after averaging. The expected cross energy initially equals the cross direct energy, by independence.

While two cells with unresolved counts have center distance $d\ge 20L h^{-1/3}$, choose such a pair deterministically from the current data. Move their two mixing parameters along the line preserving the sum of the mean counts, to one of the two endpoints in the unit square with probabilities retaining the conditional means. At least one count becomes certain. The total mean stays exactly $n$. The vector of conditional densities is a martingale and the averaged internal energies of the cores do not change. Track the sum of all cross direct energies of current mean densities. Its conditional expected change is just the expected interaction of the two increments, since the linear terms have zero mean. The increments have opposite integrals. By (9) the total expected increase is at most $ChU\le CB$, using orthogonality of the increments in the direct sum of the smeared Coulomb spaces. More explicitly, at every stage the expectation of the within-cell average of $D(S_i(\sigma_i-v_i))$ is unchanged. Jensen bounds the final squared norm of the conditional means relative to the initial ones by this same budget, which bounds the sum of mean square increments.

At termination the unresolved set $J$ has diameter at most $20L h^{-1/3}$ in centers, hence size at most $C h^{-1}$. Its total conditional mass is an integer, as all other counts are fixed. With $b_i$ denoting the terminal conditional density in this paragraph only, let $m_J=\sum_{i\in J}\int b_i$ and $T_J$ the sum of their conditional kinetic energies. Then
$$
 \mathbb E m_J \le C\left(h^{-1} L^3 M + (h^{-1} L U)^{1/2}\right)
 \le C h B/t . \tag{10}
$$
For the first inequality test $S_i(b_i-v_i)$ against one on its support, costing $CL^{1/2}D(S_i(b_i-v_i))^{1/2}$, then use Cauchy–Schwarz over the random set and (8). For the second, upon division by $h B/t$, the first term is at most $C h^{3/2}tM^{-3/4}$ by (1). The **square** of the ratio for the second term is at most $C h^{9/2}t^3 M^{-7/4}$. Both are bounded even at $M=h^3$.

Replace the product of the conditional ensembles in $J$ by a mixed state of its exact total number with the same one-body matrix, kinetic energy unchanged and pair energy at most direct. This is the canonical occupation rounding used in [LLS, §3.3, Corollary 3](https://arxiv.org/abs/1903.04046), specifically the one-matrix comparison immediately preceding the corollary. Equivalently round eigenoccupations in $[0,1]$ with pairwise nonpositive covariances. For infinitely many eigenvalues one can approximate the vector in $\ell^1$ by finite ones of the same trace, round those, and pass to a law on fixed-size subsets by tightness. The limiting marginals determine the kinetic expectation and pair costs are nonnegative.

The price relative to the current product energy is at most $C\int(\sum_{i\in J} b_i)^{4/3}$ by the grand-canonical Lieb–Oxford inequality on that product. By the fermionic kinetic Lieb–Thirring inequality and interpolation this is at most $C(m_J T_J)^{1/2}$. Its expectation costs $CB$ by (8), (10) and $\mathbb E T_J\le U$. This treats the selection bias of the last cluster. If $J$ is empty there is no cost. The fixed sectors outside it are untouched and the cross expectation with them stays the same. All products here are normalized fermionic products on disjoint one-particle spaces, with disjoint spatial supports, so cross expectations factor through the densities. Finally mixing the resulting states gives exactly the original density and the asserted energy bound.
