# Uniform gap, finite expansions and logarithmic windows

Use the notation of [proof.md](proof.md). The only small parameter in the expansion is $t=1/R$. The two nuclear triangles have fixed size and we work uniformly for $\lambda_0\le\lambda\le1$ with $\lambda_0>0$. Standard analytic tools used below are the spectral theorem, Coulomb form and operator bounds from the three-dimensional Hardy inequality, positivity improvement of the scalar Schrödinger semigroup by Feynman–Kac, IMS localization and local elliptic regularity.

## 1. Separating the one-per-fragment assignment in the symmetric subspace

Each one-particle Hamiltonian has a simple isolated negative ground energy $e$, by hydrogen comparison, relative compactness of the decaying Coulomb potential with respect to the free resolvent, and positivity improvement. Here 'one per fragment' refers to occupancy, without implying electrical neutrality of either three-proton fragment.

On a single fragment, $h_A(1)+h_A(2)+\lambda_0/|r_1-r_2|$ has bottom strictly above $2e$. Indeed convergence to $2e$ would force convergence in distance to the product ground line by the one-body gap. The repulsion truncated from above at one has strictly positive expectation on this line. This applies to either orientation. If one electron escapes, the leading lower bound is $e>2e$.

Use a smooth quadratic partition per electron into fragment neighborhoods of radius $R/6$ (cutoffs translated from the same radial function of distance divided by $R$, one through $R/8$) and an exterior part. Gradients cost $O(R^{-2})$ in the product IMS formula. Remote attractions, exterior attractions on the exterior support, and the auxiliary potential cost at most $O(t)$ in the lower bound. Drop the nonnegative interfragment repulsion. On each different-fragment assignment, the fragment Hamiltonian is bounded below by $2e$ plus the fixed one-particle gap times the projection off the assigned product ground line. Retain the preceding fixed penalties for double occupancy or escape.

For a symmetric spatial vector the two different-fragment product overlaps after cutoff are equal upon transposition. Hence on the codimension-one subspace where the first such overlap is zero, all partition pieces cost at least $2e+c-O(t)$ per unit of squared norm for some $c>0$. A symmetrized cutoff product gives an upper bound $2e+O(t)$. The min-max principle now gives one simple isolated low eigenvalue in the symmetric space with a uniform gap. For the unrestricted spatial infimum one can symmetrize any probability by averaging over exchange and taking the square root. The norm-gradient inequality does not increase the kinetic energy, and potential and normalization are unchanged. Consequently the same bottom is global. The nonnegative ground amplitude is positive by positivity improvement and yields the absolute fermionic ground state with singlet spin. In particular there is binding at physical coupling (the single-escape threshold tends to $e$ by the corresponding one-body partition).

## 2. Decay estimates used to compute the formal coefficients

Write $\kappa=\sqrt{-2e}$. For any $0<b<\kappa$, $u,v$ and their first derivatives are in $L^2$ with weight $e^{b|x|}$ multiplying the function. We use a two-coordinate version as well. If $w$ solves
$$
(H_0-2e)w=f
$$
and $e^{b'(|x|+|y|)} f\in L^2$ for every $b'<\kappa$, the same estimates hold for $w$ and its first derivatives with $e^{b(|x|+|y|)}$. This includes the separated ground product and the reduced resolvent applied to sources with the ground component removed.

Here are details for the product rate. Take $G=b[(|x|-D)_++(|y|-D)_+]$ truncated above at a height $L$. The form identity is
$$
\langle e^G w,(H_0-2e-\tfrac12|\nabla G|^2)e^G w\rangle
=\operatorname{Re}\langle e^G w,e^G f\rangle.
$$
Localize each coordinate by two smooth squared cutoffs, far supported on $|x|\ge D/2$ and near supported through $|x|\le D$, similarly in $y$. Each far coordinate has potential bounded below by $-O(1/D)$ and pays at most $b^2/2$ from the weight. Its remaining margin is $-e-b^2/2-O(1/D)>0$. Each near coordinate has nonnegative shifted form and zero derivative of the weight on its support. The near-near norm is bounded by the original norm. Taking $D$ large absorbs the $O(D^{-2})$ IMS errors off that box. Cauchy–Schwarz gives an $L$-independent bound on $\|e^G w\|_2$. The form identity and infinitesimal Coulomb form bound give the gradient estimate as well. Let $L$ tend to infinity. The one-coordinate proof is the same with one partition.

We also use pointwise upper estimates with the same subcritical rates. For clarity, for any of the operators $H$ used here and $0<\tau\le1$, Feynman–Kac and Cauchy–Schwarz give
$$
|(e^{-\tau H}g)(z)|\le C(\mathbb E_z|g(B_\tau)|^2)^{1/2}. \tag{L1}
$$
The constant is uniform in the separation. For the negative potential it suffices to bound exponential moments of the finitely many nuclear terms and a bounded perturbation. A Gaussian convolution gives $\sup_x\mathbb E_x\int_0^\tau |B_s-a_i|^{-1}\,ds\le C\sqrt\tau$ uniformly in the center. Iterating ordered integrals by the Markov property gives a geometric series on a small time interval for twice the negative part, and concatenation gives the bound through time one. Positive repulsion can be discarded in this estimate. The same estimate follows first with bounded Coulomb truncations and then by form convergence. At time one (L1) maps $L^2$ to $L^\infty$ and preserves exponential weights from weighted $L^2$ by the Gaussian tail. For all smaller times it preserves weighted $L^\infty$ uniformly. Apply the identity
$$
w=e^{-(H_0-2e)}w+\int_0^1 e^{-\tau(H_0-2e)}f\,d\tau
$$
when $f$ has the corresponding pointwise bounds. This gives $|w|\le C_b e^{-b(|x|+|y|)}$. It starts with the ground state and extends inductively to polynomial sources, losing arbitrarily small amounts of rate at each of finitely many steps.

Conversely $u(x)\ge c_\delta e^{-(\kappa+\delta)|x|}$ and likewise for $v$. Outside a large ball the latter exponential is a subsolution of $(h_A-e)u=0$ because $-(\kappa+\delta)^2/2-e<0$. Use a sufficiently small constant on the sphere and the maximum principle in the exterior, where the zeroth-order coefficient is positive. On compact sets positivity away from the sites and a positive lower bound across them follow also from the heat representation at time one, since the attractive potential dominates the free heat kernel in that representation.

## 3. A finite quasimode suffices

With $\psi_0=\Phi$ and $\langle\Phi,\psi_j\rangle=0$ for $j>0$, define sequentially
$$
E_j=\sum_{i=1}^j\langle\Phi,V_i\psi_{j-i}\rangle,\qquad
\psi_j=-S\sum_{i=1}^j (V_i-E_i)\psi_{j-i}. \tag{L2}
$$
The product ground component of the source is zero by construction. These finite coefficients have the estimates of Section 2 by induction, with polynomial dependence on $\lambda$. Multiplication by $\lambda$ through a $C_i$ consumes at least three orders, including in the scalar coefficients. Thus their degrees are at most $\lfloor j/3\rfloor$. In particular $\psi_1=0$, the second coefficient is independent of $\lambda$, and the changes at orders three and four are those stated in (5). Normalizing the expansion to unit norm does not change these differences. Its first normalization term is at order four and depends only on $\psi_2$.

Cut the assigned sum through $m$ off in both coordinates within radius $R/7$, using cutoffs equal to one through $R/9$. Add its transpose on disjoint support and normalize. Call this unit vector $q$ and the scalar series through $m$ $\mathcal E^{(m)}$. Then
$$
(\mathcal H_\lambda-\mathcal E^{(m)})q=b_m+c_m,\qquad
\|b_m\|_2+\|b_m\|_\infty=O(t^{m+1}),\quad \|c_m\|_2=O(e^{-cR}). \tag{L3}
$$
Indeed the Taylor remainder in (3) acts on exponentially localized coefficients, and higher products left after (L2) have the same bounds. These are the terms in $b_m$. Cutoff derivatives give $c_m$, supported where at least one assigned coordinate is at distance $R/9$ or more from its fragment. The weighted gradient estimates give the second bound. The support of $c_m$ is separated from the two logarithmic boxes of [density.md](density.md) by distance at least $R/12$ for large $R$.

The gap of Section 1 and (L3) give the energy error $O(t^{m+1})$ and an $L^2$ amplitude error of the same order by spectral projection. The sign is fixed by the overlap with the positive symmetrized product, which tends to one for $q$ and is nonnegative for the ground amplitude. Taking the form on the error and using the uniform Coulomb bound proves the same $H^1$ rate. For the supremum rate **inside the logarithmic boxes** apply (L1) at time one to the error and integrate its inhomogeneous equation as in Section 2. The source consists of $b_m$, the energy error times the bounded quasimode, and $c_m$. By spatial separation and the Gaussian in (L1), the contribution of the last term at time $0<\tau\le1$ there is bounded by $C\tau^{-3/2}\exp(-c'R^2/\tau)\|c_m\|_2$. Its integral is exponentially small. Thus no pointwise bound on a cutoff derivative of an orbital is required.
