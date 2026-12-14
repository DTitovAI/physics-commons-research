# A cutoff criterion allowing fast exceptional regions

Use the hypotheses and notation of [the main argument](proof.md). Instead of spheres take compactly supported smooth cutoffs $0\le\chi_j\le1$. Define their transport and diffusion cost
$$
 K_j=\int (-\Delta\chi_j-u\cdot\nabla\chi_j)_+\,dx .
$$
Suppose there are upper bounds $M_j\ge K_j$ tending to infinity with $M_{j+1}\ge2M_j$, and
$$
 M_j\int |\nabla\chi_j|^2|\omega|^2\longrightarrow0,\qquad
 b\le V_j|\omega|\quad\text{on }\{\chi_j<1\},\quad V_j>0 .
$$
If $\sum_j(M_j V_j^2)^{-1}=\infty$, then $u=0$.

Indeed on a nonzero solution take $\tau_j=D/(6M_j)$. The part $\int\chi_j d\mu_{\tau_j}$ costs at most $3\tau_j K_j/2\le D/4$. The error in (7) from differentiating the cutoff is bounded by $\sqrt{D/\tau_j}\,\||\nabla\chi_j|\omega\|_2=o(1)$. Thus the complement inside the head band must carry at least $D\tau_j/(16 V_j^2)$ enstrophy, as in (9). The head bands are disjoint.

### A concrete exceptional-set version

For $R=2^j$ take the radial mean condition $\int_{R<|x|<2R}|u_r|\le C R^{7/3}$. In $|x|>R$ allow a finite collection of exceptional balls $B(x_i,r_i)$ depending on $j$, with doubled balls disjoint from each other and outside the ball of radius $2R$. Suppose
$$
 \min_i r_i\ \ge cR^{2/3},\qquad
 \sum_i\left(r_i+r_i^{-1}\int_{B(x_i,2r_i)\setminus B(x_i,r_i)}
 \left|u(x)\cdot\frac{x-x_i}{|x-x_i|}\right|dx\right)\le C R^{4/3}.
$$
Empty collections are allowed. Outside these exceptional balls in $|x|>R$ assume $|u\times\omega|\le C R^{-2/3}(\log R)^{1/2}|\omega|$. There is no condition on the speed inside the exceptional balls beyond the initial hypotheses and the integral conditions on the surrounding regions.

Add the corresponding scaled ball cutoffs to the usual cutoff at radius $R$. Their supports are disjoint up to boundaries. The resulting cost is at most $C'R^{4/3}$. The maximum gradient is at most $C''R^{-2/3}$ and the gradients are supported outside $R$, so the enstrophy tail gives the required vanishing. With $M_j=C'R^{4/3}$ the series dominates the harmonic series up to a fixed factor.

### A velocity-only consequence without prescribed radii of transitions

Consider any smooth proper nonnegative function $\rho$ whose sublevels are compact. For a fixed smooth nonincreasing cutoff shape $q$ equal to one on $[0,1]$ and zero on $[2,\infty)$, put $\chi=q(\rho/R)$. The cost is at most a constant times
$$
 \int_{R<\rho<2R}
  \left(R^{-2}|\nabla\rho|^2+R^{-1}|\Delta\rho|+R^{-1}(u\cdot\nabla\rho)_+\right).
$$
If the displayed bound is $O(R^{4/3})$, if $|\nabla\rho|\le C R^{1/3}$ on these annuli, and if $\sup_{\rho>R}|u|\le C R^{-2/3}(\log R)^{1/2}$ for dyadic $R$, the cutoff criterion again applies. All geometry is specified before using the head pressure.
