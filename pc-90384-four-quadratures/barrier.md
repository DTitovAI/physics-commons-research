# An obstruction for two irrational directions with a freely varying seed

The construction in [proof.md](proof.md) works with **every** unit seed in the given open Zak patch. Here is a limitation that persists even if the displacements are allowed in both dimensions. It concerns that universal quantifier on the seed.

Let $\mathcal H_O$ consist of the inverse Zak transforms of $C_c^\infty(O)$ for a nonempty open set $O$ strictly inside the centered cell. Let $r,s$ be nonparallel lines of irrational slope in these coordinates. Suppose $A,B$ are two fixed finite complex linear combinations of the Weyl operators $W_y$ in the proof. If the unnormalized densities of $A\psi$ and $B\psi$ agree for both $X_r$ and $X_s$ for every $\psi\in\mathcal H_O$, then $B=\zeta A$ for a constant $|\zeta|=1$. Requiring equality only for unit seeds gives the same hypothesis by homogeneity.

## Point evaluations

Choose a quadrature representation $V_r$ taking $X_r$ to multiplication by the real variable, using rotation and scaling. For each real $x$ the functional $L_x(\psi)=(V_r\psi)(x)$ on Schwartz space is nonzero and satisfies $L_x X_r=xL_x$.

We first show that $L_x$ does not vanish identically on $\mathcal H_O$. Under the Zak transform the shifts $W_{\tau r}$ translate the arguments on the torus by $(\tau r_2,-\tau r_1)$ and multiply by a smooth phase in local coordinates. This follows by inserting the position formula in the Zak series, using the quasiperiodic boundary rule
$$
 Z\psi(t+1,u)=e^{2\pi i u}Z\psi(t,u),\qquad Z\psi(t,u+1)=Z\psi(t,u).
$$
If $L_x$ vanished on the patch, it would also vanish on all its translates because $L_x W_{\tau r}=e^{i\ell\tau x}L_x$. Irrational slope makes the real translation orbit dense, so the translated open patches cover the torus. Take a finite subcover and a smooth partition of unity. Every Schwartz vector splits into a sum of members of translated patch spaces by multiplying its smooth Zak section by that partition. To see this, pull each summand back by its corresponding inverse Weyl translation. Its Zak section is then smooth and compactly supported in $O$, which suffices by the inverse Fourier series. This would give $L_x=0$ everywhere, a contradiction.

The space $\mathcal H_O$ is invariant under $X_r$, by the local differential formulas in [energy.md](energy.md). For distinct $x_1,\dots,x_k$ the restrictions of the $L_{x_i}$ to this space are therefore linearly independent. In any relation apply a polynomial of $X_r$ that is one at one eigenvalue and zero at the others. Nonvanishing removes that coefficient. In particular the map to the finite list of values is onto $\mathbb C^k$. The same conclusions hold for $s$.

## Extreme coefficients

Combine identical shifts and write $y=\alpha r+\beta s$. Denote the coefficients of $A,B$ by $a_{\alpha\beta},b_{\alpha\beta}$ with missing entries zero. In the $X_r$ representation a term with that shift has the form
$$
 e^{i\ell\alpha x}\omega_{\alpha\beta} m_\beta(x)
 (V_r\psi)(x+\ell\beta\det(r,s)),
$$
where $|\omega_{\alpha\beta}|=1$ is a constant Weyl phase and $|m_\beta(x)|=1$ is common to that row. Indeed factor the shift as a phase times $W_{\alpha r}W_{\beta s}$, and rotate and scale the position formula. Define the row polynomials
$$
 A_\beta(x)=\sum_\alpha a_{\alpha\beta}\omega_{\alpha\beta}e^{i\ell\alpha x}
$$
and likewise $B_\beta$. Each density identity holds everywhere for each seed by continuity. At every $x$ the samples for distinct rows can be independently prescribed by the preceding result. Equality of the absolute values of two linear forms on all sample vectors implies proportionality by a unimodular factor, or both forms vanish. Consequently $|A_\beta|=|B_\beta|$ and
$$
 A_\beta B_\gamma=B_\beta A_\gamma
$$
for every pair of rows. Hence the same rows are active for both arrays, by independence of exponentials. Interchanging $r,s$ gives the corresponding conclusions for the columns with their own common Weyl phases. In particular the sets of active $\alpha$ agree.

If there are no active rows both operators vanish. Otherwise let $a^*_\beta,b^*_\beta$ denote the largest frequencies in units of $\ell$ in each active row. The largest frequency in a product is the sum of the largest frequencies and has nonzero coefficient. Comparing it in the identity gives $b^*_\beta-a^*_\beta$ independent of the row. The largest active $\alpha$ globally is the same for both arrays, so the common difference is zero. Comparing leading coefficients now shows that the ratios $b_{a^*_\beta,\beta}/a_{a^*_\beta,\beta}$ all equal a single number $\zeta$, since the Weyl phases for the same index agree.

In the column with the largest $\alpha$ every nonzero entry is a row maximum. This whole column in $B$ is therefore $\zeta$ times the column in $A$. In the $X_s$ representation the corresponding column polynomials have the same relation. Their equal moduli give $|\zeta|=1$. The column product identities with this nonzero column give the same proportionality on every other column, first away from the isolated zeros of the chosen polynomial and then everywhere by continuity. Independence of the exponentials yields $B=\zeta A$.

This rules out the direct universal-patch extension at slopes $0,1,\infty,\pi,\pi^2$ in the displayed frame. It places no such restriction on a specially chosen seed, an infinite sum or a construction without a common patch.
