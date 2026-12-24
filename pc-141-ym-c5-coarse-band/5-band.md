# 5. Positive energies on the whole coarse momentum torus

Use [sections 1](1-transfer.md) and [4](4-trials.md). Write $[f]$ for a slice vector and $P_0=1_{\{1\}}(T)=1_{\{0\}}(H)$ for the **whole** stationary projection. It can be larger than projection onto constants. In either charge sector and for an arbitrary integer $q\ge16R$, translate the corresponding scalar time-zero trial by spatial vectors $qz$, $z\in\mathbb Z^3$. Call the translates $f_z$, their change sets $S_z$ and put $F=\sum_z c_z f_z$ with arbitrary finitely supported complex coefficients.

## 5.1. Removing every stationary component

Let $Q$ be projection onto the time-shift invariant subspace in ordinary Euclidean $L^2(\mu)$. For slice vectors the two ergodic theorems give
$$
 \|P_0[F]\|^2=\lim_{N\to\infty}\frac1N\sum_{n=0}^{N-1}
 \langle[F],T^n[F]\rangle=\|QF\|_{L^2(\mu)}^2 .
$$
The correlator in the middle is the ordinary time correlation. For each $z$, $QF$ is measurable off $S_z$ up to null sets, since all sufficiently late translates are. In ordinary $L^2$ set
$$
   r_z=f_z-\mathbb E(f_z\mid\text{links off }S_z).
$$
By the finite Gibbs prescription $r_z$ is local to the trial support, $S_z$ and all neighboring plaquettes of $S_z$. These regions for distinct $z$ are disjoint. Thus the $r_z$ are mutually orthogonal with squared norms $d_\pm$ by translation invariance. They are orthogonal to $QF$ and $\langle r_z,F\rangle=c_z d_\pm$. Bessel's inequality and (13) give
$$
 \|(1-P_0)[F]\|^2=\|F-QF\|_{L^2(\mu)}^2
           \ge d_0\sum_z |c_z|^2. \tag{14}
$$
This is the residual method of [Yu, issue 4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684), used here with the larger boxes.

## 5.2. Uniform high-energy removal

The stronger ingredient is a second estimate for **every** such superposition. By (1), (11) and disjointness of the noise supports,
$$
 \langle[F],(1-T)[F]\rangle
 =\tfrac12 \mathbb E|F_0-F_1|^2
 \le \frac K R\sum_z |c_z|^2,
$$
where the subscripts on $F$ denote times. For fixed $A>4K/d_0$ and $R\ge A$ the squared norm above energy $A/R$ is at most
$$
           \frac{K}{R(1-e^{-A/R})}\sum_z |c_z|^2
      \le \frac{2K}{A}\sum_z |c_z|^2 .
$$
Subtract from (14). With $P=1_{(0,A/R]}(H)$ the conclusion is
$$
               \|P[F]\|^2\ge\frac{d_0}{2}\sum_z|c_z|^2. \tag{15}
$$
No momenta are discarded. In particular at every integer lag $n\ge0$ the time correlation of $F$ minus the entire stationary atom is at least $(d_0/2)e^{-nA/R}\sum |c_z|^2$ by positivity of the transfer spectrum.

## 5.3. Meaning for translations

By spatial stationarity $P$ commutes with translations. Write $\nu$ for the spectral measure of $P[f_0]$ under translations by $q\mathbb Z^3$ on their dual torus, with $f_0$ here the untranslated trial. Equation (15) tests $\nu$ on squared absolute values of arbitrary trigonometric polynomials. Approximate square roots of nonnegative continuous functions uniformly to obtain
$$
              \nu\ \ge\ (d_0/2)\,\mathrm{Haar} . \tag{16}
$$
Haar has mass one. In particular every positive-Haar-measure momentum set gives infinite rank on the positive energy interval in each sector. In the cyclic representation $L^2(\nu)$, multiplication by the inverse square root of the absolutely continuous density off a carrier of the singular part embeds $L^2(\mathrm{Haar})$ isometrically, intertwining translations. These are measure statements, with no claim of eigenstates at individual momenta or of coverage for translations by a single lattice spacing.

For $R$ the largest dyadic integer at most $\sqrt b$, the endpoint is at most $2A/\sqrt b$. For the earlier grid $q=16R_0$, $R_0=\lfloor b^{1/3}/2^{20}\rfloor$, instead use the largest dyadic $R\le R_0$. This gives (16) at a possibly different constant times $b^{-1/3}$ on the very same grid as issue 4684. The two improvements are not claimed simultaneously on that earlier, finer grid. The choice of sufficiently large $b$ absorbs all fixed lower cutoffs on $R$.

## 5.4. What would be needed for the original question

The local time-ratio test is related to our [YM-E7, issue 6471](https://github.com/OpenRSI-Foundation/physics-commons/issues/6471). Here it is used directly in infinite volume at **fixed** $b$. On the physical reconstruction, take a dense linear family of centered local future vectors in each parity. Subtract only the vacuum expectation. For $c_n(v)=\langle v,T^n v\rangle$, a common $\rho<1$ with $c_{2j+1}(v)\le \rho c_{2j}(v)$ for every such vector and $j\ge0$ is equivalent to a simple stationary vacuum and positive gap. Indeed the inequalities at $j=0$ extend by continuity to the orthogonal complement of the vacuum, giving $T\le\rho$ there. The converse follows by spectral calculus. Even an eventual bound with common $\rho$ and onset depending on the vector suffices, since successive moment ratios of a nonzero vector are nondecreasing by Cauchy–Schwarz, using injectivity of $T$. This criterion by itself does not select a pure Gibbs limit.

For a simple vacuum (15) forces any such $\rho$ to be at least $\exp(-2A/\sqrt b)$ for large $b$. No bound **below one** on $\rho$ is obtained at a given $b$. A soft band as $b$ varies and a positive gap at each fixed $b$ are compatible. Nothing here commutes a continuum limit with a long-time limit, controls arbitrary pure components of a mixture or supplies the missing vacuum selection.
