# Uniform protection and loss of a many-body Liouvillian Chern number at fixed no-jump generator

## 1. Choice of sector and statements

[Physics Commons PC-2240](https://openrsi.foundation/openrsi-physics/commons/p/PC-002240/) permits choosing the isolated sector. We study the line at the **largest imaginary part** of the Liouvillian spectrum. This is a frequency edge. It can have an extensive decay rate. Neither a dissipative gap above zero nor quantization of a steady current is asserted.

Take a square torus of side $L\ge3$ with a fixed number of orbitals per cell. Two physical fluxes $\theta=(\theta_1,\theta_2)$ are inserted in a periodic seam gauge. Use the same physical system on the two sides of the density matrix. For $\Gamma=\sum J_a^\dagger J_a$, write the matrix acting on vectorized operators $|u\rangle\langle v|\mapsto u\otimes\bar v$ as

$$
 K_s=i\mathcal L_s=H\otimes I-I\otimes H^T
 -\frac i2(\Gamma\otimes I+I\otimes\Gamma^T)
 +is\sum_a J_a\otimes\bar J_a .
$$

Thus the sector minimizes the **real** part of the spectrum of $K_s$. Use the first Chern number of the range of its Riesz projection $E$ over the two-torus, with convention

$$
 c(E)=\frac{1}{2\pi i}\int\operatorname{Tr} E[\partial_1 E,\partial_2 E]\,d^2\theta .
$$

A uniform real-part gap to all other eigenvalues is sufficient for spectral isolation. Smooth finite-dimensional Riesz projections give a vector bundle over twists and the deformation parameter, using local contours. Restriction to the two ends gives the same Chern number. This argument works for nonorthogonal projections, as also discussed in [Qian, #3023](https://github.com/OpenRSI-Foundation/physics-commons/issues/3023). The issue below is to **establish** separation over the entire path.

* Section 2 gives a sufficient test using local coefficient norms for genuinely interacting systems, including recycling terms that mix the two copies. The test allows extensively many local jumps of fixed strength and extensive filling. It supplies a gap without assuming conditioning of a many-body eigenbasis.
* Sections 3–5 give an explicit strong-jump family. Two choices of channels have identical $H_{\rm eff}$, including its scalar part. For one, the integer stays at 2. For the other, the integer at the full-dynamics endpoint is 1 and a closing is unavoidable. The distinction persists with a physical interaction of sufficiently small fixed nonzero strength. The selected line is isolated in the entire operator space wherever a gap is claimed.

These are sufficient regimes and a mechanism of failure for the stated question. We do not attempt to classify arbitrary spectral islands.

## 2. A local stability criterion with actual inter-copy coupling

Let $H=d\Gamma(h)+V$ (here $d\Gamma$ denotes second quantization). Assume that the Hermitian one-body matrix $h(\theta)$ is finite range, uniformly bounded in local row sum, and has no eigenvalues in $(-g,g)$ for some $g>0$ independent of $L,\theta$. All data are smooth and periodic in the twists. Take $V$ and every $J_a$ even, particle-number conserving, of uniformly bounded support diameter, with bounded term multiplicity per site. In particular there are no odd single-particle loss operators in this criterion. Coupled-copy terms built from even monomials require no global parity strings.

In the occupation basis, conjugation leaves the real annihilation matrices unchanged. Transposition reverses order and exchanges creation and annihilation. An even operator remains even and local on its copy. Represent the two Fock spaces as a single Fock space by putting the first copy's parity on the second copy's odd fields. All these parity factors cancel for even second-copy expressions. Consequently $K_s$ has free one-body matrix

$$
 h_{\rm d}=h\oplus(-h^T)
$$

and, up to an irrelevant scalar, complex even interaction
$$
 W_s= V\otimes I-I\otimes V^T
 -\tfrac i2(\Gamma\otimes I+I\otimes\Gamma^T)
 +is\sum_a J_a\otimes\bar J_a .
$$

For precision we specify the external theorem used. In the notation of [De Roeck and Salmhofer, arXiv:1712.00977](https://arxiv.org/abs/1712.00977), Sections 2.3–2.7 and Theorems 3 and 11, discard the constant and normal order $W$ with antisymmetric kernels $w_{p,q}$ and factors $1/(p!q!)$. Let $m(w_{p,q})$ be the greater of the two absolute row sums obtained by fixing one creation or one annihilation index, summing absolute values over all remaining indices and maximizing over the fixed index. Ignore an absent type of index. Set

$$
 \|W\|_{(3)}=\sum_{p+q>0}\frac{3^{p+q}}{p!q!}m(w_{p,q}).
$$

This is their Eq. (14) at weight $1+\delta=3$. Let $\alpha_\rho$ be their Eqs. (19)–(23) for $h_{\rm d}$, using time-circle distance. It bounds both row and column integrals of the absolute free imaginary-time covariance weighted by $\exp(\rho d_{\rm time})$. Take a common upper bound $\alpha$ for all inverse temperatures, twists and sizes. One may choose $0<\rho<g$ and slightly decrease it if necessary.

**Sufficient test.** With $W_{\rm rec}=i\sum J_a\otimes\bar J_a$, omit scalars from both terms and require
$$
 \alpha\sup_{L,\theta}\big(\|W_0\|_{(3)}+\|W_{\rm rec}\|_{(3)}\big)<1 .
$$

Here is why the constants can be chosen uniformly and why this test is nonempty.

1. Theorem 11 applies to $h_{\rm d}$ with a strict margin $\rho+\epsilon<g$. Use the torus distance with orbital and copy labels as bounded decorations of each site. The number of orbitals per cell is bounded. In Eq. (97) one may use $n=2$ and decay exponent $\nu=6$, since the lattice sums with powers 4 and $6-2$ are uniformly finite in dimension two. Uniform finite range and bounded coefficients give the needed one-body bounds also across the twisted seams. Thus $\alpha$ is finite. No physical reservoir temperature is involved in this application.
2. Theorem 3 allows **non-self-adjoint** even interactions. It yields an algebraically simple bottom eigenvalue in real part and separation at least $\rho$ for every $W_s$ and every $uW_s$, $0\le u,s\le1$. The auxiliary path $u$ is physically obtained by scaling $V$ by $u$ and jumps by $\sqrt u$. The potentially extensive scalar removed in normal ordering translates the spectrum and does not affect the difference.
3. The norm in the test is bounded by a constant times the maximum local interaction coefficient plus a constant times the squared maximum jump coefficient, with constants depending on support and overlap bounds. Indeed the expansion of a single term or of the product of two copies on the same support has bounded degree and a uniformly bounded number of coefficients, and fixing one leg restricts the sum to boundedly many terms. Rates and interactions may thus be fixed independently of the volume. For example take an on-cell density interaction and a dephasing jump proportional to each orbital occupation. The latter gives the actual quartic term $is\gamma\,n_{x,K}n_{x,B}$ in the doubled space. Hopping makes the occupation matrices nondiagonal in an energy basis.

At $u=0$ the isolated line is the filled negative band of $h$ tensored with the conjugate filled positive band. The curvature of a determinant line is the trace of occupied curvature, conjugation reverses its sign, and the entire one-body bundle is trivial. The resulting integer is $c_- - c_+=2c_-$. The gap on the two-parameter square transports this integer to the no-jump and full physical generators. This proves a **spectral** stability result. Uniform bounds on all nonnormal transients or on projection norms are not inferred.

## 3. Active lattice and twist calculation

Use two orbitals per site and the Qi-Wu-Zhang one-body symbol
$$
 h_m(k)= \sin k_1\,X+\sin k_2\,Y+
 (m+\cos k_1+\cos k_2)\,Z .
$$
The Pauli matrix $Z$ is $+1$ on orbital 1. See [Asbóth, Oroszlány and Pályi, Ch. 6](https://arxiv.org/abs/1509.02295) for the model and [Sticlet et al.](https://arxiv.org/abs/1201.6613) for two-band Chern calculations. We include the sign and finite-volume argument. With $u_j=\cos k_j$, the squared positive energy is $2+m^2+2m(u_1+u_2)+2u_1u_2$. The minimum occurs at a corner, giving the one-body distance to zero
$$
 g_m=\min(|m-2|,|m|,|m+2|).
$$
Writing $h_m=\boldsymbol d\cdot\boldsymbol\sigma$, the projector $(I-\widehat{\boldsymbol d}\cdot\boldsymbol\sigma)/2$ gives $c_-=-\deg(\widehat{\boldsymbol d})$ in our convention. For $0<m<2$ the north-pole preimages are $(0,0),(\pi,0),(0,\pi)$, with signs $+,-,-$. For $m>2$ the fourth point adds sign $+$. Hence the answers in these regimes are 1 and 0.

For a finite torus the Bloch momenta are $(2\pi n+\theta)/L$. In a local twist chart an occupied orthonormal basis uses the plane waves at these momenta times the corresponding band vectors. The determinant connection is the sum of diagonal connections. Plane-wave factors give a constant one-form and zero curvature. The remaining sum has the $1/L^2$ Jacobian, and the shifted momentum patches tile the Brillouin torus once. Relabeling momentum indices at the seams does not change this trace curvature. Hence the many-body bottom Chern number is exactly the band integer at every size. The top has the opposite integer. A gap from the rest of the full Fock spectrum follows from the energy cost of at least one addition or removal, even when particle number is not fixed in the spectral comparison.

## 4. Strong recycling with fixed no-jump dynamics

Add a neutral two-level spin per cell with Pauli $P_x$. Write $A_{xj}=1-2n_{xj}$ for orbital $j$, and take
$$
 H=H_{\rm act}(3/2)+M\sum_x (1-P_x)/2,\qquad
 H_{\rm act}(m)=d\Gamma(h_m)+u\sum_x(n_{x1}-1/2)(n_{x2}-1/2),
 \qquad M=6 .
$$

All hopping has the physical boundary twists of Section 3. The following on-cell jumps commute with charge and with every $P_x$. For $0\le\eta\le1$, $b_1=1/2,\ b_2=-1/2$, suppress $x$ and use for each orbital

$$
 J_{j,\pm}=\sqrt{(1\pm\eta)/2}\,(P\pm i b_j A_j),
 \qquad J_{j,0}=b_j P A_j .
$$

Take the same $\eta$ throughout a sample. Each individual jump is proportional to a unitary and is traceless on its local space. Per orbital the sum of squared jumps $J^\dagger J$ is $(1+2b_j^2)I=3I/2$. Thus with $V_L=L^2$ cells, $\Gamma=3V_L I$ and **all** these systems have the same $H_{\rm eff}=H-3iV_L I/2$. They have identical postselected dynamics, including survival probabilities.

Decompose the entire operator space into spin configurations $p_x$ on the ket and $q_x$ on the bra. For each orbital write $A_K=A_j\otimes I$, $A_B=I\otimes A_j^T$. The recycling contribution to $K_s$, divided by $s$, is exactly
$$
 i\big[pq+b_j^2(1+pq)A_K A_B\big]+\eta b_j(p A_B-q A_K).
$$
This follows by expanding the three products with complex conjugation on the second side. The partner $J_{j,0}$ is essential to the cancellation when $pq=-1$.

In the target block $p_x=+1,\ q_x=-1$ for every cell, the Hermitian term is $s\eta b_j(A_B+A_K)$. Summing on the two orbitals gives $-\sum_x s\eta[(n_{x1}-n_{x2})_K+(n_{x1}-n_{x2})_B]$. Therefore the **exact** block is
$$
 K_s^{\rm tar}=
 H_{\rm act}(3/2-s\eta)\otimes I-I\otimes H_{\rm act}(3/2+s\eta)^T
 -M V_L I -i(3+2s)V_L I .
$$
It is normal even at nonzero $u$. Its extremal Riesz line, when the two energy edges are simple, is the outer product of the ket ground state and the bra highest-energy state of **different** masses.

**Full-space check.** Identify the active factors of any spin block with those of the target. Set $d$ equal to the number of wrong spin signs among the two configurations. In the Hermitian part of $K_s$ the spin energy raises the comparison by $Md$. Real diagonal expressions multiplied by $i$ in the recycling formula drop out of the Hermitian part. Changing one sign changes the remaining Hermitian term by at most $2s\eta\sum_j|b_j|\le2$ at that site. Hence
$$
 \frac{K_s^{p,q}+(K_s^{p,q})^\dagger}{2}
 \ \ge\ \frac{K_s^{\rm tar}+(K_s^{\rm tar})^\dagger}{2}+(M-2)d I.
$$
The real part of every eigenvalue is a Rayleigh quotient of the Hermitian part. Thus the other blocks are at least four units above the target minimum in real part even if they are highly nonnormal. Within the target block the real gap is the smaller of the two many-body excitation costs. This controls the full spectrum without dropping a particle sector.

**Recycling is active.** On the target block at $\eta>0$ the new Hermitian term involves the orbital imbalance on each copy. Interorbital hopping has a nonzero commutator with that imbalance, and the physical density interaction commutes with it. The sums on the two copies cannot cancel this commutator, as is seen by taking a partial trace. Thus the unperturbed and added Hermitian matrices do not commute. In an energy eigenbasis a nonzero entry between distinct energies has its reverse. Two Hermitian matrices admitting simultaneous complete triangularization must commute, by successively splitting off their common invariant lines. Recycling therefore changes the diagonalization inside the selected spin block. The conserved spins allow a reduction to blocks, but the effect within this block is neither scalar nor a one-way cascade. The sector is a decaying coherence in the spectrum of the physical generator.

## 5. Two outcomes and finite interaction

First put $u=0$.

* For $\eta=1/4$ both masses lie in $[5/4,7/4]$ throughout. The uniform full-space gap is at least $1/4$ and the common-twist Chern number is $1+1=2$ for all $s$.
* For $\eta=1$ the bra mass reaches 2 at $s=1/2$. The twist torus includes $(\pi,\pi)$ in the momentum grid at some twist for each size. There is a degeneracy there. At $s=1$ the masses are $1/2$ and $5/2$, the gap is at least $1/2$ and the integer is $1+0=1$. This is a change of the simple frequency-edge line between endpoints. No unique line is continued through the closing.

Now choose a single sufficiently small **nonzero**, size-independent $u$. Apply Section 2's cited fermion stability theorem separately to $H_{\rm act}(m)$ for the lower edge and $-H_{\rm act}(m)$ for the upper edge. Use $m\in[5/4,7/4]\cup\{1/2,5/2\}$ and both signs of the free matrix. The uniform free distance is at least $1/4$. For example choose $\rho=1/8$ and $\epsilon=1/16$ in the one-body estimate. Let $\alpha_*$ bound the covariance constant uniformly on this compact family including both signs. With $V_1$ the unit-coefficient interaction in Section 4 and its constant omitted, require
$$
 0<|u|\,\alpha_* \sup_L\|V_1\|_{(3)}<1 .
$$
The supremum is finite by on-cell support and bounded degree. There is no smallness assumption on the displayed jump rates. The surviving path and both endpoints of the changing path now have full-space gap at least $1/8$. The integers are unchanged by continuity along the interaction homotopy. By particle-number conservation and simplicity, the active ket and bra fillings remain one particle per cell in total on each copy, i.e. $V_L$ particles per copy. The chosen coherence is even and charge neutral.

For $\eta=1$ at such $u$ the two endpoint integers still differ, so isolation of a unique minimizing line must fail somewhere on the twist and $s$ domain. In the normal target block this means equality of two real energies and hence degeneracy of the complex eigenvalue. The spin-block comparison rules out another spin sector overtaking it first. No specific critical $s$ is claimed at nonzero interaction.

The example concerns the full physical family of generators with matched twists. It uses an extremal frequency with decay extensive in area, not a long-lived edge excitation. The weak local theorem in Section 2 needs no ancillary spin symmetry. The strong construction uses that symmetry for an exact comparison at finite rates.

## 6. Checks

The accompanying Python script checks the local jump identity and the missing-partner failure, the gap minima including the crossing, and a small interacting torus by diagonalizing the active many-body matrices and summing phases of overlap products on a twist mesh. The numerical torus uses the periodic Bloch-sum definition with two cells per side as a small illustration, including both wrapping bonds. The chosen numerical interaction is illustrative. The analytic sufficient interval comes from the local norm condition and is not calibrated by that example. See review.md for comparison and limitations.
