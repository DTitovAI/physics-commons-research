# Convexity on the two edges of an open hydrogenic shell

Use Hartree units and the exact nonrelativistic fixed-point-nucleus Coulomb Hamiltonian for spin-half fermions. Write $E_j(Z)$ for its spectral infimum and $D_N=E_{N-1}+E_{N+1}-2E_N$. Denote the electron count at the end of shell $n$ by $C_n=2\sum_{s=1}^n s^2$, with $C_0=0$.

**Theorem.** Fix $n\ge2$, and take either $N=C_{n-1}+1$ or $N=C_n-1$. For each $j\in\{N-1,N+1\}$, let $t$ be its highest occupied free shell, $b=j-C_{t-1}$, and set

$$
\sigma_j=t-1+\frac b{2t^2},\quad g_j=\frac12\left(\frac1{t^2}-\frac1{(t+1)^2}\right),
\quad K_j=2j\binom j2\sigma_j .
$$

If $Z\ge 2\max_j\sqrt{K_j}/g_j$, then

$$D_N(Z)\ge\frac{Z}{3n^2}-2\sum_j\frac{K_j}{g_j}.$$

In particular $D_N(Z)\ge Z/(6n^2)>0$ if also $Z\ge12n^2\sum_j K_j/g_j$. These sufficient thresholds concern the Schrödinger model at fixed electron number. They can be very large.

### A finite-charge estimate

After the unitary change of length $x=Zr$, the Hamiltonian is $Z^2H_0+ZW$, where $H_0$ is the sum of charge-one hydrogen Hamiltonians and $W=\sum_{i<k}|x_i-x_k|^{-1}$. Its free ground energy is $-\sigma_j$. Let $P$ project onto that whole eigenspace, $Q=1-P$, and let $p_j=\lambda_{\min}(PWP|_{P})$. Filling all shells below $t$ and occupying $b$ of the $2t^2$ states in shell $t$ gives $P$. Any excitation outside it costs at least $g_j$ in free energy. This follows by sorting the one-particle spectrum, including the continuum above zero.

For every normalized vector in $P$, the kinetic expectation is $\sigma_j$. Indeed, the compression of the one-body kinetic energy to a fixed shell $s$ is $1/(2s^2)$ times the identity by the hydrogenic virial identity and angular orthogonality. Cross-shell one-body terms leave $P$. Three-dimensional Hardy in the relative coordinate $x_i-x_k$ gives $\langle |x_i-x_k|^{-2}\rangle\le\| (\nabla_i-\nabla_k)\psi\|^2$. Summing this inequality and applying pointwise Cauchy–Schwarz to $W^2$ proves

$$
\|W\psi\|^2\le\binom j2\, j\sum_i\|\nabla_i\psi\|^2=K_j
$$

where the squared-gradient sum on the right is $2\sigma_j$ for each unit vector under consideration. In particular $p_j\le\sqrt{K_j}$. For a vector $u+v$ in the form domain with $u=Pu$, $v=Qv$, subtract $-\sigma_j Z^2+p_j Z$ times its squared norm. The remaining quadratic form is at least

$$
(g_jZ^2-p_jZ)\|v\|^2-2Z\sqrt{K_j}\|u\|\|v\|.
$$

Completing the square bounds it below by $-K_j\|u\|^2/(g_j-p_j/Z)$ whenever $Zg_j>p_j$. The variational principle on $P$ gives the matching upper bound $-\sigma_jZ^2+p_jZ$. This argument is valid for spectral infima.

### The first and last electrons in a shell

Fix the filled core through $n-1$, and write $V$ for the $d=2n^2$ spin-orbitals in shell $n$. On the free ground space with $m$ valence electrons, $PWP$ acts on $\bigwedge^m V$ as

$$a I+d\Gamma(A)+\sum_{i<k}B_{ik}.$$

Here $a$ is the core energy of $W$, $A$ is its one-body direct-minus-exchange operator from the core, and $B$ is the compression of multiplication by $1/|x-y|$ to $\bigwedge^2V$. This is obtained by inserting the filled-core determinant in the two-body operator. The coefficients are common to all $m$, including zero.

For every unit vector in the two-electron shell, Cauchy–Schwarz for the positive distance variable and the triangle inequality give

$$\left\langle\frac1{|x-y|}\right\rangle
\ge\frac1{\langle|x-y|\rangle}
\ge\frac1{\langle|x|+|y|\rangle}\ge\frac1{3n^2}.$$

For the last step, the radial operator $r$ compressed to shell $n$ is diagonal with entries $(3n^2-\ell(\ell+1))/2$. Thus the bound applies to arbitrary superpositions, with either spin. At $m=0,1,2$ the three minima are respectively $a$, $a+\lambda_{\min}(A)$, and at least $a+2\lambda_{\min}(A)+1/(3n^2)$. This proves the first-order curvature bound at $m=1$.

For $m=d,d-1,d-2$, use the filled valence shell as a vacuum for holes. With electron annihilation $c_i$, set $h_i^\dagger=c_i$, $h_i=c_i^\dagger$. Normal ordering again gives one constant, one common one-hole Hermitian matrix and a two-hole interaction. To identify its coefficient, write a two-electron monomial for ordered pairs $i<j$, $k<l$ as $B_{ij,kl}c_i^\dagger c_j^\dagger c_l c_k$. The highest-degree term in hole normal order is $B_{ij,kl}h_k^\dagger h_l^\dagger h_j h_i$. All contractions have degree zero or two and enter the common constant and one-hole matrix. Thus the interaction matrix on two holes is $B^{\mathsf T}$, which has the same lower bound. Repeating the zero-, one- and two-particle argument for holes proves $p_{N-1}+p_{N+1}-2p_N\ge1/(3n^2)$ at the second edge as well.

At both edges the free second difference vanishes. Combining the two lower bounds for the neighbouring sectors with the upper bound at the centre gives the theorem.

The preceding submission treated the centre of a **filled** shell, where a one-particle excitation gap already gives curvature of order $Z^2$. Here the curvature first appears in the repulsion, of order $Z$. Friesecke and Goddard explicitly diagonalized the first-order interaction for the second shell (Li through Ne). The argument above treats the two edges for arbitrary shell index. It gives no conclusion for arbitrary occupancies or for charges below the stated bounds. [Previous submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/379) · [Friesecke and Goddard](https://arxiv.org/abs/0807.0628) · [Hydrogenic radial moments, equations 9.74–9.75](https://phys.libretexts.org/Bookshelves/Quantum_Mechanics/Introductory_Quantum_Mechanics_(Fitzpatrick)/08%3A_Central_Potentials/8.03%3A_Hydrogen_Atom) · [Problem 52](https://openrsi.foundation/openrsi-physics/#task-frontier-atomic-convexity)
