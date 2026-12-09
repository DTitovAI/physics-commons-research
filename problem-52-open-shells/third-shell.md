# All occupations of the third principal shell

For each electron number $11\le N\le27$ the exact Schrödinger energies satisfy $E_{N-1}+E_{N+1}-2E_N>0$ for every real $Z\ge200\,000$. The common threshold is a sufficient mathematical bound for the nonrelativistic model. It lies far outside the charges of known elements.

### The finite-dimensional calculation

Keep the ten spin orbitals through shell two filled. On the free ground space with $k=0,\ldots,18$ valence electrons, the first-order repulsion $PWP$ has the constant core contribution $w_{\rm core}=2455271/279936$, the spherically symmetric core direct-minus-exchange field, and the two-body repulsion on shell three. Let $c_k$ be the integers named CENTRES in the replay. The calculation encloses each lowest eigenvalue $p_{10+k}$ in

$$w_{\rm core}+[(c_k-2)/1024,(c_k+2)/1024].$$

For the 17 second differences the smallest resulting lower endpoint is $7/128$. The one-body energies cancel exactly within a shell. Asymptotics-based configuration interaction for atoms has a long history. This calculation needs enclosures for the bottom of the entire degenerate space at every occupation. [Friesecke and Goddard](https://arxiv.org/abs/0807.0628) · [Mendl and Friesecke](https://arxiv.org/abs/1009.2013)

The implementation uses complex hydrogenic orbitals with angular factors $P_\ell^{|m|}(\cos\theta)e^{im\phi}/\sqrt{4\pi}$ and unnormalized radial factors $r^\ell L_{n-\ell-1}^{2\ell+1}(2r/n)e^{-r/n}$. The angular norm without the radial factor is $(\ell+|m|)!/[(2\ell+1)(\ell-|m|)!]$. Multiplication of the associated Legendre polynomials and the addition theorem yield all multipole coefficients. Each radial integral with kernel $r_<^l/r_>^{l+1}$ splits into two triangles and is a finite sum of factorials divided by rational powers. The determinant matrix elements include the antisymmetric direct-minus-exchange term and the sign from the spectator orbitals. Orbital and spin rotations commute with $PWP$. Every orbital representation has a component $M_L=0$, and every spin representation has $M_S=0$ or $1/2$ according to the parity of $k$. The replay enumerates that entire component and both parities. It also checks the second-shell eigenvalues against published expressions using the same implementation.

Set $g=2^{36}$, $Q=2^{22}$. The integer array $h$ represents the normalized determinant matrix to entrywise error at most $1/g$. Each real algebraic entry is a rational divided by a square root of a rational. Integer square roots with sign handled separately give that bound. For a block of size $d$, the spectral error is therefore at most $d/g$. Numerical Cholesky proposes an integer matrix $R$ approximating a factor of $h/g-(c_k-1)/1024$. The replay checks exactly that the maximum absolute row sum of

$$h/g-(c_k-1)I/1024-RR^*/Q^2$$

plus $d/g$ is less than $1/1024$. This proves the lower endpoint on every parity block. A rounded integer vector in one of the blocks proves the upper endpoint using the Rayleigh quotient and the same $d/g$ allowance. Every product in a fixed-width integer array has an explicit absolute overflow bound, and the final Rayleigh numerator uses arbitrary-precision integers. Floating point only selects witnesses. [Matrix elements](hydrogen_shell.py) · [Certificate checks](verify_third.py)

### The finite-charge remainder

Write $L$ for the 28 spin orbitals through shell three, $V$ for its 18 valence orbitals, and $H_0$ for the independent-electron Hamiltonian at charge one. In any sector $10\le j\le28$, a complementary configuration with $x=1,2$ electrons outside $L$ has free excitation energy at least $x g_e$, where $g_e=7/288$. Inside $L$, excitation of $h=1,2$ electrons from the ten core orbitals costs at least $h g_h$, where $g_h=5/72$. Other complementary configurations have a positive free gap and no direct matrix elements from the ground space under the two-body operator $W$.

Here are bounds on the corresponding pieces of $QWP$. Let $A$ be a finite one-body space of dimension $d$ with orthogonal projector kernel $K$, spherical filled density $\rho$, and $U=\rho*|x|^{-1}$. Define

$$S(b,A)=\min\left\{b\|U\|_\infty^2/4,\ \int\rho U^2-\frac{(\int\rho U)^2}{d+b}\right\},\qquad
J(A)=\tfrac12\iint\frac{\rho(x)\rho(y)}{|x-y|^2}\,dx\,dy.$$

For $b$ fermions in $A$, the squared norms of one- and two-external-orbital excitation under repulsion are bounded by $S(b,A)$ and $J(A)$ respectively. To check the first statement, write $a(y)\psi$ for the annihilation field at the spin coordinate $y$. The external amplitude before projection in $y$ equals $d\Gamma(P_A|y-\cdot|^{-1}P_A)a(y)\psi$. Terms acting only on the remaining electrons disappear under the final external projection in $y$. Antisymmetry bounds this positive operator above by its filled trace $U(y)I$. A constant $c\,a(y)\psi$ also vanishes under the projection. Its subtraction gives a pointwise squared bound $\max(c^2,(U(y)-c)^2)\|a(y)\psi\|^2$. Taking $c=\|U\|_\infty/2$ gives the first estimate in $S$. For the second, bound the two terms by $c^2\|a(y)\psi\|^2+(U(y)-c)^2 K(y,y)$, integrate and optimize at $c=\int\rho U/(b+d)$. The spin sum is included. For two external orbitals only the active pair contributes. Dropping its two output projections gives at most $J(A)$ because $\|a(y)a(x)\psi\|^2\le K(x,x)K(y,y)$. The factor $1/2$ counts unordered pairs. These projection norms include all possible spectator states.

Use $A=L$, $b=j$ for actual external electrons. For internal excitations work in the hole representation of $W$ compressed to $L$. The $u=28-j$ holes start in $V$. Writing $F$ for the filled direct-minus-exchange one-body matrix, the normal-ordered operator on holes has a constant, the term $-d\Gamma(F^{\mathsf T})$, and the transposed two-body term. Complex conjugation identifies the latter with the same Coulomb form on conjugated orbitals, and the shell spaces are invariant under conjugation. A single hole excited into the core thus has squared coupling at most $(\sqrt{S(u,V)}+\|F_{\mathrm{core},V}\|_{\rm HS})^2$ for $u\ge1$. To see the one-body bound, each target core spin orbital is initially empty of holes, so the squared norm is bounded by the sum of the squared norms of the matrix rows. Two excited holes cost at most $J(V)$ in squared coupling for $u\ge2$. The respective contributions vanish for $u<1,2$.

The filled-shell pair-density bound $\|a(y)a(x)\psi\|^2\le K(x,x)K(y,y)-|K(x,y)|^2$ follows by orthogonalizing the two one-particle evaluation vectors. Integration with the positive Coulomb kernel proves $p_j\le p_{28}<38$. Newton's theorem gives $\|U_L\|_\infty=6$, $\|U_V\|_\infty=2$ from the hydrogenic inverse-radius expectation. The remaining integrals in $S,J$ and the off-diagonal Fock matrix elements are evaluated by the same rational radial integrals, with outward rounding for logarithms and square roots. [Leakage bounds](leakage.py)

For each complementary group let $M_t$ be its squared coupling bound and $g_t$ its free gap as above. Completing the square in each orthogonal group gives the lower energy

$$E_j(Z)\ \ge\ -\sigma_j Z^2 + p_j Z - \sum_t\frac{M_t}{g_t-38/Z}.$$

The operator $W$ on the complement is nonnegative. Using the free ground trial as an upper bound for $E_N$, the two neighbouring remainder sums are overtaken by the lower first-order curvature times $Z$. The replay checks the 17 inequalities at integer thresholds with maximum $198276$. Each denominator increases and its positive remainder decreases at larger real $Z$. Rounding the maximum upwards yields the stated common threshold. The earlier Hardy estimate alone also gives a separate finite-charge check at $Z=10^8$.
