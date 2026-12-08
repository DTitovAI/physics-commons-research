# How many photons can account for a loop of harmonic pair correlations?

Denis Titov (DTitovAI), Independent researcher · 8 December 2026  
[PC-5263](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5263) · [Literature and reproducibility](README.md)

## 1. Observable and main result

Consider two sets of bosonic output modes $A$ and $B$, each of size $m\ge 2$. In the application they have opposite nonzero charges under a threefold space-time symmetry. Individual harmonic fields can have zero expectation while opposite-charge pairs have a phase-sensitive correlation.

Use $L=2m$ indices $j=0,\ldots,L-1$ in cyclic order, alternating between the sets. Put $v_{2s}=a_s$ and $v_{2s+1}=b_s^\dagger$. The measured edge numbers and total mean photon count are

$$
z_j=\langle v_j v_{j+1}^\dagger\rangle,\qquad
P=\prod_{j=0}^{L-1}z_j,\qquad
E=\sum_s\langle a_s^\dagger a_s+b_s^\dagger b_s\rangle .
$$

Thus alternate edges use a pair amplitude $\langle a_s b_t\rangle$ and its complex conjugate with the corresponding indices. $P$ is a product of measured expectations, not a normally ordered $2L$-point measurement. Its phase is independent of every local phase convention. $E$ counts photons, without weighting by their different frequencies. Use raw moments throughout.

**Minimum-count theorem.** For prescribed $P\ne0$ alone, write $\theta=\arg P\in[-\pi,\pi]$, $w=|P|^{1/L}e^{i\theta/L}$ and $\omega=e^{2\pi i/L}$. Among all finite-mean states the smallest possible $E$ is

$$
E_{\rm Q}(P)=
\min_{x\in\mathbb R^m:\ \sum_{k=0}^{m-1}x_k\omega^k=Lw}
\sum_{k=0}^{m-1}\left(\sqrt{1+x_k^2}-1\right). \tag{1}
$$

Among states separable across $A|B$ the minimum is

$$
E_{\rm sep}(P)=L |P|^{1/L}
\frac{\cos((\pi-|\theta|)/L)}{\cos(\pi/L)}. \tag{2}
$$

Both minima are zero for $P=0$. Both are attained with equal single-mode intensities, zero means and a state invariant under opposite phase rotations of the two sets. For (1) one can use independent squeezed pairs followed by passive mixing within each set. For (2) mixtures of coherent products suffice. The same optima hold if all edge magnitudes are prescribed equal and the phases have the given sum. Equations (1) and (2) use no Gaussian assumption on the state being tested.

The distinction matters because a charge selection rule alone does not force any signal. These are kinematic optima over states, with an effective source example below. No universal microscopic harmonic yield is assumed. The regular polygon in (2) has a known Gram-matrix interpretation in work on Bargmann invariants. Our focus is the bosonic optimization (1), its comparison with that benchmark and its use on a sparse set of harmonic measurements.

## 2. Dynamical symmetry and the state

Let a finite-order dynamical operation act on the joint input and on resolved output modes. For a quantum channel $\Phi$ from prepared input to output assume

$$
\Phi(U_i \rho U_i^\dagger)=U_o\Phi(\rho)U_o^\dagger,\qquad U_i^n=U_o^n=1.
$$

One sufficient construction is an intertwining unitary with a symmetry-invariant environment and a covariant partial trace. For periodic dynamics with $H(t+T/n)=R H(t)R^\dagger$, uniqueness of the propagator gives the corresponding two-time relation after shifting **both** endpoints. For a driven experiment the preparation, boundary conditions and observation window must transform with it. This can be implemented by including the drive phase as an input label and comparing symmetry-related windows, or by using a periodic, symmetry-related output process and integrating over complete periods with periodic boundary conventions. A time-dependent Hamiltonian identity alone does not make a fixed finite pulse and its readout covariant.

Take $\zeta=e^{2\pi i/n}$ and define the charge of an observable by $U_o^\dagger O U_o=\zeta^r O$. A product has the sum of the charges, with conjugate fields counted negatively. For any input

$$
\langle O\rangle_{\Phi(\rho)}
=\operatorname{tr}\big[O\Phi(\rho_r)\big],\qquad
\rho_r=\frac1n\sum_{\ell=0}^{n-1}\zeta^{-r\ell}U_i^\ell\rho U_i^{-\ell}. \tag{3}
$$

This follows by substitution. For unbounded observables take invariant finite photon cutoffs and pass to the limit when the required moments exist. For bounded $O$, the signal is at most $\|O\|\|\rho_r\|_1$ in absolute value, by trace-norm contraction. In particular an invariant preparation allows only total charge zero. A preparation invariant only under a subgroup gives that subgroup's zero-charge rule. A nonzero input mode removes a symmetry obstruction, with the actual coupling still given by (3). For a finite noncyclic unitary group one replaces the zero-charge projector by averaging the tensor product representation on all resolved indices, including conjugates. The average is the projector onto invariant tensors, by left translation and idempotence.

For a bicircular fundamental and counterrotating second harmonic, choose signs so that the mode of harmonic order $q$ and helicity $\sigma=\pm1$ transforms by $\zeta^{q-\sigma}$ for $n=3$. This is the product of the Fourier time shift and the inverse helicity rotation. The two pump modes $(1,+1),(2,-1)$ are neutral. In an invariant preparation, fields at $q=3k+1$ can have positive helicity and fields at $3k-1$ negative helicity. The two means at $3k$ vanish. These are the usual coherent harmonic rules. In a coherent-field scaling with allowed amplitudes of order $R$ and fluctuation intensities $o(R^2)$, the leading intensity divided by $R^2$ also obeys those rules, by the exact decomposition into squared mean and variance. A bright incoherent channel need not satisfy that extra scaling.

At $q=3k$ take $A$ to have helicity $-1$ and $B$ helicity $+1$. Their charges are $+1,-1$. In an invariant output:

* $\langle a_s\rangle$, $\langle b_t\rangle$, $\langle a_s a_t\rangle$, $\langle b_s b_t\rangle$ and $\langle a_s^\dagger b_t\rangle$ vanish. The opposite-charge pair $\langle a_s b_t\rangle$ and the within-set normal matrices can survive.
* Each individual quadrature $X_\phi=(e^{-i\phi}a+e^{i\phi}a^\dagger)/\sqrt2$ has variance $1/2+\langle a^\dagger a\rangle$. Single-mode squeezing is forbidden in these modes. For one mode of each charge the variance of $X_\phi(a)-X_\psi(b)$ is $1+n_a+n_b-2\operatorname{Re}(e^{-i(\phi+\psi)}\langle ab\rangle)$. Phase scans or both conjugate quadratures recover the edges. In general $\langle ab\rangle=\langle XX'-YY'+i(XY'+YX')\rangle/2$, with $Y=X_{\pi/2}$.
* Factorial photon moments have charge zero. Symmetry permits sub-Poisson statistics (a number state), Poisson statistics (a phase-randomized coherent state), and super-Poisson statistics (a thermal state). Even invariant states with identical photon probabilities can have different entanglement, as seen by dephasing a two-mode squeezed vacuum in its joint number basis.
* A coherent seed on a charged mode permits a nonzero mean. A squeezed vacuum on that mode has zero mean but nonzero charge-two moment for a nonzero squeeze parameter, so it is not invariant under the threefold operation. The identity channel already demonstrates the distinction. Matter degrees of freedom can be retained as additional representation indices in (3). Selection alone implies no entanglement between light and matter.

## 3. The separable benchmark and incomplete observations

Define $G_{ij}=\langle v_i v_j^\dagger\rangle-\delta_{ij}{\bf1}_{i\ {\rm even}}$. Its diagonal consists of ordinary photon counts. For a product state take $u_i=\langle v_i\rangle$. Then $G-uu^\dagger$ consists of two positive normal covariance blocks, one transposed, by the canonical commutation relations. In particular $G\succeq0$ for a separable mixture. This also holds for trace-norm limits defining separability in infinite dimensions. Project locally onto total photon counts at most $K$ in each party and normalize the projected states. They are finite-dimensional and separable. Their quadratic moments converge by finite mean photon count, since the annihilation and creation operators acting on the omitted purification tails have squared norms bounded by the corresponding number-plus-one tails. Thus the finite matrix inequality passes to the limit.

Conversely any positive completion of the observed diagonal and opposite-charge edges is realizable by coherent products averaged over a zero-mean proper complex random vector $u$ with covariance $G$, using amplitudes $u_i$ for even modes and $\bar u_i$ for odd ones. For instance multiply a standard circular complex Gaussian by $G^{1/2}$. The global circular invariance gives opposite phase invariance on the two sets. This proves a necessary and sufficient **data compatibility** test, including arbitrary missing edges. A passing test need not certify separability of an unknown state. In fact a negative direction of $G$ is also a partial-transpose witness, since after transposing $B$ the matrix becomes the ordinary one-body normal matrix of the transposed state (in row annihilator convention).

To minimize the total count given $P$, rephase the $v_j$ independently so each oriented edge has phase $\theta/L$. This is solvable around the cycle because the sum of the phases is $\theta$ modulo $2\pi$. Average the matrix under cyclic index shifts. The new edge magnitude is the arithmetic mean of the old magnitudes, at least $|w|$. Uniformly attenuate by mixing with vacuum to restore edge $w$, without increasing the trace. This is a matrix argument in the positive cone. A circulant positive matrix of diagonal $n$ has nearest edge in $n\operatorname{conv}\{\omega^k:0\le k<L\}$ by Fourier diagonalization, and every point of that polygon is attained by nonnegative eigenvalues summing to $Ln$. The radial boundary in direction $\theta/L$ is $\cos(\pi/L)/\cos((\pi-|\theta|)/L)$. This yields (2), including attainability. This polygon step is the same Gram geometry as in the Bargmann-invariant literature cited in the README.

If the individual counts $n_j$ are known and positive, the same polygon upper bound applies to $|\prod_j z_j|^{1/L}/(\prod_j n_j)^{1/L}$ by diagonal normalization of $G$. For equal normalized edge magnitudes this is an exact separable compatibility test. It is unchanged by independent nonzero pure losses and local phases, since counts scale as $\eta_j$ and edges in modulus as $\sqrt{\eta_j\eta_{j+1}}$. Do not apply this loss cancellation to additive detector backgrounds. Zero population makes every incident edge zero by vacuum support.

## 4. The quantum minimum

For an arbitrary state $G$ itself need not be positive. Write $K=G+I/2$ and $D=\operatorname{diag}(1,-1,\ldots,1,-1)$. Positivity in the two operator orders gives

$$
K+D/2\succeq0,\qquad K-D/2\succeq0. \tag{4}
$$

The first matrix has entries $\langle v_i v_j^\dagger\rangle$ and the second has entries $\langle v_j^\dagger v_i\rangle$. These inequalities hold without any symmetry hypothesis. Rephase and cyclically average as above. Odd shifts exchange the two inequalities, so both persist. Attenuation at the matrix level is $K\mapsto sK+(1-s)I/2$ for $0\le s\le1$. It again restores edge $w$ while weakly decreasing $E$. No physical swap between annihilation and creation operators is presumed. We obtain a necessary matrix bound and construct its saturating physical state separately.

Diagonalize the circulant $K$ in the columns $f_k(j)=\omega^{-jk}/\sqrt L$ with real eigenvalues $\lambda_k$. Then $Df_k=f_{k+m}$ modulo $L$. The two inequalities reduce to $\lambda_k,\lambda_{k+m}\ge0$ and $\lambda_k\lambda_{k+m}\ge1/4$ for each $k<m$. With $x_k=\lambda_k-\lambda_{k+m}$, the edge and trace satisfy

$$
Lw=\sum_{k=0}^{m-1}x_k\omega^k,\qquad
E=\sum_{k=0}^{m-1}(\lambda_k+\lambda_{k+m}-1)
\ \ge\ \sum_k(\sqrt{1+x_k^2}-1).
$$

The constraint is feasible because $1,\omega$ span the complex plane over the reals. The objective is coercive and strictly convex. The minimum exists and is unique in the $x$ coordinates.

For attainability take $\lambda_k,\lambda_{k+m}=(\sqrt{1+x_k^2}\pm x_k)/2$. For each $k$ prepare a two-mode squeezed vacuum of real signed squeezing $r_k=\operatorname{asinh}(x_k)/2$ with the convention

$$
|\psi(r)\rangle=(\cosh r)^{-1}\sum_{\ell\ge0}(\tanh r)^\ell|\ell,\ell\rangle.
$$

Its two means vanish, each count is $(\sqrt{1+x_k^2}-1)/2$ and the pair amplitude is $x_k/2$, directly by geometric summation. Mix the first modes by the unitary matrix with columns $\sqrt2 f_k$ restricted to even rows, the second by the conjugate of the analogous odd-row matrix. The factor of conjugation comes from $v_{\rm odd}=b^\dagger$. In these even and odd column bases each block of $K$ is

$$
\frac12\begin{pmatrix}\sqrt{1+x_k^2}&x_k\\x_k&\sqrt{1+x_k^2}\end{pmatrix}.
$$

Its symmetric and antisymmetric eigenvectors are $f_k,f_{k+m}$ in the full space. This realizes the required matrix, so no additional bosonic constraints increase (1). Local phase shifts recover any prescribed edge phases with the given product. Mixing in classical independent zero-mean circular displacement noise raises the count if desired while leaving the off-diagonal edges fixed. Both attaining families are invariant under the required opposite phases.

A useful way to reproduce the limiting edge at $\theta=\pi$ and fixed uniform population $n>0$ is to maximize $\sum_k c_k x_k$ with $c_k=\cos((2k-1)\pi/L)$ subject to $\sum_k\sqrt{1+x_k^2}\le m(2n+1)$. Reflection about angle $\pi/L$ permutes the root directions up to sign, preserving the feasible set. The unique support point therefore lies on the radial line. The solution has $x_k=t c_k/\sqrt{1-t^2c_k^2}$ with $0<t<1/\max |c_k|$, determined uniquely by equality of the constraint. This follows by differentiation and strict convexity. The verification script also checks the reconstructed physical and dual matrices.
## 5. A loop where no individual pair reveals the entanglement

Take two modes of each charge and

$$
H=\frac1{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}.
$$

Use two independent squeezed pairs at $\sinh^2 r=2$ and mix the two $B$ modes by $H$. Both normal blocks are $2I$. The matrix of $\langle a_s b_t\rangle$ is $\sqrt6 H$. Every edge in the order $a_0,b_0,a_1,b_1$ has modulus $\sqrt3$ and their oriented product is $-9$. In (1), $4w=2\sqrt6(1+i)$, hence $E_{\rm Q}=8$. In (2), $E_{\rm sep}=4\sqrt6>8$. Equivalently the normalized edge modulus is $\sqrt3/2$, strictly above $1/\sqrt2$.

Each of the four cross pairs has normal count 2 on both modes and pair amplitude of magnitude $\sqrt3<2$. Its $2$ by $2$ matrix $G$ is positive. The coherent Gaussian mixture in Section 3 reproduces all its first and second moments by threefold symmetry. Both that mixture and the actual reduced state are Gaussian, hence identical by the Gaussian characteristic function. The two same-side pairs are thermal products. Thus **all six two-mode reductions are separable** even though the state is entangled across $A|B$. This is a specific bipartition test. It does not assert genuine four-party entanglement. Each marginal has $g^{(2)}=2$. Undoing $H$ reveals two pairs with difference variance $5-2\sqrt6<1$ in the quadrature convention above.

Dropping any one measured cycle edge loses the conclusion from these sparse data. A path of unit diagonal and normalized edge moduli at most one always has a positive completion. Start with a unit vector and at each step choose a unit vector having the required overlap with its predecessor by adding a fresh orthogonal direction. Apply Section 3. This argument only uses the retained edge and intensity data.

An error-tolerant linear version for the four chosen phases is

$$
\operatorname{Re}\big(M_{00}+M_{01}+M_{10}-M_{11}\big)
\le E/\sqrt2, \qquad M_{ij}=\langle a_i b_j\rangle . \tag{5}
$$

For a separable state this follows from the operator norm $\sqrt2$ of the sign matrix, the product-state mean bounds and $2xy\le x^2+y^2$. In the example the excess is $4(\sqrt3-\sqrt2)$. Lower the observed left side by the sum of absolute edge-error bounds, and raise $E$ by its total error bound. If the inequality remains violated on a simultaneous confidence region, the entanglement claim has at least its coverage. The ideal numbers are theoretical and contain no experimental error bars.

## 6. Covariant harmonic source and pump limit

Choose harmonic orders $q_0=6$, $q_1=9$ on both helicities. For each pair let $k_{st}=(q_s+q_t)/3$. Pump modes $d_1,d_2$ have frequencies $\Omega,2\Omega$ and helicities $+1,-1$. A term annihilating $k_{st}$ photons of each pump creates the correct energy and zero total helicity for one opposite-charge pair. Consider the **effective** resonant interaction in the interaction picture

$$
H_R=i\hbar\sum_{s,t}g H_{st}
\left[a_s^\dagger b_t^\dagger (d_1d_2/R^2)^{k_{st}}
   -a_s b_t (d_1^\dagger d_2^\dagger/R^2)^{k_{st}}\right]
$$

for real $g>0$, coherent pumps $|R,R\rangle$ with real $R>0$ and output vacuum. The medium is represented by assigned effective couplings. The model is closed, energy conserving and threefold covariant. It is an allowed conversion model, with no inference about the microscopic strengths of these terms in a particular material.

Replacing the scaled pump products by 1 gives two independent pair squeezers after the passive change of basis on $B$. In the laboratory frame the corresponding classical drive coefficients rotate at $(q_s+q_t)\Omega$. Taking $g t_{\rm obs}=\operatorname{asinh}\sqrt2$ realizes Section 5. A neutral coherent harmonic displacement may be included independently. The classical zero means of the charged channels coexist with order-one pair correlations.

Here is a justification of this pump limit for the measured moments. The finite-$R$ dynamics is the direct sum of finite matrices at fixed integer energy
$J=N_{d_1}+2N_{d_2}+\sum_s q_s(N_{a_s}+N_{b_s})$.
The limiting dynamics evolves only the outputs, leaving the pump vector unchanged. On this comparison vector the scaled annihilation products act as 1. The scaled creation products minus 1 have vector norm $O(R^{-1})$ for $R\ge1$, by displacing the pumps to vacuum and expanding the fixed powers. On any fixed time interval the limiting squeezed states have uniformly bounded polynomial number moments. Duhamel's formula gives a joint-vector error $O(R^{-1})$ by integrating the norm of the difference generator on the comparison vector. This formula follows also by first projecting onto finite $J$ sectors in the finite-$R$ propagator, since the comparison trajectory is differentiable and in its domain by those moment bounds.

Norm convergence alone would not give convergence of the measured unbounded observables. Write $N$ for total output photon count. On sectors $J\le C R^2$, each scaled pump factor on a transition is bounded in norm by a constant depending only on $C$ and the fixed exponents. From an output number configuration with $N=l$, each nonzero transition matrix element is therefore at most $C_1(l+2)$. There are uniformly finitely many neighbours and each changes $l$ by two. In the derivative of $\langle(N+1)^2\rangle$, the difference of the two diagonal weights is at most $C_2(l+2)$. Bounding each product of amplitudes by half the sum of their squared moduli gives an absolute derivative bounded by $C_3\langle(N+1)^2\rangle$ on this low-energy projection, uniformly in $R\ge1$. The initial output is vacuum. On $J>C R^2$ the same moment is bounded by the initial tail of $(J+1)^2$, since energy is conserved. Initially $J$ is the sum of independent Poisson variables of mean $R^2$ with weights 1 and 2. Its exponential moment is $\exp[R^2(e^u+e^{2u}-2)]$ at $u>0$. For sufficiently large fixed $C$ the weighted tail is exponentially small in $R^2$. Grönwall's inequality thus gives a uniform second number moment on fixed time intervals. Each measured quadratic operator and its adjoint have vector norm bounded by a constant times the norm of $(N+1)$ on these states. Combining this with the vector error proves convergence of all measured quadratic moments.

Consequently (5) is violated for all sufficiently large finite coherent pumps in this family, by its strict margin in the limit. The exact two-mode separability assertion refers to the limiting Gaussian state. We make no such claim for finite pumps, no measured HHG yield prediction, and no claim that the selected four couplings dominate an actual solid or gas.
