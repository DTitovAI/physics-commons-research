# Collection and interference from different atomic sites in one fixed readout

Denis Titov, independent researcher. Partial result for [Physics Commons PC-1555](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1555).

## Model and observables

In each trial exactly one of $N$ atoms in the same device is initially excited. The localized preparations $e_1,\ldots,e_N$ are orthonormal. The other inputs, the readout dynamics, the time origin relative to excitation, and the optics are common to all trials. The guided port may carry arbitrarily many temporal waveforms. The optics can include a common filter, with its losses counted. All photon degrees of freedom relevant to interference are included.

First assume that on successful emission the array and every unobserved output are left in the same pure state, up to a phase. In particular the readout makes no copy of the emitting site's identity on that branch. The fixed input-output isometry followed by projection to one photon in the collected port then gives a linear contraction $T:\mathbb C^N\to\mathcal F$, where $\mathcal F$ is the one-photon mode space of the port. Indeed the unprojected evolution preserves the norm of every superposition, and the projection can only decrease it. Write

$$
u_i=Te_i,\qquad K=T^\dagger T,\qquad p_i=K_{ii}=\|u_i\|^2,\qquad 0\preceq K\preceq I.
$$

Here $p_i$ counts photons in the whole collected port, integrated over time. For $p_i>0$, the conditional one-photon state is $f_i=u_i/\sqrt{p_i}$. In an ideal balanced Hong–Ou–Mandel (HOM) experiment with photons from independent reset trials and a fixed temporal alignment, the coincidence probability conditional on collecting both photons is $(1-|\langle f_i,f_j\rangle|^2)/2$. Its distinguishable baseline is $1/2$. Thus $V_{ij}=|\langle f_i,f_j\rangle|^2$. Source-dependent temporal corrections, pair-dependent choice of delays, and adaptive changes to the readout lie outside this definition. The overlap convention agrees with the single-photon interference treatment of [Legero et al.](https://arxiv.org/abs/quant-ph/0308024).

## One prescribed wavepacket

Fix a unit vector $f$ specifying a spatial, temporal and polarization mode, and write $b_i(f)=|\langle f,u_i\rangle|^2$. Then

$$
\sum_i b_i(f)=\|T^\dagger f\|^2\le1.
$$

In particular $\min_i b_i(f)\le1/N$. Equal probabilities $1/N$ are attained by $T e_i=f/\sqrt N$ for every site. Such a map is contractive and Section “One-port realization” constructs a passive model with the requisite Gram matrix. This is the familiar projection or brightness bound. Passive-channel concentration bounds appear in [Zhang, Hsu and Miller](https://arxiv.org/abs/1810.02727). We next allow every site to emit a different waveform in the same spatial port.

## Exact visibility envelope

Let $s=\sum_i p_i$, $q=\lfloor s\rfloor$, $r=s-q$, and $D=s^2-\sum_i p_i^2$. Assume $D>0$, equivalently at least two sites have nonzero detection probability. If all distinct site pairs are attempted equally often, the visibility conditioned on joint collection is the pair-success-weighted mean

$$
\mathcal V=\frac{\sum_{i\ne j}p_i p_j V_{ij}}{D}.
$$

Pairs containing a zero-probability site contribute zero. For any prescribed $p_1,\ldots,p_N\in[0,1]$ with $D>0$, the exact maximum is

$$
\boxed{\displaystyle \mathcal V_{\max}=
  \frac{q+r^2-\sum_i p_i^2}{s^2-\sum_i p_i^2}.}
$$

**Proof.** The numerator of $\mathcal V$ is $\sum_{i\ne j}|K_{ij}|^2=\operatorname{tr}(K^2)-\sum_i p_i^2$. The eigenvalues of $K$ lie in $[0,1]$ and sum to $s$. Transferring mass from a smaller to a larger fractional eigenvalue until one reaches 0 or 1 increases their sum of squares. Repeating gives $q$ ones, one $r$ if $r>0$, and zeros up to length $N$. Their squared sum is $q+r^2$. To attain this value with the specified diagonal, sort the $p_i$ in decreasing order. The sum of the first $k$ is at most $\min(k,s)$, exactly the first-$k$ sum of the extremizing eigenvalues. Their total sums agree. The real Schur–Horn theorem therefore supplies a real symmetric matrix with this spectrum and this diagonal, up to reordering sites. It is a positive contraction. Section “One-port realization” implements it by a fixed spontaneous-emission model. The frame form of Schur–Horn and constructive algorithms are developed by [Cahill et al.](https://scholar.afit.edu/facpub/291/).

Since $K^2\preceq K$, for each $i$ of positive efficiency

$$
\sum_{j\ne i}p_j V_{ij}\le 1-p_i.
$$

For a common efficiency $p>0$, the ordinary mean across distinct pairs consequently obeys $\mathcal V\le(1-p)/[(N-1)p]$. The boxed formula also accounts for noninteger $Np$. At fixed $p>0$ the mean visibility is $O(1/N)$. Unit visibility for every positive-probability pair requires $s\le1$, because the wavepackets must all be collinear. For $s\le1$, setting $u_i=\sqrt{p_i}f$ attains unit visibility.

**Ten emitters.** Take $p_i=9/10$ and $N=10$. Let $J$ be the all-ones matrix. The projector $K=I-J/10$ has off-diagonal entries $-1/10$. Every pair has visibility $1/81$, exactly the largest possible mean. The theorem bounds the mean, so individual pairs in another device can have larger visibility.

**Four emitters.** For $p_i=3/8$ and $N=4$ the exact maximum is $11/27$. Conjugate $\operatorname{diag}(1,1/2,0,0)$ by a normalized real $4\times4$ Hadamard matrix to obtain an extremizer. For the unequal profile $(1,1/2,1/4)$, the highest success-weighted visibility is $1/7$. An extremizing matrix is $1\oplus vv^\top$ with $v=(1/\sqrt2,1/2)^\top$.

## One-port realization

We give a time-independent passive single-excitation Markov model for every $N\times N$ positive contraction $K$. This establishes attainment in a class of array Hamiltonians and radiative couplings. The allowed class includes engineered coherent couplings and correlated loss ports. A fixed reciprocal nanofiber geometry could have additional restrictions.

In the single-excitation basis let $H=H^\dagger$ be the Hamiltonian, $g$ a row coupling the excitation to one collected travelling field, and $C$ the rows coupling to loss fields. Each jump takes the array to the common ground state. With vacuum input the excited amplitudes evolve by

$$
A=-iH-\tfrac12(g^\dagger g+C^\dagger C).
$$

An initial vector $x$ emits the guided envelope $g e^{At}x$ for $t\ge0$. We choose $A$ stable. The integrated collection operator is $\int_0^\infty e^{A^\dagger t}g^\dagger g e^{At}\,dt$. The passive evolution and the corresponding observability Gramians are standard. [Gough and Zhang](https://arxiv.org/abs/1311.1375). The following choice realizes the specified $K$ with one collected field.

Start on its positive eigenspace in order $0<\lambda_1\le\cdots\le\lambda_m\le1$. Put $\Lambda=\operatorname{diag}(\lambda_i)$, $g_i=\sqrt{\lambda_i}$. Let $A$ be lower triangular with diagonal $-1/2$ and $A_{ji}=-\sqrt{\lambda_i/\lambda_j}$ for $j>i$. Its eigenvalues are all $-1/2$. Entrywise multiplication gives

$$
A^\dagger\Lambda+\Lambda A=-g^\dagger g.
$$

For example for $j>i$ the $(j,i)$ entry on the left is $\lambda_j A_{ji}=-\sqrt{\lambda_i\lambda_j}$. For $h_i=1/\lambda_i-1\ge0$,

$$
R_{ij}:=(-A-A^\dagger-g^\dagger g)_{ij}
=\sqrt{\lambda_i\lambda_j}\min(h_i,h_j).
$$

This is the Gram matrix of the functions $\sqrt{\lambda_i}\,\mathbf{1}_{[0,h_i]}$, hence $R\succeq0$. An explicit finite loss factor has rows $C_{ki}=\sqrt{h_k-h_{k+1}}\sqrt{\lambda_i}\,\mathbf{1}_{i\le k}$, with $h_{m+1}=0$. Thus $C^\dagger C=R$. Taking $H=i(A-A^\dagger)/2$ gives exactly the passive generator above. Integrating the derivative of $e^{A^\dagger t}\Lambda e^{At}$ and using stability gives the desired collection operator $\Lambda$. A zero eigenvalue is implemented by an uncoupled state with $A_{ii}=-1/2$, guided coupling zero and an independent unit loss coupling. This prescription also covers $K=0$.

If the requested matrix is $K=U\Lambda U^\dagger$, now including the zero block, take $H'=UHU^\dagger,\ g'=gU^\dagger,\ C'=CU^\dagger$ in the physical site basis. The integrated matrix is $K$. For the real Schur–Horn extremizers one may take $U$ real. Then $H'$ is imaginary and antisymmetric under transposition, with zero diagonal, so all bare site frequencies coincide in this rotating frame. Equality of the bare frequencies alone imposes no geometric synthesis result.

There is a second expression for the guided pulses. Let $S=\operatorname{diag}(\sqrt{\lambda_i})$ on the positive eigenspace. Then $A=S^{-1}(-I/2-B)S$ with $B_{ji}=1$ for $j>i$ and all other entries zero. The $i$-th entry of $\mathbf{1}^\top B^k$ is $\binom{m-i}{k}$, by counting strictly increasing chains. Consequently

$$
(g e^{At})_i=\sqrt{\lambda_i}\,e^{-t/2} L_{m-i}(t),\qquad
L_n(t)=\sum_{k=0}^n(-1)^k\binom nk\,t^k/k!.
$$

Orthogonality of the ordinary Laguerre polynomials with weight $e^{-t}$ gives the same integrated matrix. All sites use the same time origin. Rates can be rescaled together by $A\mapsto aA,\ (g,C)\mapsto\sqrt a(g,C)$ for $a>0$ without changing $K$. [NIST DLMF, §18.3](https://dlmf.nist.gov/18.3)

## How to compare to the task's rate fraction

The task writes $\beta_i=\Gamma_{i,\mathrm{target}}/\Gamma_{i,\mathrm{tot}}$. For a local excitation whose target flux is $\Gamma_{i,\mathrm{target}}\exp(-\Gamma_{i,\mathrm{tot}}t)$, integration equals this ratio. In a collective array an instantaneous rate fraction can differ from the integrated branching probability. The exact visibility theorem concerns the integrated probabilities under a common readout.

For example let $g=\sqrt\gamma(1,\ldots,1)$, $C=\sqrt\kappa I$, $H=0$, with $\gamma,\kappa>0$. For each localized excitation the instantaneous guided rate is $\gamma$ and the initial total rate is $\gamma+\kappa$. The symmetric row $g$ is a left eigenvector of the generator with eigenvalue $-(N\gamma+\kappa)/2$, so the emitted guided field from any site equals $\sqrt\gamma\exp[-(N\gamma+\kappa)t/2]$. Its integrated probability is $\gamma/(N\gamma+\kappa)$ and all conditional waveforms coincide. For $N=10,\ \kappa=\gamma/9$, the initial rate fraction is $9/10$, the integrated probability at each site is $9/91$, and every pair has unit visibility.

## Residual information and experimental scope

If successful emission can leave a record, use a contraction from the input sites to $\mathcal F\otimes E$. For a specified photon wavepacket $f$ and a residual space $E$ of dimension $d$, the projection onto $f\otimes E$ has rank $d$. Summing the projected output probabilities over the orthonormal inputs gives at most $d$, since $TT^\dagger\preceq I$. For example the isometry $e_i\mapsto f\otimes e_i$ leaves every photon identical at unit collection while the residual states distinguish the sites.

There is also an observable constraint when the conditional photon states are mixed. Put $X_i=\operatorname{tr}_E|Te_i\rangle\langle Te_i|=p_i\rho_i$, $M=\sum_i X_i$. In the same fixed HOM test $V_{ij}=\operatorname{tr}(\rho_i\rho_j)$, by the swap identity for two independent states at a balanced beamsplitter. Measuring a pair of independently reset preparations of the same site supplies $V_{ii}=\operatorname{tr}(\rho_i^2)$. Define $Q=\sum_{i,j}p_i p_j V_{ij}$, including these same-site pairs. Direct optical measurements of this overlap for mixed polarization states were reported by [Hendrych et al.](https://arxiv.org/abs/quant-ph/0208091).

With $a=\lfloor s/d\rfloor,\ b=s-ad$ one has

$$
Q=\operatorname{tr} M^2\le a d^2+b^2.
$$

Indeed $M=\operatorname{tr}_E(TT^\dagger)\preceq d I$ and $\operatorname{tr}M=s$. Packing the spectrum in $[0,d]$ gives the claimed bound, including for an infinite-dimensional optical output since $M$ has rank at most $Nd$. The bound on $Q$ is sharp at each prescribed efficiency profile in the contraction model. Choose the same input matrix $K$ of packed eigenvalues used in the visibility proof. Map its nonzero normalized eigenvectors into distinct optical-mode/residual-basis product cells, multiplying by the square root of the corresponding eigenvalue. Fill each optical row with $d$ unit eigenvalues before starting the next, placing the possible fractional eigenvalue last. This defines a contraction with $T^\dagger T=K$. Partial tracing over the residual cells yields optical eigenvalues $d,\ldots,d,b$, omitting a zero remainder. Sharpness here is for $Q$ with the photon purities free. The passive one-port construction above applies to the common-residual-state theorem.

Even if only distinct pairs are measured, for $n$ active sites Hilbert–Schmidt Cauchy–Schwarz gives $Q=\|\sum_i X_i\|_2^2\le n\sum_i\|X_i\|_2^2$, where $\|\cdot\|_2$ is the Hilbert–Schmidt norm. Subtract the diagonal terms from $Q$ to get $D\mathcal V\le(1-1/n)Q$. For $N$ equally efficient sites this reads $s^2\mathcal V\le Q$. An array of ten sites with $p=9/10$ and a residual space of dimension at most eight must therefore have $\mathcal V\le(8^2+1)/9^2=65/81$. A measured mean strictly above $65/81$ would require at least nine residual dimensions in this model. Dimension nine actually permits unit visibility at those same efficiencies. Take $T e_i=f\otimes w_i$ where the $w_i$ have Gram matrix $I-J/10$, of rank nine. The count concerns the dimension of the participating residual space. The nine-dimensional example uses nonorthogonal residual states.

To compare apparatus with the theorem, prepare one site at a time with unchanged readout, measure integrated photon probabilities in a calibrated common port, and interfere photons from reset trials with fixed alignment. Multi-photon backgrounds, mode-dependent detection and unobserved residual records require separate characterization. Existing array work includes individually addressable nanofiber-coupled atoms and photon antibunching. This submission supplies a theoretical tradeoff. A realization in a specified optical nanofiber and measurements of multi-site HOM visibilities remain open. [Takahata et al.](https://arxiv.org/abs/2603.21812) · [Bouscal et al.](https://arxiv.org/abs/2301.04675) · [Hansen et al.](https://arxiv.org/abs/2511.18211)
