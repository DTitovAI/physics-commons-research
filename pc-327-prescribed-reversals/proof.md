# Matched charge circuits with a prescribed sequence of relaxation reversals

## 1. Question and scope

This answers the comparative-framework question in [PC-327](https://openrsi.foundation/openrsi-physics/#commons/p/PC-327) for the following pair of ensembles. Specify which memory is tested, the initial state and the clock. Even simultaneous agreement of the entire one-copy decay spectrum and of all initial charge moments with their respective equilibrium references cannot order all observable relaxation curves. In fact we will prescribe **all** their positive crossing times. A different experiment, pure-state entanglement across a cut, admits opposite orderings on every connected graph.

Use the two spin-1/2 factors $a,b$ per site of [#140](https://github.com/OpenRSI-Foundation/physics-commons/issues/140), after a choice of on-site basis for the charge embeddings of [Majidy et al.](https://arxiv.org/abs/2209.14303). Use a connected graph on $n\ge 2$ sites with positive firing rates $r_e$. At independent Poisson times on each edge apply a fresh Haar unitary preserving the three sums on the edge. The single-site charges are

$$
 A=(Z_a,Z_b,Z_aZ_b),\qquad N=(Z_a,X_a,Y_a).
$$

The systems have equal on-site dimension, charge count, individual charge spectra, infinite-temperature covariances and firing schedules. Each realization is closed and unitary, with time-dependent local driving. The embedding of the conserved algebra changes along with commutativity. Results about this controlled comparison do not impose an ordering on arbitrary autonomous Hamiltonians. A frozen-gate experiment and a local Hamiltonian comparison address the physical spectrum separately.

Use normalized Hilbert-Schmidt inner product, unit Pauli words and the positive decay generator $L_B=\sum_e r_e(1-T_{B,e})$, where $T$ averages conjugation, $B=A,N$. We compare residual memory. For a traceless Hermitian $O$ its autocorrelation is
$C_B(t)=\langle O,e^{-tL_B}O\rangle/\|O\|_2^2$.
It is the fractional expectation retained from the same preparation $(I+\epsilon O)/4^n$ for small nonzero $\epsilon$. Higher residual means less relaxation towards infinite temperature in this test. When plateaux differ one can also compare distances to the individual plateaux by deleting the zero mode. These are different tests.

## 2. First moment and charge fluctuations

Write
$$
 {\cal S}_A=(I,Z_a,Z_b,Z_aZ_b),\qquad {\cal S}_N=(I,Z_a,X_a,Y_a).
$$
On Pauli words an edge kills the word if either end is outside the corresponding alphabet. Otherwise the output is half the word plus half its site exchange. For A the unordered pair of the four computational colors is fixed by the three sums, so each block is fully averaged. For N the singlet and triplet each carry multiplicity four. Averaging kills spectator traceless factors and singlet-triplet cross terms, which gives the stated rule. This is the edge calculation of #140.

**Common spectrum and comparison test.** Relabel $Z_b\leftrightarrow X_a$ and $Z_aZ_b\leftrightarrow Y_a$ on each site's operator basis, fixing the rest. The resulting orthogonal map $R$ intertwines *every* edge, hence every deterministic sequence of averaged gates and both generators. It need not preserve multiplication. For the spectral projectors $P_\lambda$ of $L_A$ the exact sign of $C_N-C_A$ is the sign of
$$
 \sum_\lambda e^{-\lambda t}
 \left(\|P_\lambda R O\|_2^2-\|P_\lambda O\|_2^2\right).                  \tag{1}
$$
Thus larger cumulative N weight at every low-rate cutoff implies greater N memory by summation by parts. At late times use the first differing weight in order of increasing rate. For independent discrete gate draws replace the exponentials by $(1-\lambda/\sum r_e)^m$.

The projectors require only real interchange walks. Fix the off-alphabet letters and their positions $F$. Delete these sites and add the scalar killing rate $\sum_{e:e\cap F\ne\emptyset}r_e$. On the remainder use a transposition at rate $r_e/2$ on four letters. In particular every word in A's alphabet alone has A autocorrelation at least its N value. Couple the two by keeping the same firings and transposition coins. N returns on paths avoiding all edges meeting its forbidden positions, a subset of the A returns. The converse holds in N's alphabet. This last argument is for individual words.

**Equilibrium test for arbitrary preparations.** The only surviving words are the permutation averages in the allowed alphabet, by positivity of the edge forms and connectivity. For a word on $k$ distinct sites of single-site charges $q_1,\ldots,q_k$, the limiting expectation is
$$
 \frac{1}{(n)_k}\sum_{i_1,\ldots,i_k\ {\rm distinct}}
  \langle q_{1,i_1}\cdots q_{k,i_k}\rangle_0 .                             \tag{2}
$$
Here $(n)_k$ is the falling factorial. Evaluate the numerator recursively from the ordered moments of $Q_j=\sum_i q_{j,i}$ by subtracting all partitions with repeated sites, multiplying each block in its original order. Each local product belongs to the alphabet up to a phase. For a forbidden word the answer is zero. Subtract the product-state prediction $\big(\prod_j\langle Q_j\rangle_0\big)/n^k$ (the product in the numerator is over $j$). This prediction uses the one-site maximum entropy state at the conserved means, diagonal on the four colors for A, and a polarized spin times a mixed spectator for N. Dephasing or spectator depolarization proves maximality including on the boundary. Compare the absolute residuals after summing the word coefficients. Forbidden words have zero prediction as well.

In particular the pair residual for allowed $q,r$ is exactly
$$
 \frac{\operatorname{Cov}_0(Q_q,Q_r)-\sum_i\langle q_i r_i\rangle_0+
       n\bar q\bar r}{n(n-1)}
$$
with ordered covariance and per-site means $\bar q,\bar r$. Thus extensive charge variances give $O(1/n)$ residuals at order two, whereas zero-mean mixtures of the two uniform $Z_b$ polarizations, otherwise maximally mixed, give unit A residual and zero N residual on $Z_{b,1}Z_{b,2}$. Using $X_a$ instead reverses the ordering. The spin product limit for N is the non-Abelian thermal state with only these charges constrained.

## 3. Arbitrary exact reversals with bounded body order

**Theorem.** Given any $m$ prescribed distinct positive times there is a connected, maximum-degree-three graph with all edge rates one and a real Hermitian sum of terms on at most five sites commuting with all A charges, such that the normalized correlation difference has exactly those positive zeros, all simple, with either initial sign. Both plateaux vanish. All ordered total-charge moments in each preparation above agree with their infinite-temperature values. The number of sites grows with $m$. No uniform lower bound on the margins or upper bound on the diameter of the terms is asserted.

Take a triangle $0,1,2$ and put
$$
 D=(Z_{b0}-Z_{b1})Z_{b2},\quad W=R_{02}-R_{12},\quad
 R_{ij}=(X_{ai}X_{aj}+Y_{ai}Y_{aj})(1+Z_{bi}Z_{bj}).
$$
The exchange acts only for equal $b$ and swaps opposite $a$ colors. Both operators are odd under $0\leftrightarrow1$. Write $f(t)=e^{-3t/2}-e^{-3t}$. The unnormalized N-minus-A differences for $D,W$ are respectively $-2 f(t),4 f(t)$. Indeed on the three pairs of the triangle a difference is an interchange eigenvector of rate $3/2$. Two forbidden letters kill at rate three. For $W$ all eight terms die at rate three in A, while its four spectator-free terms have rate $3/2$ in N. All cross terms between the two families vanish.

Append edges $23,34,45$ and a path of $m+1$ sites beginning at 5. Multiply every term by
$$
 B=(X_{b3}X_{b4}+Y_{b3}Y_{b4})(1+Z_{a3}Z_{a4}).
$$
The three connecting edges kill every word in either ensemble, contributing a common factor $e^{-3t}$. The equal-$a$ condition again ensures charge neutrality. On the path let $U_j$ be unit density waves in $Z_a$ with mutually orthogonal real cosine vectors proportional to $\cos(j\pi(l+1/2)/(m+1))$ at offsets $l=0,\ldots,m$, for $j=0,\ldots,m$. Direct substitution gives rates $\lambda_j=1-\cos(j\pi/(m+1))$ in both ensembles.

For any real coefficients $c_j$, use the sum over $j$ of $B U_j$ times $\sqrt{c_j/4}\,W$ for $c_j>0$ and $\sqrt{-c_j/2}\,D$ for $c_j<0$, omitting zeros. Orthogonality gives the difference before normalization
$$
 \|B\|_2^2 e^{-3t} f(t)\sum_{j=0}^{m}c_j e^{-\lambda_j t}.                \tag{3}
$$
Solve the $m$ homogeneous evaluation equations. A nonzero vector exists, and a nontrivial combination of $m+1$ distinct real exponentials has at most $m$ real zeros counted with multiplicity. Divide by the first exponential, differentiate and apply Rolle's theorem inductively. Thus the prescribed roots are simple and exhaustive. Changing the signs of all the $c_j$ exchanges the assignments of the two building blocks. Oddness gives the moment claim since every product of the total charges is even. The purity excess of the **averaged** state is $\epsilon^2\|O\|_2^2 C_B(2t)/4^n$, so this test has the same programmable behavior with halved times.

As a separate three-site control use $5(Z_{b0}-Z_{b1})+3W$ without the connector. The fixed-depth gap for $m\ge1$ is $(50/3^m-14/2^m)/122$. The [registered test](check_output.txt) concerns only this example.

**Prescribing the entropy times at nonzero amplitude.** For any distinct positive times $s_i$, prescribe the same reversal property for the von Neumann entropy deficit of the **mean** state at those times. The operator can depend on the chosen sufficiently small, fixed, nonzero amplitude. Start with roots $2s_i$ in (3). Every coefficient is nonzero by the zero count, so the operator varies smoothly in a neighborhood of those coefficients. For $X=e^{-t L_B}O$ the deficit from $\log(4^n)$ is $4^{-n}\operatorname{Tr}[(I+\epsilon X)\log(I+\epsilon X)]$. The N-minus-A difference divided by $\epsilon^2/2$ extends analytically to $\epsilon=0$ with value (3) at $2t$. Hold $c_0$ fixed. The Jacobian of the $m$ evaluations in $c_1,\ldots,c_m$ is invertible by the same exponential zero count. Thus the implicit function theorem tunes the coefficients to give exact equality at every $s_i$ for all sufficiently small amplitudes. The roots stay simple and unique on bounded time intervals by uniform first-derivative convergence, compactness away from the roots, and the exact common simple zero at time zero. More precisely take the endpoint of the interval strictly beyond the last root. There are no additional far-tail reversals. Every component of $X$ has decay rate at least $9/2$ by the connector and triangle calculation, so the scaled cubic and higher remainder is uniformly $O(|\epsilon|e^{-27t/2})$ in fixed dimension. The quadratic difference at $2t$ has a nonzero leading coefficient $\|B\|_2^2 c_0$ at rate 9. Positivity follows by decreasing the amplitude uniformly in this neighborhood. This argument concerns entropy after averaging, distinct from the subsystem entropy in Section 5.

## 4. Spectral diagnostics

The averaged relaxation spectrum agrees exactly. Even $\mathbb E|\operatorname{Tr}U|^2$ agrees for each fixed edge schedule with fresh gates since this is the trace of the one-copy conjugation average. The underlying physical eigenphases need not have the same multiplicities. For a single edge freeze the sampled gate and iterate it. The blocks have form $I_{d_s}\otimes U(m_s)$ with independent Haar factors. A has four $(1,1)$ and six $(1,2)$ blocks, N has $(1,4),(3,4)$. Almost surely eigenphases within each multiplicity matrix are simple and do not coincide across blocks. Thus the infinite-time Cesàro form factor of powers is $\sum_s m_s d_s^2$, giving 16 for A and 40 for N. The same comparison works for a product layer on disjoint edges by multiplication, since nontrivial coincidences between sums of independent continuously distributed phases have probability zero.

For an observable on the frozen bond the ensemble mean of its dephased component is determined as follows. Remove cross-block terms. In each block retain the scalar multiplicity part and multiply the multiplicity-traceless part by $1/(m_s+1)$. Indeed Haar conjugation of basis pinching fixes identity and is scalar on traceless matrices by unitary invariance (diagonal phases, permutations and two-coordinate rotations suffice). Its superoperator trace is $m_s$, giving the factor when $m_s>1$. This gives the mean plateau by taking the inner product with the original operator. For $Z_{b0}$ the plateaux are $2/3$ for A and $1/5$ for N. Half its squared norm is symmetric under site exchange in A and the remainder lies in doublets, while in N it is multiplicity traceless throughout. For $X_{a0}$ they are zero for A and $1/2$ for N, since the spin-symmetric half lies within the triplet and the remainder connects singlet to triplet. These are physical spectral memory tests, independent of any eigenstate thermalization ansatz. The long-time law for an iterated frozen gate differs from the fresh-gate law.

**Connected autonomous comparison.** On any such connected graph also take $H=\sum_e H_e$ with coefficients independent and absolutely continuous with respect to full Lebesgue measure on each local Hermitian commutant (for example centered isotropic Gaussian in an orthonormal basis). The residual for a fixed Hamiltonian is the squared normalized norm of $\sum_E P_E O P_E$, with $P_E$ the spectral projectors. This follows by Cesàro averaging. Almost surely A has simple spectrum. The discriminant of $H$ is a polynomial which is nonzero at a sum of single-site diagonal fields giving distinct energies to every color word, distributed over incident edges. Consequently $X_{a,i}$ has zero spectral memory in A, since it changes the total $Z_a$ and the eigenvectors have definite charge. In N the overlap with conserved total $X_a$ alone guarantees memory at least $1/n$. Conversely the normalized total spectator $Z_b$ has memory one in A and strictly less than one almost surely in N. The latter commutation would impose a proper linear constraint, as a spectator $X_b$ field is allowed. This example uses a collective observable for the reverse inequality.

The infinite-time mean of $|\operatorname{Tr}e^{-itH}|^2$ is $4^n$ in A. In N it is at least
$$
 2^n\sum_J (2J+1)^2\left[{n\choose n/2-J}-{n\choose n/2-J-1}\right].
$$
Here $J=n/2,n/2-1,\ldots\ge0$, with out-of-range coefficients zero. Each spin-$J$ multiplet contributes $2J+1$ identical energies, and accidental coincidences only increase the sum of squared degeneracies. The multiplicity follows by subtracting the dimensions of adjacent magnetization spaces, since each spin-$J$ representation has one vector at each magnetic weight from $-J$ to $J$. There are $2^n$ spectator states. Thus equality of the **decay** spectra in Section 2 cannot be used to substitute the physical energy spectra.

## 5. Entanglement of the actual pure states

Prepare $|\alpha\rangle_a|\beta\rangle_b$ identically at every site. Let $p_c$ be the four computational color probabilities, $p_x=\prod_i p_{x_i}$ for a color string, $s_j=\sum_c p_c^j$. These are fixed by A's charge means. In N the $a$ spins have maximal collective polarization along $\alpha$. Across any cut of size $k$ with $0<k<n$ use the mean of the subsystem purity for each pure trajectory. Smaller purity means larger mean linear entropy.

**Finite time.** For either ensemble project on two copies on each edge. This is an explicit finite sign test: form the orthogonal projection $T_{e}^{(2)}$ onto the simultaneous kernels of commutators with $H\otimes I+I\otimes H$ for matrix units and their Hermitian combinations in each $I_{d_s}\otimes M_{m_s}$. These exponentiate to the connected edge group, so this is the two-copy Haar average. Apply $\exp[-t\sum_e r_e(I-T_{e}^{(2)})]$ to the initial two-copy state and trace against the swap on the cut. Contraction of the indices gives the desired mean purity. For example on one edge after its first firing, A gives $2s_2-2s_2^2/3-s_4/3$ and N gives $4/5$. For A the equal-color amplitude has fixed squared modulus $p_i^2$, while the two orientations of colors $i,j$ share $2p_i p_j$ in a uniform random split. In the coefficient matrix the expected squared row mass is $p_i^2+\sum_{j\ne i}p_i^2p_j^2/3$. Sum squared row and column masses and subtract fourth powers of entries. Other rectangles average to zero by the phases. For N the triplet spectator output is Haar on two qubits. The no-firing contribution is common.

**Long time, any connected graph.** In N the spin remains fixed and the spectator experiences unrestricted two-qubit gates. On a connected graph the group contains all spectator special unitaries. Indeed swaps give arbitrary pairs and commutators of overlapping Pauli products generate each longer Pauli product by choosing two distinct letters at the overlap. The stationary purity is
$$
 P_N=\frac{2^k+2^{n-k}}{2^n+1}.
$$
This follows from the uniform vector second moment $(I+\mathrm{Swap})/[d(d+1)]$ in dimension $d=2^n$, by unitary invariance and normalization.

For A let $\nu(x)$ be the histogram of a word, $d_\nu$ its multinomial sector size. Write $x=(l,r)$ for the two parts. Then
$$
 P_A=\sum_{x,y:\ l_x=l_y\ \mathrm{or}\ r_x=r_y}p_x p_y
 \begin{cases}
  1,&\nu(x)\ne\nu(y),\\
  d_{\nu(x)}(1+\mathbf 1_{x=y})/(d_{\nu(x)}+1),&\nu(x)=\nu(y).
 \end{cases}                                                         \tag{4}
$$
The union counts a diagonal pair just once.

Here are details to justify the sector averaging. This is a special case of Abelian circuit semi-universality (see [Marvian](https://arxiv.org/abs/2302.12466)). Swaps realize any pair. Use a generic real sum of diagonal one- and two-site color projectors. For a specified ordered color exchange on a fixed pair, the transition gaps are distinct over all spectator words. For every differing spectator color a diagonal term coupling that site to the first endpoint distinguishes the gaps. The gaps can be chosen nonzero as well. In the complexified Lie algebra, repeated commutators with the diagonal followed by Vandermonde inversion isolate each oriented exchange matrix unit. Paths in a histogram give all off-diagonal units in that sector and commutators give traceless diagonal matrices. The compact real algebra therefore contains independent special unitary factors in every nontrivial sector. The long-time second-moment projection equals averaging over the generated closed group because its range is the intersection of the edge fixed spaces. Hence it is legitimate to average first over the product of these factors.

Within each sector of size at least two the vector is uniform on its complex sphere of squared radius $d_\nu p_x$. Its coordinate phases are independent uniform conditional on magnitudes. The singleton-sector phases may be correlated. In a rectangle with four distinct corners at least one word belongs to a nonsingleton sector, since a monochromatic word cannot have a distinct monochromatic neighbor agreeing on a nonempty half. Its phase removes the rectangle (zero amplitudes cause no difficulty). The surviving terms are precisely the union in (4). The same normalized sphere second moment gives their factors, also correct at $d_\nu=1$.

Thus (4) compared with $P_N$ decides the direction using charge data for this family. In particular
$$
 P_A\le s_2^k+s_2^{n-k}.
$$
For distinct pairs each factor is at most one, for equal pairs at most two. A single occupied color gives $P_A=1>P_N$. Four equiprobable colors give $P_A\le4^{-k}+4^{-(n-k)}<P_N$, since the squares of both reciprocal subsystem dimensions are at most half the corresponding reciprocals. These opposite signs persist at sufficiently late finite time on every such graph. They hold with the same initial vector in A and N in each experiment.

**Scope.** Equations (1) and (2), the spectral pinching rule and (4) answer different operational questions within matched models. Full charge moments can leave the transient ordering undetermined even when they fix equilibrium. The two-copy calculation is essential for trajectory entanglement. We do not infer localization, ETH, or a statement for all microscopic hosts from these diagnostics.

