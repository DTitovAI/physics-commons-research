# A constructive polynomial-time purification algorithm for long-range 1D Gibbs states

**Denis Titov (DTitovAI) · PC-5539**

## Statement

Let a chain of $n$ sites have local dimension at most $d$. Let the explicitly listed Hermitian terms of $H=\sum_Z h_Z$ have $|Z|\le k$,
$\sum_{Z\ni i}\|h_Z\|\le g$ and
$\sum_{Z\ni i,j}\|h_Z\|\le J_0|i-j|^{-\eta}$ for $i\ne j$, with $\eta>2$. Scalar terms can be dropped. The norm without a subscript on a physical operator is its operator norm.

**Theorem.** For every fixed $\beta>0$ there is a deterministic classical algorithm producing a normalized open-boundary MPS $\Psi$ with

$$
\left\|\Psi-\frac{\operatorname{vec}(e^{-\beta H/2})}
{\|e^{-\beta H/2}\|_F}\right\|_2\le\epsilon
$$

in time polynomial in $n,1/\epsilon$ and the input bit length, for fixed $d,k,g,J_0,\eta,\beta$. In the vectorization each original site is paired with its copy. The bit model uses rational complex entries, or efficient precision access with the usual cost of reading the entries, and an efficiently computable fixed temperature parameter. Integer upper bounds for fixed constants suffice. An overall inverse square root of a positive rational is allowed to specify exact normalization.

In fact the decay hypothesis is used only for a uniform bound on the summed norms crossing every cut. No commutation, translation invariance or spectral gap is needed. The polynomial degree can be extremely large. This is a complexity result.

[Kim et al., Theorem 7 and the discussion in §II](https://arxiv.org/abs/2509.12014) give the existence of efficient MPS approximations and highlight the construction problem. The algorithm below combines a balanced recursion, [quantum belief propagation](https://arxiv.org/abs/0706.4094) at **half** the requested inverse temperature, and compression against a reference with a bounded Schmidt norm. The latter comparison controls repeated compression even if the computed vector differs from the exact one. No oracle for approximating MPSs or for partition functions is used.

## 1. Uniform cut bounds and a real-time filter

Write $b=\beta/2$. We can take constants at least one with

$$
B\ge J_0\left(1+\frac1{\eta-2}\right),\qquad K\ge d^{2k}B.
$$

There are at most $r$ pairs at distance $r$ across a fixed cut. Charging each crossing term at least once gives a sum at most $J_0\sum_{r\ge1}r^{1-\eta}\le B$. All interval restrictions and termwise scalings by numbers in $[0,1]$ inherit this bound. Expanding each crossing term in matrix units gives a sum of operators $A\otimes B'$ with total $\sum\|A\|\|B'\|\le K$. We also have $\sum_Z\|h_Z\|\le ng$.

For a vector on the doubled chain let $|x|_{p,c}$ be the Schatten $p$ norm of its coefficient matrix across spatial cut $c$ (the $\ell_p$ norm of the Schmidt values). $|x|_{2,c}=\|x\|_2$. Below we suppress $c$. Application of a product operator across the cut costs at most the product of the operator norms in every such norm, by left and right matrix multiplication.

Let $G$ be any Hamiltonian with the above bounds. On either leg of the vectorization, evolution by $e^{itG}$ or its transpose satisfies

$$
|U(t)x|_p\le e^{\theta K|t|}|x|_p,\qquad
1/p=(1+\theta)/2,\quad 0\le\theta\le1. \tag{1}
$$

For $p=1$, pass to the interaction picture for the two sides of the cut. The internal factors are local unitaries relative to the cut, and the remaining generator has induced norm at most $K$. Grönwall gives the bound. For $p=2$ it is an isometry. Interpolation of these two linear-map bounds gives (1). To see this directly, test the map on a unit $S_p$ matrix and pair the output with a unit $S_{p'}$ dual matrix, $1/p+1/p'=1$. In the singular value expansions of the input and of the dual functional's matrix (already adjointed in the trace), replace positive singular values $u,v$ by $u^{p(1+z)/2},v^{p'(1-z)/2}$, keeping zeros zero. The trace pairing is analytic in the strip. On its two boundaries the test norms are respectively $(2,2)$ and $(1,\infty)$ with norm at most one. The three-lines inequality at $z=\theta$ proves the interior bound.

For $G_s=G_0+sV$, $0\le s\le1$, use the following form of quantum belief propagation, see [Proposition 15 and formula (26)](https://arxiv.org/abs/2310.09182):

$$
X_s=e^{-bG_s},\qquad X'_s=\mathcal L_s X_s=-\frac b2(F_s X_s+X_s F_s),\qquad
F_s=\int_{\mathbb R}f_b(t)e^{-itG_s}V e^{itG_s}\,dt ,
$$

$$
f_b(t)=\frac{2}{b\pi}\log\frac{1+e^{-\pi|t|/b}}{1-e^{-\pi|t|/b}}
=\frac{4}{b\pi}\sum_{r\ge1,\ r\ {\rm odd}}\frac{e^{-\pi r|t|/b}}r. \tag{2}
$$

Its Fourier multiplier is $\tanh(b\omega/2)/(b\omega/2)$ with value one at zero. Multiplication by $-b(e^{-bE_i}+e^{-bE_j})/2$ gives the exponential divided difference at $E_i,E_j$, verifying the equation also in degenerate subspaces. The filter is a probability density, a mixture of two-sided exponential densities of rates $\pi r/b$ with weights $8/(\pi^2r^2)$. In particular

$$
\int f_b(t)e^{\pi|t|/(2b)}dt\le2,\qquad m_1=\int |t| f_b(t)dt\le b/\pi .
$$

## 2. A reference bound throughout the computation

Fix any spatial cut of any Hamiltonian $G$ with the above term bounds. In this paragraph let $V$ comprise exactly its crossing terms and let $G_0=G-V$. Choose a fixed rational $0<\theta<1$ so that $2\theta K\le\pi/(2b)$, and set $p=2/(1+\theta)$. By (1), left application of the conjugated $V$ in (2) costs at most $K e^{2\theta K|t|}$ in the cut norm. Right application uses the transpose on the copy, with the same bound. Consequently $\|\mathcal L_s\|_{p\to p}\le 2bK$. In Euclidean vector norm $\|\mathcal L_s\|_{2\to2}\le bB$, since $\|V\|\le B$.

At $s=0$ the normalized vectorized exponential is a product **across this cut**. Integrating the two differential inequalities, using the Euclidean bound also backwards, gives

$$
\left|\frac{\operatorname{vec}(e^{-bG})}{\|e^{-bG}\|_F}\right|_{p,c}\le e^{2bK+bB}. \tag{3}
$$

The cut was arbitrary. This argument can be rerun for every intermediate Hamiltonian, irrespective of which cut is currently being joined. The small positive $\theta$ is essential at low temperature. Using the nuclear norm directly in (2) might give a divergent majorant.

## 3. Compression with additive error against a reference

Suppose a current MPS $x$ has $\|x\|_2\le R_0$. Let $y$ be a reference vector with $|y|_{p,c}\le S_0$ at each cut. No representation of $y$ is required. At each cut of a left-to-right sweep, in the retained left space enlarged by the next site, project the current coefficient matrix $M$ on the left by an orthogonal projector $P$ of rank at most $D$ with

$$
\|(I-P)M\|_{\rm op}\le \sqrt{2/D}\,R_0. \tag{4}
$$

The best left singular subspace suffices, and a finite-precision alternative is given in §7. The new prefix lies inside the old prefix tensored with one site. Retained earlier ranks therefore never increase. In the full cut coordinates let $E$ be the discarded matrix. Its Frobenius norm is at most $R_0$ and its singular values satisfy (4). Thus
$\|E\|_{p'}\le \|E\|_{\rm op}^{\theta}\|E\|_F^{1-\theta}\le R_0(2/D)^{\theta/2}$.
For the vector $x_{\rm cur}$ just before this projection, orthogonality and Schatten duality give

$$
\|x_{\rm cur}-E-y\|_2^2 \le
\|x_{\rm cur}-y\|_2^2-\|E\|_F^2+2R_0 S_0(2/D)^{\theta/2}.
$$

Here discarded matrices are identified with vectors. So a sweep over at most $n$ cuts raises the **distance** to $y$ by at most $\delta$, provided

$$
D\ \ge\ 2(2nR_0 S_0/\delta^2)^{2/\theta}. \tag{5}
$$

This also holds at $\theta=1,p=1$. Orthogonal projection never increases the vector norm. The bound has coefficient one on the preexisting distance, avoiding an exponential loss over the number of sweeps. Rounding after the sweep by Euclidean error $\delta'$ adds at most $\delta'$.

## 4. Real-time work at logarithmic times

Given a polynomial-bond MPS $x$ of bond $D_0$ and norm at most a constant $R_0\ge1$, one can compute an MPS within distance $\delta\le1$ of $e^{itG}x$ on either leg, or the transposed version, in time polynomial in $n,D_0,1/\delta,e^{K|t|}$ and the input bit length. The following elementary implementation suffices.

1. Take a first-order unitary product formula with $q=\lceil 1+4R_0(ng)^2t^2/\delta\rceil$ slices. The operator error is at most $t^2(\sum_Z\|h_Z\|)^2/q$. This follows by integrating the commutator error for a two-factor splitting, bounded by half the squared step times the commutator norm, and telescoping unitary products over terms and slices. Thus its effect is at most $\delta/4$.
2. Let $M$ be the total gate count (skip empty evolutions). For a reference use the **exact product-formula** trajectory from the given $x$. Initially its nuclear norm across any cut is at most $R_0\sqrt{D_0}$. Each gate internal to one side preserves that norm. A crossing gate costs at most $\exp(d^{2k}\|h_Z\||t|/q)$ by the generator estimate of §1. Thus even within a slice every reference nuclear norm is at most $S_1=R_0\sqrt{D_0}e^{K|t|}$.
3. Apply one gate at a time and sweep after each one. Use (5) with $\theta=1$, norm bound $R_0+2$, reference bound $S_1$ and tolerance $\delta/(4M)$. Allow another $\delta/(4M)$ each for the effect of approximating the gate and for rounding the sweep output. Unitary invariance and §3 sum these errors to at most $3\delta/4$, also verifying the norm bound by induction. The required retained rank is fixed **once from $D_0$** for the whole evolution. A gate on even widely separated sites has a sum of at most $d^{2k}$ product terms and causes only this constant factor of temporary rank growth.

This proves the subroutine without assuming efficient evolution of arbitrary entangled states given implicitly. The MPS supplied as input is available explicitly.

## 5. Computing a derivative on a supplied MPS

Now $V$ denotes the collection of terms joining two consecutive subintervals. Given an MPS $x$ of bounded norm $R_0$ and bond $D_0$, approximate $\mathcal L_s x$ in Euclidean norm to $\rho\in(0,1]$. This costs polynomial time in $n,D_0,1/\rho$ and input bit length.

Here are explicit quadrature budgets. Take $\zeta=\rho/[64(1+b)(1+B)(1+R_0)]$. In (2) retain odd $r\le\lceil 2/\zeta\rceil$, losing mass at most $\zeta$ by the inverse-square tail. Restrict to $|t|\le T$ where $T\ge(b/\pi)\log(2/\zeta)$, rounded up by at most a constant. The lost mass is at most $\zeta$. Partition each half into bins of width at most $\zeta/(1+2ng)$. Use a point of each bin, with its mass computed by differences of exponentials in the retained mixture. Moving the conjugated $V$ by time $\Delta t$ costs at most $2ngB|\Delta t|$ in operator norm. For $N_t$ bins, round the nonnegative masses down or approximate them by nonnegative rationals to total absolute error at most $\zeta$ using error $\zeta/N_t$ per bin. In particular their sum is at most two. Both the omitted and discretized contributions together cost at most $4bBR_0\zeta$. The logarithmic singularity at zero never has to be evaluated.

Each conjugated term acting on one leg uses a real-time run, an application of $V$ as a sum of polynomially many product operators, and another real-time run. On the copy leg use the transposed product in reversed order. Give each run error at most $\zeta$ and apply the rational $V$ exactly. The error per term is at most $(B+1)\zeta$. Norm bounds for these runs are fixed, for example $R_0$ and $B(R_0+1)+1$. The bond for the second call is polynomial because the first call has polynomial bond, there are at most polynomially many summands in $V$, and $T=O(1+\log(1/\rho))$ at fixed parameters. Sum the bin contributions on both legs by direct sums of MPSs. Approximate the scalar $b$ with absolute error at most $\zeta$ and use exact rational additions. The displayed budgets leave total error below $\rho$. The output has polynomial bond before the next outer sweep. Crucially there are only **two** consecutive real-time calls per branch of this sum. A new derivative always starts at the outer bond cap.

## 6. Balanced recursion and accuracy

Split each interval as evenly as possible. At a leaf compute the normalized vectorization of its single-site exponential. At an internal node take the tensor product of the two child outputs and integrate from $s=0$ to 1, switching on exactly the terms $V$ crossing the split within that interval. The exact comparison path is

$$
y_s=\operatorname{vec}(e^{-bG_s})/\|e^{-bG_0}\|_F,\qquad
G_s=H_{\rm left}+H_{\rm right}+sV .
$$

In particular $y_0$ is the tensor product of the exact normalized child states. The denominator defines only the reference and is never computed. Fix constants

$$
L\ge\max(1,bB),\quad R\ge e^L,\quad S\ge R e^{2bK+bB},\quad
C_E\ge 1+R(L^2+2bB^2m_1).
$$

Take convenient integer upper bounds. Uniformly, $R^{-1}\le\|y_s\|_2\le R$ and (3) gives $|y_s|_{p,c}\le S$ at all cuts. Duhamel's formula for real-time unitaries yields $\|\mathcal L_s-\mathcal L_{s'}\|_{2\to2}\le 2bB^2m_1 |s-s'|$. Thus the local Euler defect over a step $1/N$ is at most $C_E/N^2$ by integrating $y'_s=\mathcal L_s y_s$.

Set $h=\lceil\log_2 n\rceil$, $F=10R^2$, and

$$
u=\frac{\min(1,\epsilon)}{8RF^{h+2}},\qquad
N=\lceil 4R C_E/u\rceil,\qquad \delta=u/(4RN).
$$

Use one outer bond cap $D$ from (5) with $R_0=6R$, $S_0=S$ and tolerance $\delta$. At every internal node run the following loop.

1. Start $x$ at the product of the approximate child vectors.
2. For $j=0,\ldots,N-1$, compute $z$ to distance $u/(4R)$ from $\mathcal L_{j/N}x$ by §5. Form $x+z/N$, sweep to cap $D$ and round with additional distance at most $\delta$. Use the result as the next $x$.
3. Normalize the terminal vector, to error $u$ at nonroot nodes. Use exact normalization at the root. Compute leaves to distance $u$ (with exact final normalization if the tree is a single leaf).

If the initial distance at a node is $E_0$, each step multiplies the existing distance by at most $1+L/N$ and adds at most $C_E/N^2+3\delta$. The three tolerances cover the scaled derivative error, the sweep and rounding. The distance at the end, or at any intermediate step, is at most

$$
R E_0+R(C_E/N+3N\delta)\le R E_0+u.
$$

To check the norm budget without circularity, a child error at most $e\le1$ implies product error at most $3e$ by the tensor product triangle inequality. The displayed bound with $E_0\le3$ and $\|y_s\|\le R$ keeps even the vector just before each sweep below $6R$ by induction, using the same estimate with that sweep's last two errors omitted. Equivalently each pre-sweep norm is bounded by the iteration starting at 4 with multiplier $1+L/N$ and additive $2\delta$.

Normalization against a nonzero target $y$ costs at most $2/\|y\|$ times the distance when the computed vector is nonzero. Therefore a node's normalized error is at most $6R^2 e+(2R+1)u$. Inductively a subtree of height $j$ has error at most $F^{j+1}u$, starting at height zero. Indeed $6R^2+2R+1\le F$, and the chosen $u$ keeps $3R F^{h}u+u<1/(2R)$ at each nonleaf before normalization. Thus normalization is always defined, the induction closes, and the root error is below $\epsilon$ with slack.

The tree has fewer than $2n$ nodes, and $F^h$ is polynomial in $n$ for fixed parameters. All ranks, step counts, quadrature sizes and inverse tolerances are polynomial. For example one may take $\theta$ to be the reciprocal of a sufficiently large fixed integer, so that the exponent in (5) is an integer. All rank caps may be rounded up, using rational upper bounds on square roots and exponentials. In §4 an integer power of two of size $\exp(O(1+K|t|))$ suffices. In particular no polynomial rank increase is composed recursively through all levels: each outer step returns to the same $D$, and joining two subintervals by a tensor product adds a bond of dimension one.

## 7. Implementing the sweeps in polynomial bit complexity

A gap between consecutive Schmidt values is unnecessary. Here are details to avoid an exact singular-vector oracle. Each sweep reads an explicit rational MPS of polynomial bond and polynomial bit length.

* Maintain an isometry into the physical prefix, in factored form. At the next site enlarge by its local dimension (at most $d^2$). Contract the input with the adjoint of this enlarged isometry. The rectangular coefficient matrix $M$ need never be written out. Its $m\times m$ left Gram matrix $G=MM^*$ is obtained by ordinary double-layer MPS contraction, leaving only the two prefix indices open, with $m\le d^2D$ (use the current cap). Projection in these coordinates is the full projection used in §3. If $m\le D$ retain all columns.
* Otherwise rotate $G$ by rational unitaries until the off-diagonal Frobenius norm is at most $R_0^2/D$. Retain the $D$ columns with largest transformed diagonal entries. The largest discarded diagonal entry is at most $\operatorname{Tr}(G)/D\le R_0^2/D$. The discarded principal block has norm at most $2R_0^2/D$, proving (4). The chosen columns form the next isometry. At the last site contract the retained prefix against the input, keeping the final coefficient vector.
* For the rotation step, while above tolerance pick a largest off-diagonal entry. Its magnitude is at least the off-diagonal norm divided by $m$. A two-coordinate Jacobi rotation reducing that entry to at most half its magnitude decreases the squared off-diagonal norm by at least a $3/(2m^2)$ fraction. Indeed the off-block paired squares are preserved. The starting off-diagonal norm is at most $R_0^2$, so $O(m^2\log(2D))$ rotations suffice. Exact rational tests use squares.
* Such a rational unitary can be found even by a polynomial search. A phase on one coordinate and a real planar rotation suffice to diagonalize a two-by-two Hermitian matrix. For both circles use rational points $((1-t^2)/(1+t^2),2t/(1+t^2))$ with $t$ on a uniform grid in $[-1,1]$, including also their negatives. The parameterization has speed at most two and those arcs cover the circle. With grid spacing at most $1/(100mD)$ the resulting product is within $4/(100mD)$ in operator norm of an exact diagonalizer. The transformed entry error is at most twice this distance times $R_0^2$, below half the selected magnitude. Search the finite pairs until the decrease test holds. Small diagonal gaps cannot make the work larger.
* Within a sweep the isometries have polynomial bit size independently of the incoming entries: each is built from polynomially many such rational rotations. Use common denominators per tensor. Exact contractions of polynomial-length chains have polynomial bit cost, since denominators multiply once per layer and the logarithm of the number of paths is polynomial. The last coefficient vector can be rounded to a dyadic grid with prescribed Euclidean error using $O(\log(m+2)+\log(1/\delta)+\log(R_0+2))$ fractional and magnitude bits, with a fixed safety factor. The prefix is isometric, so this is the actual vector error. Thus repeated sweeps reset the bit sizes as well as ranks.

The same reasoning handles sums by block tensors and products between sweeps. A fixed-size local gate can be computed to any required inverse-polynomial operator accuracy by rational Taylor approximation with scaling, or directly using the bounded time steps. Exponential mixture weights in §5 have polynomial-size arguments and require only inverse-polynomial absolute errors. Bin lengths may be rational. For nonroot normalization use an inverse square root to sufficient precision on the final coefficient vector and round it. The lower norm bound of §6 gives uniform control. At the root keep the rational vector and its exact positive normalization factor. A single-site exponential can likewise be approximated and then normalized, using its fixed lower norm bound. The total bit cost is polynomial.

If the terms are supplied by precision oracles, round them Hermitian first so that the summed operator error is smaller than $\epsilon/(8(1+b))$, and below one. This uses inverse-polynomial individual precision. Along the path from the true to the rounded Hamiltonian (2) bounds the normalized vector derivative by twice $b$ times the summed error. Hence this preprocessing uses at most $\epsilon/4$. Increase the cut and per-site bounds by one and request accuracy $\epsilon/2$ in the rational algorithm. The same argument, or direct scalar precision in the elementary operations, covers the fixed efficiently computable $b$. For example choose a rational $b'$ with $|b-b'|\le\epsilon/[16(1+ng)]$ and $b'>0$, using $\epsilon$ capped at one. The normalized vector changes by at most $2ng|b-b'|$ for the original Hamiltonian. Constants may be chosen for a fixed upper bound on $b,b'$.

## 8. Scope and checks

The argument is uniform for fixed temperature and interaction bounds. It does not yield a practical low-temperature exponent, efficient dependence on $\beta$, or a conclusion at $\eta=2$. The earlier [long-range Gibbs algorithm](https://arxiv.org/abs/2409.02819) and the spectral bounds of [Kim et al.](https://arxiv.org/abs/2509.12014) motivate the question. The constructive step here is to solve bounded cut perturbations in a logarithmic-depth tree, with filtered real-time calls of logarithmic duration and a separate, stable outer truncation. The small tests in [verify.py](verify.py) are consistency checks only. The four-site recursion uses a dense spectral filter as a reference. The separate two-site merge uses finite mixture bins, product gates on the two legs and MPS sweeps, with the exact thermal state used only for comparison. These tests do not implement the asymptotic worst-case parameter choices. The error and runtime claims use the bounds above.
