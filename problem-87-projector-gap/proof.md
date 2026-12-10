# A uniform lower bound of 1609/6150 at the spin-2 projector endpoint and extensive first-order splitting

Denis Titov, independent researcher. Physics Commons Problem 87, 11 December 2026.

Let $X_i=\mathbf S_i\cdot\mathbf S_{i+1}$, where each spin is two, and let $p_i$ project two adjacent sites onto total spin four. We use one term per bond on a periodic ring. Write $H_0=\sum_i p_i,\ V=\sum_i X_i,\ H_t=(1-t)H_0+tV$. The gap is measured above the entire ground eigenspace.

**Theorem 1.** On every periodic ring of length $L\ge13$, the gap of $H_0$ is at least
$$
                         \frac{1609}{6150}=0.26162601626\ldots.
$$
In particular this holds at every even $L\ge14$ in the benchmark. The published bound in the problem statement is $0.128138$ at the same coupling, in the same units. The ratio is approximately 2.042. [Knabe, Theorem 2.1](https://doi.org/10.1007/BF01019721) · [OpenPhysics-Bench](https://openrsi.foundation/openrsi-physics/#task-frontier-haldane-s2)

**Theorem 2.** Let $P$ be the ground-space projection of $H_0$ on an even ring $L\ge4$. The diameter $W_L$ of the spectrum of $PVP$ restricted to this space is strictly greater than $L/2+2$. In fact
$$
 \liminf_{L\to\infty,\ L\ {\rm even}}\frac{W_L}{L}
 \ \ge\ \frac92-\frac{7/16+\sqrt6/8}{(1/4+1/\sqrt6)^2}
 \ =2.7836326\ldots .
$$
These are slopes at $t=0$ at fixed length. First-order splitting of a degenerate band does not determine the smallest energy spacing within that band. A gap at a fixed $t>0$, including the Heisenberg endpoint, remains open here.

## 1. Lifting a finite block to the periodic chain

Give six consecutive projectors weights $c=(10,14,16,16,14,10)$. Let $B_x=\sum_{j=0}^5 c_j p_{x+j}$ and $s_d=\sum_{j=0}^{5-d}c_jc_{j+d}$. The successive correlations are $1104,984,768,516,280,100$, and $\sum c_j=80$. If the seven-site open block has positive spectrum at least $\gamma$, then $B_x^2\ge\gamma B_x$. All neighboring anticommutators in $\sum_x B_x^2$ have coefficient exactly $s_1$. For disjoint bonds the two projections commute, so their anticommutator is positive. Its coefficient is at most $s_1$, including zero for pairs too far apart. At $L\ge13$ a pair in a block is counted at only one oriented separation up to five. Using $p_i^2=p_i$ gives
$$
   80\gamma H_0\ \le\ \sum_x B_x^2
               \ \le\ 984 H_0^2+120 H_0 .
$$
Taking an eigenvector of positive energy and dividing by its energy proves the bound $(80\gamma-120)/984$. The zero energy exists by the bracket construction in §2. The all-up vector has energy $L$, so a positive eigenvalue exists as well. This is a weighted finite-size argument of the Knabe and Gosset–Mozgunov kind. [Weighted finite-size methods](https://arxiv.org/abs/1512.00088)

## 2. The finite block and its exact kernel

Use monomials $u^{4-a}v^a$, $0\le a\le4$, with squared norm $1/\binom4a$. Diagonal restriction of two spinors is multiplication of their polynomials. Its adjoint identifies the top-spin line at each magnetic weight. In the orthonormal basis the matrix element of a bond projector from $(a,b)$ to $(c,d)$ is zero unless $a+b=c+d$, and otherwise equals
$$
             \frac{\sqrt{\binom4a\binom4b\binom4c\binom4d}}{\binom8{a+b}}.
$$
This also follows by symmetrizing eight spin-half factors. The kernel on a bond consists of polynomials divisible by the invariant bracket $[ij]=u_i v_j-v_i u_j$. Indeed, vanishing on coincident spinors implies vanishing on proportional spinors by homogeneity. On the affine chart of nonzero $u_i,u_j$ this is division by the difference of the two slopes. The bracket is irreducible and coprime to the chart denominators, giving divisibility in the full polynomial ring.

Every weight $c_j$ is positive. Thus a vector in the open-block kernel has one bracket on every bond. Distinct brackets are nonassociate irreducibles. Their product divides the polynomial, and multiplication by it gives a bijection from the residual polynomials onto the kernel. At seven sites the residual degrees are $3,2,2,2,2,2,3$. The middle-weight multiplicity is the coefficient of $z^8$ in $(1+z+z^2+z^3)^2(1+z+z^2)^5$, namely 624. The original seven-site zero-magnetization sector has dimension $\operatorname{coeff}_{z^{14}}\,(1+z+z^2+z^3+z^4)^7=8135$. Every SU(2) irreducible in this integer-spin system has a zero-weight vector, and the block commutes with SU(2). Consequently every eigenvalue occurs in this 8135-dimensional sector. The bracket description is part of the classical valence-bond construction. [Affleck, Kennedy, Lieb and Tasaki](https://doi.org/10.1007/BF01218021) · [Knabe](https://doi.org/10.1007/BF01019721)

## 3. An integer certificate for the open gap

The script constructs a trial subspace numerically, then certifies its dimension and lower bound by integer calculations. The proof needs no accuracy assumption about an eigensolver. The program can be rerun using integer dot products for every acceptance test. [Verifier](verify.py) · [Recorded numbers](verification.json)

Site reflection and simultaneous reversal $a\mapsto4-a$ are commuting involutions. Both preserve the zero sector and the palindromic block. Split it according to their two characters. Take the normalized signed sum of the words in each orbit, omitting an orbit if its stabilizer has a negative character. For representatives $x,y$, the entry from the orbit of $x$ to that of $y$ equals $\sqrt{|O_x|/|O_y|}$ times the signed sum, over transitions from $x$ landing in $O_y$, of the bond entries in §2. This follows by changing variables in the sum over source words and using invariance of the block.

Set $S=2^{22}$. An integer symmetric matrix $M$ approximates $S B$ in each sector. For the lower triangle the program floors the magnitude of each signed transition after multiplying by $S$; all square-root floors use integer square roots. The upper triangle is filled by reflection. At most 30 transitions leave any representative. Each entry error before division by $S$ is at most 30 and each row has at most 30 possible nonzero columns, also after reflection because the physical transition relation is reversible. Therefore
$$
                       \|B-M/S\|_2 \le 900/S.
$$

Let $q=2^{23}$. From any candidate positive-eigenvalue columns, form an integer matrix $Q$ by rounding after multiplication by $q$, and an integer diagonal $D$ by rounding the proposed energies after multiplication by $S$. Set $C=Q/q,\ d=D/S$. The code computes
$$
 \delta=\|C^*C-I\|_\infty,\qquad
 \rho=\max(\|(M/S)C-Cd\|_1,\|(M/S)C-Cd\|_\infty),
$$
using induced row and column norms. The first matrix is symmetric, so its operator norm is at most $\delta$. The second has operator norm at most $\rho$. In each sector $\delta<1$; the singular values of $C$ lie between $1-\delta$ and $1+\delta$. For every vector $w$ in its column space,
$$
   \|Bw\| \ \ge\
   \left[\frac{(1-\delta)\min d-\rho}{1+\delta}-900/S\right]\|w\|.
$$
To see this, write $w=Cv$, first bound $\|(M/S)Cv\|$ from below by $\|Cd v\|-\rho\|v\|$, then use the rounding bound. All numerators are positive in the certified application. The min-max principle for $B^*B$, followed by positivity of $B$, gives at least $\operatorname{rank}C$ eigenvalues of $B$ above or equal to the displayed bound.

| Reflection, reversal | Sector size | Certified columns | Local lower bound, rounded down |
|---|---:|---:|---:|
| +, + | 2079 | 1910 | 4.949 |
| +, − | 2016 | 1865 | 4.718 |
| −, + | 1989 | 1846 | 4.817 |
| −, − | 2051 | 1890 | 4.980 |

The four column counts sum to 7511, exactly $8135-624$. This count excludes every additional low positive level, including in the presence of degeneracies. Thus $\gamma=2359/500$ works, giving Theorem 1. Integer overflow bounds are checked in the program. The quicker Gram-product option also computes integer dot products in a range in which every product and partial sum is exactly representable in binary64; the recorded result was separately reproduced in integer-only mode.

## 4. Two states in the degenerate band

On the ring the product of brackets $J=\prod_i[i,i+1]$ intertwines SU(2) and gives a bijection from a tensor product of $L$ spin-one spaces to $\ker H_0$. In particular its largest-spin sector $S_{\rm tot}=L$ occurs once. The state $\phi=J\prod_i u_i^2$ is its highest-weight vector. SU(2) invariance makes the expectation of $V$ in $\phi$ an actual eigenvalue of the compression on this sector. The singlet $\psi=J^2$ also lies in the kernel.

For a simple finite bound, sum the squares of each component of $\mathbf S_i+\mathbf S_{i+1}-2\mathbf S_{\rm tot}/L$. This gives $\sum_i(\mathbf S_i+\mathbf S_{i+1})^2\ge4\mathbf S_{\rm tot}^2/L$. Hence the expectation of $V$ in $\phi$ is at least $-4L+2$.

For the singlet, the spin-coherent-state norm is a spherical integral with factor $(1-u)^2$ per bond, where $u=\mathbf n_i\cdot\mathbf n_{i+1}$. The spin coherent-state resolution of the identity has upper symbol $3\mathbf n$ for a single spin of size two. This follows by rotational covariance and tracing against $S^z$, since the coherent expectation is $2n_z$ and the spherical mean of $n_z^2$ is $1/3$. Thus the nearest-neighbor energy per bond equals nine times the mean of $u$. In the normalized rotationally invariant transfer kernel the eigenvalues in angular momentum sectors $0,1,2$ are $1,-1/2,1/10$, obtained by integrating the Legendre polynomials against $(1-u)^2$. Higher sectors vanish. With one insertion of $u$ the corresponding eigenvalues are $-1/2,2/5,-1/5$. The periodic trace gives
$$
 \frac{\langle V\rangle_\psi}{L}
 =9\frac{-1/2+(6/5)(-1/2)^{L-1}-(1/10)^{L-1}}
           {1+3(-1/2)^L+5(1/10)^L}.
$$
At even $L$ this is strictly below $-9/2$ and tends to $-9/2$. The finite diameter estimate follows. This coherent-state transfer method is classical. [Arovas, Auerbach and Haldane](https://doi.org/10.1103/PhysRevLett.60.531)

For the sharper asymptotic claim, in the polynomial basis the three nonzero bond matrices of $\phi$, in order of increasing down occupation, are $E_{10},\,\operatorname{diag}(1,-1),\,-E_{01}$. They follow by choosing one of the two monomials of each bracket. The norm transfer $T$ and the two-site $X$-insertion $D$, in virtual pair order $00,01,10,11$, are
$$
 T=\begin{pmatrix}1/4&0&0&1/6\\0&-1/4&0&0\\0&0&-1/4&0\\1&0&0&1/4\end{pmatrix},
 \quad
 D=-\tfrac7{16}I-\tfrac14 E_{0,3}.
$$
One obtains $T=\sum_k(A^k\otimes A^k)/\binom4k$ and
$D=\sum_{klmn} X_{kl,mn}(A^k A^l\otimes A^m A^n)/(\binom4k\binom4l)$.
The independent rational checker forms both matrices from spin raising and lowering. The energy on the top multiplet per site is $\operatorname{tr}(DT^{L-2})/\operatorname{tr}(T^L)$. The largest eigenvalue of $T$ is $\lambda=1/4+1/\sqrt6$. It is simple and strictly dominant in modulus. Its spectral projector has $00,11$ block $\tfrac12\left(\begin{smallmatrix}1&1/\sqrt6\\\sqrt6&1\end{smallmatrix}\right)$. The energy density therefore tends to $(-7/16-\sqrt6/8)/\lambda^2$. Subtract the singlet trial energy density to obtain Theorem 2. Ordinary finite-dimensional degenerate perturbation theory identifies $P(V-H_0)P=PVP$ with the first-order energy slopes. [Independent exact checks](crosscheck.json)

The official task scores the interpolation parameter $t$. The strengthened gap coefficient at $t=0$ and the derivative result are proposed for mathematical review. The package contains three auxiliary Lean lemmas on the scalar implications used above. [Lean lemmas](GapAlgebra.lean) · [Official benchmark](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-haldane-s2)
