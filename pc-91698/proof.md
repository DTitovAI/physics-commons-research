# Escape of short strings and spectral bounds for one repeated two-qubit gate

Denis Titov · [PC-91698](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91698) · partial result

## 1. Statements

Use exactly the two-layer circuit and the quotient by even translations in the question. Complexify the coefficient space to $\mathcal K=\ell^2$ of the nonidentity classes. Write $P_L$ for projection onto site lengths at most $L$, and $E_G$ for the phase spectral resolution of the period $T_G$ on this space. Let
$$
G_*=\mathrm{SWAP}\,\mathrm{CZ}\,(H\otimes H)
$$
with $H$ the normalized Hadamard gate. Distance $\delta=\|G-G_*\|$ uses operator norm. Below $C$ denotes a universal finite constant.

* For **any** gate $G$, phase $\theta$ and angular radius $0\le w\le\pi$,
$$
\|P_L E_G([\theta-w,\theta+w])P_L\|
\le C(L+5)(w+\sqrt{\delta}). \tag{1}
$$
In particular every normalized square-summable eigenvector near $G_*$ must have at least half its squared mass beyond site length $c/\sqrt\delta$ for sufficiently small positive $\delta$, with some absolute $c>0$. This applies to perturbations in all gate directions. At $G_*$ the finite-length minimum residual at any unit phase is of order $1/L$.
* For Haar-almost every gate in **the full $U(4)$**, eventually in $L$,
$$
\sigma_L(G):=\min_{v=P_Lv,\ \|v\|=1}\|(I-T_G)v\|
\ \ge\ \exp[-C L4^L\log(L+1)]. \tag{2}
$$
A normalized conserved vector would have tail norm at least $\sigma_L(G)/4$ at every length. This gives an almost-sure exclusion for sufficiently fast double-exponential tails, including tail bounds $O(\exp(-b^L))$ with $b>4$.
* For almost every gate within the independently locally rotated controlled-phase SWAP family of Section 5 the whole coefficient-space spectrum is absolutely continuous. At each such reference gate (1) holds with its own constant depending on $G_0,L$, with $\delta=\|G-G_0\|$. That reference family has zero ambient Haar measure.

These are quantitative restrictions. Neither (1) away from its reference nor (2) excludes all positive exponential decay rates. The Haar question for the tails stipulated in PC-91698 stays open in this work.

### Context

[De Roeck, Hannani and Mehta](https://arxiv.org/abs/2612.44921), Theorem 3, Corollary 4 and the discussion after (6), use finite-radius analyticity and a spreading Clifford example. They ask about the size of the truncation error. We quantify a finite-length residual and bound spectral concentration even for perturbations that break the exact propagation rule. The polynomial representation of Clifford propagation is standard, see [Sommers, Huse and Gullans](https://arxiv.org/abs/2210.10808). We use the degree span of a cyclic matrix for a uniform last-return bound. On the dual-unitary locus there is related prior work on fixed-width solitons by [Holden-Dye, Masanes and Pal](https://arxiv.org/abs/2312.14148) and on generic mixing of local correlations by [Foligno and Bertini](https://arxiv.org/abs/2408.16750), Theorem 1 and its discussion. We do not claim generic local mixing itself as a new phenomenon. Section 5 gives the coefficient-space reduction and extends the perturbation estimate off this locus.

## 2. A uniform last return

One layer $D_G$ acts on pairs $(2j+1,2j+2)$, called cells. It fixes the two-site identity and is orthogonal on the 15 traceless Pauli directions in normalized Hilbert–Schmidt norm. In the even-translation quotient decompose by the finite nonempty set of occupied cells up to translation. Each summand is a tensor product of the 15-dimensional maps. This proves unitarity without imposing a finite ring. A shift $\tau$ to the right by one site permutes the classes. Thus $S_G=\tau D_G$ is unitary and $S_G^2=T_G$ since $\tau^2$ acts trivially. In particular $T_G$ increases length by at most four sites.

For the Clifford gate $G_*$ ignore Pauli signs and write the two bits at a site as $(a,b)$ for $X^a Z^b$. Encode a string by a Laurent polynomial column $(a,b,c,d)^t$ over $\mathbb F_2$ in cell variable $z$, with the last two entries for the second site of each cell. The half step acts by
$$
M(a,b,c,d)^t=(zb,z(a+d),d,c+b)^t.
$$
Indeed $H$ exchanges the two bits, CZ adds the opposite first bit to each second bit, and SWAP followed by the shift moves the first stream forward one cell. Directly,
$$
\det(\lambda I-M)=\lambda^4+(1+z+z^2)\lambda^2+z^2.
$$
This is irreducible over $\mathbb F_2(z)$. The quadratic in $y=\lambda^2$ has no rational root: a root must be a polynomial divisor of $z^2$ and none of $1,z,z^2$ works. Its root in the separable quadratic extension has nonsquare trace $1+z+z^2$ (the derivative is nonzero). The trace of a square is a square, so adjoining the square root doubles the degree again.

For every nonzero column $v$ the matrix
$$
K_v=[v,Mv,M^2v,M^3v]
$$
is therefore invertible over the rational function field. Otherwise a nonzero polynomial of degree at most three annihilates $v$, contradicting coprimality with the characteristic polynomial. Suppose both $v$ and its image after $t\ge0$ half steps have site length at most $L$. Normalize their minimum occupied cells separately to zero and call the resulting columns $v,u$. Each has degree at most $r=\lfloor L/2\rfloor$. For some integer $j$,
$$
(\det K_v) M^t = z^j K_u\,\operatorname{adj}(K_v).
$$
The span from lowest to highest power over the entries on the right is at most $(r+3)+(3r+6)=4r+9$, by adding the three largest column degrees for a minor. The left has span at least $t$: both the constant and the leading coefficient matrices of $M^t$ are nonzero. The constant coefficient of $M$ acts by an exchange on the second-site subspace, and its leading coefficient does so on the first-site subspace. Multiplication by a common nonzero scalar polynomial cannot decrease the span. Hence $t\le4r+9$.

Since Clifford evolution is a signed permutation, writing $U=T_{G_*}$ and $m=L+5$ gives
$$
P_L U^s P_L=0\qquad (|s|\ge m). \tag{3}
$$
In particular for $v=P_Lv$ of norm one and $|\lambda|=1$, telescoping gives $\|(U-\lambda)v\|\ge\sqrt2/m$. Conversely use a one-site Pauli and its first $J-1$ iterates, $J=1+\lfloor(L-1)/4\rfloor$. They are orthonormal, as a repetition up to sign would give arbitrarily late returns. All have length at most $L$. Weight the $j$th iterate by $\lambda^{-j}\sin(\pi(j+1)/(J+1))$ for $0\le j<J$ and normalize. The residual is $2\sin(\pi/(2(J+1)))$ by the elementary Dirichlet difference identity. This gives the matching order.
## 3. A spectral estimate stable under unrestricted perturbations

On strings of length at most $K$, the difference of one layer for two gates of distance $\delta$ has norm at most $2(K+1)\delta$: use the occupied-cell decomposition and telescope the tensor products, with single-cell error at most $2\delta$. Consequently
$$
\|(T_G-U)P_K\|\le C(K+1)\delta,\qquad
\|(T_G^m-U^m)P_K\|\le C m(K+4m+1)\delta . \tag{4}
$$
These estimates use only locality and hold with any second gate.

Take $\|v\|=1$, $v=P_Lv$ and put $A=e^{-im\theta}U^m$, $B=e^{-im\theta}T_G^m$. For $p_i(Z)=I+Z+\cdots+Z^{i-1}$, (3) implies $\|p_i(A)v\|=\sqrt i$. This vector lies in site lengths at most $L+4mi$. The important point is to keep each prefix together in
$$
p_N(B)v-p_N(A)v=\sum_{i=1}^{N-1}B^{N-1-i}(B-A)p_i(A)v .
$$
Thus by (4)
$$
N^{-1}\|p_N(B)v\|\le N^{-1/2}(1+C\delta m^2 N^2).
$$
On the indicated spectral arc the real part of the normalized scalar sum is at least $1/2$ when $Nm w\le1$. If $m(w+\sqrt\delta)\le1$ and positive, choose $N=\lfloor 1/[m(w+\sqrt\delta)]\rfloor$ and square the estimate via the spectral theorem. For zero take the limit in $N$, and for larger arguments use the trivial bound one. Taking the supremum over $v$ proves (1). For a normalized eigenvector $c$ in that arc, $\|P_Lc\|^2\le\|P_LE_GP_L\|$ with $E_G$ evaluated on the arc. This gives the length assertion by taking a sufficiently small fixed multiple of $\delta^{-1/2}$ and rounding down.

## 4. Quantitative truncation for full Haar measure

There are $d_L=6\cdot4^{L-1}$ classes through length $L$: choose the first parity and nonidentity Pauli, then allow padding on the right. Write $D=(I-T_G)P_L$ as a matrix with $d_L$ columns and rows through length $L+4$. Let $g(G)=\det(D^*D)$. By (3) this is positive at $G_*$ and there it is an integer, so $g(G_*)\ge1$. Always
$$
0\le g(G)\le4^{d_L-1}\sigma_L(G)^2 . \tag{5}
$$

Work in the Cayley chart $G=G_*(I+iH)(I-iH)^{-1}$ for Hermitian $H$. The missing set (relative eigenvalue $-1$) is Haar-null, for example by rotating with a uniform scalar phase. Haar measure has bounded density on every compact coordinate ball by smoothness. On a ray $H=tY$, $0\le t\le1$, $\|Y\|_{\rm HS}\le R$, put
$$
p(t)=\det(I-itY)\det(I+itY),\qquad 1\le p(t)\le(1+R^2)^4.
$$
Each single-cell conjugation entry is a polynomial of degree at most eight divided by $p$. At most $B_L=2L+4$ active cells in total are needed across the two layers for any input column: the first layer uses at most $L+1$ and the second at most $L+3$. Thus $D$ has a common denominator $p^{B_L}$ and numerators of degree at most $8 B_L$, including the identity term. Therefore
$$
Q(t)=p(t)^{2B_Ld_L}g(G(t)),\qquad N_L=16 B_L d_L
$$
give a polynomial of degree at most $N_L$, with $Q(0)\ge1$.

Here is the interpolation bound used below. If $\deg Q\le N$, $N\ge1$, and $|Q(0)|\ge1$, the length of $\{t\in[0,1]:|Q(t)|\le u\}$ is at most $2e\,u^{1/N}$. For positive length $s$ select $N+1$ points of that closed set at successive mass fractions $j/N$ including its endpoints. Distances are at least $s|j-k|/N$. Interpolation at zero bounds $1$ by
$$
u(N/s)^N\sum_{j=0}^N \frac1{j!(N-j)!}\le u(2e/s)^N .
$$

If $\sigma_L(G)<(L+1)^{-2N_L}$, (5) gives $|Q(t)|\le [C_R(L+1)^{-4}]^{N_L}$ for a constant depending only on the chart radius. The interpolation bound and polar integration in the real 16-dimensional coordinate ball (radial weight proportional to $t^{15}$) give probability $O_R((L+1)^{-4})$ there. Borel–Cantelli and a countable exhaustion by balls prove (2). In fact $2N_L\le288 L4^L$ for $L\ge1$.

For a unit fixed vector $c$, $\sigma_L\|P_Lc\|\le 2\|(I-P_L)c\|$ from truncation. Either $\|P_Lc\|\ge1/2$ or the tail exceeds $1/2\ge\sigma_L/4$. This gives the claimed tail condition. Its scale reflects the number of columns in the determinant. It is too small to contradict an ordinary exponential upper bound.
## 5. Dual-unitary references and their neighborhoods

Take
$$
G_0=(u_1\otimes u_2)\,\mathrm{SWAP}\,\mathrm{diag}(1,1,1,e^{i\phi})(v_1\otimes v_2)
$$
with the one-qubit rotations independently Haar and the angle absolutely continuous on the circle. The statement is for the same sampled gate at every spacetime location. This family is Haar-null in $U(4)$: local phases can be combined into one phase, leaving four $SU(2)$ matrices and two scalar parameters, a smooth parametrization of dimension at most 14.

For $S=S_{G_0}$, call an endpoint outward if its layer gate pairs it with a site outside the string interval. A single site has one outward and one inward end, according to which side is paired. If a traceless single-site factor meets an identity on the outside, every term after conjugation has a traceless factor at the exterior site. To see this before SWAP, diagonal conjugation preserves zero partial trace over the originally active qubit (check diagonal and off-diagonal units separately). SWAP transfers this property and local rotations preserve it. The same property holds for the inverse gate.

As the half step shifts the gate partition by one relative site, the following transitions hold.

* Two outward ends stay outward and the length grows by two. For the inverse step two inward ends stay inward and the length grows by two.
* A mixed string has one persistent outward end. Its other end can retreat by one, leaving the same mixed orientation and length, or stay on its old site, making both ends outward. For a single site the alternatives are a shift of its support or a two-site output. A nonempty cell cannot become empty under conjugation.
* A string with two inward ends can have a two-inward output only two sites shorter, by the inverse rule. Before it leaves the two-inward sector its length strictly decreases.

In these rules the final common shift is immaterial for lengths. For example, if the right end is outward it occupies the left site of a pair and extends to the right site. After the shift it is again a left site. The left-end rule follows by reversing parity. All assertions apply term by term in the Pauli expansion.

Let $C_j$ compress $S$ to a mixed orientation at fixed length $j$ (one matrix per orientation). A path starting mixed cannot return after leaving that block. Hence its compressed powers are $C_j^t$. At $G_*$ some finite power is zero by Section 2, since $(S_{G_*})^{2m}=U^m$ with $m=j+5$. On the parameter manifold the real-analytic function
$$
\det(I-(C_j^{2m})^*C_j^{2m})
$$
equals one at that reference. Its zero set has measure zero by the real-analytic zero-set theorem on a connected manifold. Outside the countable union over $j$ and orientation, $\|C_j^{2m}\|<1$ for every $j$, since these are contractions.

For fixed $L$ this implies
$$
\sum_{t\in\mathbb Z}\|P_L T_{G_0}^t P_L\|<\infty. \tag{6}
$$
Indeed in forward half-step paths from and to lengths at most $L$, the initial inward and final outward runs have at most $L$ steps each, with at most two changes of type. No returning path can pass above length $L$: while inward it shrinks, a mixed run has constant length and the outward run only grows. There are finitely many choices of the short end runs and of the mixed block, whose powers decay exponentially for each of the finitely many lengths. Negative powers follow by adjunction. Fourier inversion gives absolutely continuous spectral measures for finitely supported vectors. Since the spectral projection of any Lebesgue-null set kills this dense subspace, it vanishes everywhere.

Finally replace $U$ by $T_{G_0}$ in Section 3. By (6), expanding the squared norm of a prefix gives $\|p_i(A)v\|^2\le i\sum_{t\in\mathbb Z}\|P_L T_{G_0}^t P_L\|$. The same perturbation argument yields the claimed bound with a reference- and length-dependent constant. The exact outward rule is essential to this step and need not persist after perturbation. The estimate controls the possible weight of narrow spectral features in the ambient family, without implying their absence at fixed positive distance.

The [finite checks](check.py) test the binary dynamics, form of the characteristic polynomial, last-return criterion and interpolation scales. The estimates for all lengths and for Haar measure use the proofs above.
