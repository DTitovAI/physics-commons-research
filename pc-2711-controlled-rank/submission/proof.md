# A cubic gap between the linearized dimension and smooth families through generic controlled dual unitaries

Denis Titov · Independent researcher · PC-2711

## 1. Scope and bounds

Write $\Sigma$ for SWAP. With the reshuffling of [PC-2711](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2711), $U=\Sigma W$ satisfies $\widetilde U=W^{\Gamma_1}\Sigma$, where $\Gamma_1$ transposes the first matrix index pair only. Thus both $W$ and its block transpose must be unitary. All dimensions below are **real and before taking the local quotient**, as in the dimension milestone.

Take $D=\operatorname{diag}(U_1,\ldots,U_d)$ in control blocks with $U_i\in U(d)$. Let $m(D)$ be the maximal derivative rank at a point mapping to $\Sigma D$ among real $C^1$ families of dual-unitary gates on open parameter sets. The nearby gates can be completely unrestricted. The same number holds at any locally dressed copy by multiplication by fixed local factors, which preserve both conditions. An injective-derivative formulation is equivalent by restricting to a complement of the kernel.

**Theorem.** For an open dense, full Haar-measure set of tuples in $U(d)^d$, $d\ge3$, set $p=d-2$ and $B=d^3+2d(d-1)$. Then
$$
 B+2\lfloor d/2\rfloor p
 \ \le\ m(D)\ \le\
 B+\left\lfloor\frac{d(d-1)}3\left\lfloor\frac{3p}2\right\rfloor\right\rfloor.
$$
In contrast the linearized dimension at these points is $B+d(d-1)p=(2d-1)d^2$. At least $d(d-1)(d-2)/2$ dimensions of the linearized space are lost. For $d=3$ both bounds give **41** through these points, versus 45 to first order. At $d=4$ they give $96\le m(D)\le100$ versus 112. At $d=5$ they give $177\le m(D)\le191$ versus 225.

The genericity here is **within controlled tuples**. This does not give an upper bound at arbitrary dual unitaries. In particular the global qutrit maximum of 43 and the count of 41 for an embedded family appear in [Cárdenes Wuttig, Sous and Sommers, Supplement §VI](https://arxiv.org/pdf/2612.13676). Our main point is the all-dimensional obstruction at controlled base points, with an explicit test for the hypotheses. The first-order count is known from [Deschamps, Nechita and Pellegrini, Proposition 3.3 and §8](https://arxiv.org/pdf/1509.06543). The comparison in [#441](https://github.com/OpenRSI-Foundation/physics-commons/issues/441) concerns equivalence and distances on a family. The [Commons entry for #1272](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2711) describes orbit recipes and terminal completion. The present result concerns attainable ranks across that family in the full locus.

## 2. Exact quadratic identities for first derivatives

Use blocks $W_{ik}=X_{ik}U_k$ and write $X_{ik}=\delta_{ik} I+H_{ik}$. For $i\ne j$ the two unitarities give
$$
 \sum_k X_{ik}X_{jk}^*=0,\qquad
 \sum_k U_k^*X_{jk}^*X_{ik}U_k=0. \tag{1}
$$
The second is the $(j,i)$ block of the column equation for the block transpose. For a first variation $Y=\dot H$ the row equation says $Y^*=-Y$. The second equation gives
$$
 U_j^*Y_{ij}U_j=U_i^*Y_{ij}U_i,\qquad [Y_{ij},U_iU_j^*]=0.
$$
The diagonal equations give precisely skew-Hermitian diagonal blocks. When all relative unitaries have simple spectra, every off-diagonal commutant has complex dimension $d$, with the reverse block determined. This recovers the stated first-order count.

Fix $P=U_j^*U_i$ and $A=U_iU_j^*$. Then $U_i P U_i^*=U_j P U_j^*=A$. Trace the second equation in (1) against $P$ and subtract the first traced against $A$. The constants and **all linear terms in $H$ cancel identically**. Thus one can divide by $t^2$ along $H=tY+o(t)$, without any second derivative. The terms $k=i,j$ of the resulting quadratic identity vanish by cyclicity since $Y_{ij}$ and $Y_{ji}^*$ commute with $A$. Replacing $Y_{jk}^*$ by $-Y_{kj}$ gives
$$
 \sum_{k\ne i,j} Q_{ikj}(Y_{ik},Y_{kj})=0,\qquad
 Q_{ikj}(X,Z)=\mathrm{tr}(TSZX-STXZ),\tag{2}
$$
where $S=U_iU_k^*$ and $T=U_kU_j^*$. In fact $U_k P U_k^*=TS$. The order of the factors in the two terms is essential.

For a family these polynomial identities hold on its real derivative image. The complexification embeds in the complex matrices because the skew-Hermitian matrices and their multiples by $i$ intersect only in zero. Equation (2), now complex bilinear in the indicated blocks, holds on the whole complexified image by polarization. Its complex dimension equals the original real rank.

## 3. The rank of one path pairing

Restrict $X$ to the commutant of $S$, and $Z$ to that of $T$. By cyclicity the left radical contains $\langle I,S\rangle$ and the right radical contains $\langle I,T\rangle$. For example at $X=S$, the two traces are $\mathrm{tr}(TSZS)$ and $\mathrm{tr}(STS Z)$, equal by cyclicity. The other identities follow by cyclicity and commutation with $S$ or $T$. Thus the rank is at most $p=d-2$ for simple spectra.

**Lemma.** For almost every tuple, simultaneously for every ordered triple of distinct indices, this rank is exactly $p$.

*Proof.* For simple spectra take the bases $I,S,\ldots,S^{d-1}$ and $I,T,\ldots,T^{d-1}$. It is enough to exhibit a nonzero $p$-minor for one pair of simple-spectrum unitaries because these minors are real analytic. Every such pair is realizable with $U_k=I,U_i=S,U_j=T^*$. We construct it first in spectral projector coordinates.

Let $n=d-1$, $e=(1,\ldots,1)^\mathsf{T}/\sqrt n$, $0<a<1$, $b=\sqrt{1-a^2}$. The unitary
$$
 V=\begin{pmatrix}
 a & be^\mathsf{T}\\
 be & -aee^\mathsf{T}+i(I-ee^\mathsf{T})
 \end{pmatrix}
$$
is a real reflection on the first coordinate and $e$, and multiplication by $i$ on the remaining subspace. Let $E_h$ project onto coordinate $h$ and $F_l=VE_lV^*$, using indices $0,\ldots,n$. Start with the reflections $S=I-2E_0$, $T=I-2F_0$. For $h,l\ge1$ direct multiplication gives
$$
 Q(E_h,F_l)=4(V_{h0}\overline V_{00}V_{0l}\overline V_{hl}
 -V_{00}\overline V_{h0}V_{hl}\overline V_{0l})
 =-\frac{8iab^2}{n}(\delta_{hl}-1/n).
$$
This submatrix has rank $n-1=p$. The repeated eigenvalues here cause no inference about a power basis at the reflection itself. Perturb the eigenphases in each displayed basis to distinct values. The fixed projector minor stays nonzero by continuity. The projector bases and the power bases are then related by invertible Vandermonde matrices. Hence a power-basis minor is nonzero somewhere. The zero set of a nontrivial real analytic function on the connected unitary product has measure zero and empty interior (apply to squared modulus). The same argument with the discriminant gives simplicity of every relative spectrum. Intersect the finitely many open full-measure conditions. $\square$

For a specified tuple the hypotheses are directly checkable by spectral simplicity and the ranks of the $d$ by $d$ matrices $[Q(S^u,T^v)]_{u,v=0}^{d-1}$.

## 4. Preventing cancellations between paths

One cannot set every summand of (2) to zero for a general variation. Instead take the complexified derivative subspace and act on it by conjugation by $\operatorname{diag}(t^{w_i}I)$ with $w_i=2^i$ and $t>0$. The commutant conditions are unchanged and every summand for fixed $i,j$ receives the same factor $t^{w_i-w_j}$. All nonzero ordered differences are distinct by their sign and their power of two divisor.

Order coordinate columns by increasing weight, treating all diagonal blocks as one weight zero space. Take a row-echelon basis of the subspace. After scaling, divide each row by its pivot weight factor and let $t\downarrow0$. The limiting rows retain their pivots, hence are independent, and are supported only at their own weight. All polynomial equations persist on their span because they hold for every linear combination before the limit. Thus we have a subspace of the **same dimension**, a direct sum of a diagonal part of dimension at most $d^3$ and independent directed spaces $L_{ij}$ for $i\ne j$. This limit need not itself be a derivative space of a real family.

Now take a vector with just the $i,k$ and $k,j$ blocks. Its $(i,j)$ equation has precisely one path, giving $Q_{ikj}(L_{ik},L_{kj})=0$. Write $x_{ij}$ for the dimension of the image of $L_{ij}$ modulo $\langle I,U_iU_j^*\rangle$. Then $\dim L_{ij}\le2+x_{ij}$. The lemma gives a nonsingular pairing of the two $p$-dimensional quotients, hence
$$
 x_{ik}+x_{kj}\le p.
$$
On an oriented triangle the three such inequalities give a sum of at most $\lfloor3p/2\rfloor$. There are $d(d-1)(d-2)/3$ oriented triangles modulo cyclic rotation and each directed edge is used $d-2$ times. Summing and using integrality proves the upper bound.

## 5. A family with injective derivative

Take a matching of $\lfloor d/2\rfloor$ disjoint control pairs. Vary all diagonal unitaries smoothly and independently near their base values. For each matched $(i,j)$ the two blocks factor as
$$
 \operatorname{diag}(U_i,U_j)=\operatorname{diag}(S,I)(I_2\otimes U_j),\qquad S=U_iU_j^*.
$$
Write the first factor as $\sum_\alpha\operatorname{diag}(s_\alpha,1)\otimes E_\alpha(S)$ with rank-one spectral projections, smooth locally for simple spectrum. Multiply each two by two coefficient on the left by a unitary $\exp\left(\begin{smallmatrix}0&z_\alpha\\-\overline z_\alpha&0\end{smallmatrix}\right)$. This is still unitary after transposing the first factor since the target projections are mutually orthogonal and the common right target unitary is unaffected. Take the block direct sum and allow independent unitary rotations of the control on the left and right.

At the base point the diagonal variations give $d^3$ dimensions. On each unordered pair the two control rotations give arbitrary complex coefficients of $I$ and $U_iU_j^*$ in $Y_{ij}$, independent by simplicity, for $2d(d-1)$ further real dimensions in total. On a matched pair the additional first variation of $Y_{ij}$ is $\sum_\alpha z_\alpha E_\alpha(S)$. Restrict the $z$'s to a fixed complex complement of the vectors of ones and the base eigenvalues. This supplies $2p$ independent real directions per matched pair. Use only off-diagonal generators for the control rotations. The resulting parameter derivatives are independent, proving the lower bound.

This argument bounds ranks **at** the specified gates. It does not assert that a singular point has a neighborhood of the same maximal rank, that the local-equivalence quotient has this dimension, or that the linearized count controls all other components.
