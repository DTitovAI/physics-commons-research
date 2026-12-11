# When the boundary of a square-lattice PEPS becomes invisible

Denis Titov · Physics Commons PC-7064

## Question and result

The public question asks for sufficient, checkable conditions for a noncommuting PEPS parent to have both Local-Gap and Local-TQO. Its trace-norm error for the *entire inner ball* may depend on the collar width but must be uniform in the size of that ball. We cover concentric square balls and nearest-neighbour graph-distance diamonds on the square lattice. Terms are canonical two-site orthogonal projectors with coefficient one.

Our first test gives a coupled two-dimensional, translation-invariant, one-site injective example with noncommuting horizontal and vertical bonds. Its boundary is screened exactly across two layers, and its spectral gap is at least \(1/2\) on every free square containing a bond and every square torus of side at least three. The second test classifies support-uniform boundary screening in a family of crossed Markov chains. It explains why arbitrarily small local boundary signals can defeat a support-independent estimate.

## Coupled four-leg tensor

Use four physical registers per site and identify them with the west, east, south and north virtual labels. Along each bond contract \(\sum_x|x,x\rangle\). Let \(u,v\) be real functions on the same finite alphabet of size \(q\), with \(\sum u=\sum v=\sum uv=0\). The diagonal tensor multiplies an assignment \((l,r,s,n)\) by the positive square root of
\[
 W(l,r,s,n)=1+\epsilon u_l v_r u_s v_n .
\]
Write \(\eta=|\epsilon|\|u\|_\infty^2\|v\|_\infty^2<1/12\). These are finite tests. The following conclusions are uniform in the size of the region.

**Local-Gap.** For fixed exterior labels of two adjacent sites, the image on their central registers is a line with positive entries \(w_j=\sqrt{W_1(j)W_2(j)}\) on \(|j,j\rangle\). They lie between \(1-\eta\) and \(1+\eta\). The elementary angle inequality proved below bounds the norm difference of each term from the flat bond projector by \(\eta\). For any adjacent pair the common zero-space dimension is preserved by the product of the invertible on-site filters on its three sites. Their flat sum has gap one. Thus \(PQ+QP\ge-2\eta(P+Q)\) by the same two-projection argument given below, also for perpendicular pairs. Disjoint edges commute. At most six other edges share an endpoint with a given edge, hence \(H^2\ge(1-12\eta)H\) on any open region and on the square tori in question.

**Local-TQO.** In any set of sites \(D\) without isolated vertices in its induced nearest-neighbour graph, fix all virtual labels leading out of \(D\). The squared norm of the corresponding boundary column is the sum of \(\prod_{x\in D} W_x\) over its internal bond labels. Expand the product in subsets of selected vertices. In a nonempty term take an internal edge incident to a selected vertex. Its label occurs as \(u\), \(v\), or \(uv\), according to which endpoints were selected. Each has zero sum, and no other factor involves that label. Thus only the empty term survives, with value \(q^{|E(D)|}\), independent of every exposed label. Distinct boundary columns are orthogonal because the physical registers record the exposed labels.

The open ground space on \(B\) is precisely the span of the corresponding boundary columns. This follows by applying the common product of invertible filters to the intersection of the flat bond kernels. Take \(D=B\setminus A\), where the inner and outer radii differ by at least two. The concentric square annulus and the concentric diamond annulus each have no isolated site on the infinite lattice. In the partial trace over \(D\), different exposed labels of \(B\) have zero cross term, as do different cut labels along \(A\). The diagonal coefficient for each cut assignment equals \(q^{|E(D)|}\), independent of that assignment and of the outer labels. The remaining interior operator is the sum of the corresponding inner column projectors. Normalization gives the same density matrix on \(A\) for every outer boundary input, including superpositions and mixtures.

The conclusion also covers off-centre balls, finite ambient lattices and other collar shapes. Suppose the distance from \(A\) to any vertex of \(B\) touching the exterior is at least two. If \(D\) contains isolated sites, the same expansion on the nonisolated sites gives \(q^{|E(D)|}\) times the product of \(W_x\) over the isolated sites. No isolated site touches both \(A\) and the exterior, by the distance assumption. Its weight therefore depends only on cut labels or only on exterior labels. The full coefficient factors into a function of the cut labels times a function of the exterior labels. The latter cancels on normalization, giving exact screening as before.

**Explicit perpendicular commutator.** Use \(u=(1,-1,0)\), \(v=(1,1,-2)\), \(\epsilon=1/96\). Then \(\eta=1/24\) and the gap bound is \(1/2\). Choose two bonds entering the same vertex from the west and south. Fix all other exterior labels of the three-site corner to 0. In the matched-label subspace the path weights on the two internal labels \(b,c\) are proportional to
\[
 (1+\epsilon v_b)(1+\epsilon u_bu_c)(1+\epsilon v_c).
\]
After conjugation by the positive diagonal square root of this weight, the two image projectors act on functions as conditional resampling \(K_b,K_c\). Applying \(K_bK_c-K_cK_b\) to \(1_{\{b=0\}}\) at \((0,0)\) gives
\[
 \frac{(1+\epsilon)\epsilon}{3}
 \left(1-\frac{2\epsilon(1+\epsilon)}3\right)>0.
\]
This follows by summing the displayed weight first in \(b\), then in \(c\), and in the reverse order. It witnesses noncommutation of the perpendicular canonical terms.

## Transfer-matrix criterion and converse for crossed chains

Take a strictly positive stochastic matrix \(T\) of order \(q\ge2\), with stationary row vector \(\pi\). Orient rows east and columns north. At each site put four physical \(q\)-state registers, labelled by the west, east, south and north half-edges. Place \(\sum_b|b,b\rangle\) on each virtual edge. Identify each virtual leg with its physical register and apply the diagonal on-site tensor
\[
 F|a,b,c,d\rangle=\sqrt{T_{ab}T_{cd}}\ |a,b,c,d\rangle .
\]
The tensor is invertible and therefore one-site injective. The state is a product of chains on the horizontal and vertical register factors, even though both directions run through every site. Use the canonical two-site parent on each edge, the orthogonal complement of its two-site PEPS image. Write \(\delta\) for the following number computed directly from \(T\),
\[
 \delta=\max_{a,c}\sqrt{1-
 \frac{(\sum_b\sqrt{T_{ab}T_{bc}})^2}{q\sum_b T_{ab}T_{bc}}}.
\]

1. If \(\delta<1/4\), every open-region Hamiltonian with a positive eigenvalue has gap at least \(1-4\delta\). The same bound holds on square tori with both circumferences at least three.
2. In this family the support-uniform Local-TQO of the question holds **if and only if** \(T^m=\mathbf1\pi\) for some positive integer \(m\). This is decidable by taking \(m=q\): on the quotient by the constant vector, the induced operator must be nilpotent. In the affirmative case any collar containing \(m\) complete sites on each side of the observed segment screens the boundary exactly. For concentric graph balls a radius difference of \(m\) suffices. The first test and this identity together give the promised sufficient condition.
3. An explicit three-label tensor has noncommuting canonical parents, gap at least \(3/5\) and exact screening at two lattice steps. There also exists a two-label tensor with a uniform gap at least \(1/5\) having supremal trace-norm difference 2 at every fixed finite collar width. The quantifiers on the size of the inner region are essential.

## The local kernel and the gap test

In one direction, label the registers on a site by \((a,b)\). Between consecutive sites the two-site image, for given exterior registers \(a,c\), is the line on the central registers spanned by
\[
 v_{ac}=\sum_b\sqrt{T_{ab}T_{bc}}\,|b,b\rangle .
\]
All perpendicular-direction registers are unrestricted because their filters are invertible and factor by direction. The same holds at boundaries. Thus the norm of the change of a single canonical projector from the flat matrix \(T_{ab}=1/q\) is \(\delta\), the maximum sine of these line angles. Perpendicular bonds commute, including at a shared site.

Two consecutive collinear flat projectors act on disjoint half-edge pairs. Their sum has all positive eigenvalues at least one. For the deformed pair the dimension of the joint kernel is identical. Indeed, on their three supporting sites the common invertible product of filters takes **each** flat edge kernel onto the respective deformed edge kernel, hence takes their intersection onto the intersection. The minimax bound for Hermitian eigenvalues under a norm perturbation now gives \(S^2\ge(1-2\delta)S\) for their sum \(S=P+Q\). Equivalently \(PQ+QP\ge-2\delta(P+Q)\). In the square of the full Hamiltonian, commuting pairs have nonnegative anticommutator, and each edge is charged by at most two collinear neighbours. Therefore \(H^2\ge(1-4\delta)H\). Deleting arbitrary edges preserves the estimate.

## Exact screening, including coherent boundary data

For an interval of \(L\) sites the full open ground space is spanned by the vectors
\[
 |\psi_{ab}^{L}\rangle=
 \sum_{x_0=a,\ x_L=b}\sqrt{\prod_{i=1}^{L}T_{x_{i-1}x_i}}\,
 |x_0,x_1;\ x_1,x_2;\ldots;\ x_{L-1},x_L\rangle .
\]
Their squared norms are \((T^L)_{ab}\), and distinct endpoint pairs have orthogonal supports. Completeness follows by the common invertible-filter argument on all interval bonds. On a square-lattice ball the kernel is the tensor product of the horizontal and vertical interval kernels; arbitrary states in it may entangle their boundary labels.

Consider an inner segment with \(k\) sites, leaving \(l,r\ge m\) sites outside it. Tracing the complement kills every off-diagonal matrix element between different endpoint pairs because the first and last physical labels are recorded outside. For fixed outer labels \(a,b\), the reduction of the normalized interval vector is
\[
 \sum_{u,v}\frac{(T^l)_{au}(T^r)_{vb}}{(T^{l+k+r})_{ab}}
 |\psi^k_{uv}\rangle\langle\psi^k_{uv}|.
\]
If \(T^m=\mathbf1\pi\), the coefficient is \(\pi_u\), independent of \(a,b\). The same calculation on off-diagonal input matrix units shows that the reduction channel on the whole interval kernel replaces its input with this fixed state times its trace. This covers coherent and entangled boundary inputs. Tensor products of replacement channels are again replacement channels. Each observed row and column of an inner square or diamond has the two required outside intervals. Unobserved rows and columns are traced out. Thus the trace-norm difference on the entire inner ball is zero. If a row or column of the outer region wraps completely, its closed-chain ground space is one-dimensional by invertible filtering, so it has no boundary input.

## Necessity and amplification of a small signal

If no positive power of \(T\) has equal rows, then for each \(\ell\ge1\) there exist labels \(a,a'\) such that \(p=e_a T^\ell\) and \(p'=e_{a'}T^\ell\) differ. In a large outer diamond fix the left label on *every* horizontal row to \(a\) in one state and to \(a'\) in the other. Leave each right endpoint in the coherent sum over labels in the formula above. This is a normalized ground vector for that row because \(T\) is stochastic. Use identical vertical ground vectors in both states. At the leftmost site of each inner row measure its incoming register. With outer and inner radii differing by \(\ell\), its two distributions are exactly \(p,p'\), independently across the \(h\) rows of the inner diamond.

Put \(B=\sum_j\sqrt{p_jp'_j}<1\). For classical products, the summed pointwise minimum is at most their affinity \(B^h\). Data processing under these measurements gives trace-norm difference at least \(2(1-B^h)\). Inner balls can have arbitrarily many rows at each fixed \(\ell\). Thus the supremum is 2 at every \(\ell\), which rules out *any* uniform decay to zero. This does not preclude exponential screening for a fixed number of local probes. For positivity, rank one of a stochastic power is equivalent to having stationary rows. Nilpotence of the nonstationary part in finite dimension gives the finite test in the statement.

## Explicit noncommuting examples

Take \(T=\mathbf1\mathbf1^\top/3+uv^\top/60\), \(u=(1,-1,0)^\top\), \(v=(1,1,-2)^\top\). The two sums and \(v^\top u\) vanish, so \(T^2=\mathbf1\mathbf1^\top/3\). It is not already rank one. Its entries range from \(18/60\) to \(22/60\). If \(l\le w_b\le h\) are positive, then \(w_b^2+lh\le(l+h)w_b\). Averaging and using \((\bar w-2lh/(h+l))^2\ge0\) yields \(\bar w^2/\overline{w^2}\ge4lh/(l+h)^2\). Apply this to \(w_b=\sqrt{T_{ab}T_{bc}}\) to get \(\delta\le(h-l)/(h+l)=1/10\).

To verify noncommutation exactly, restrict to three consecutive sites with matching bond labels and fixed exterior labels \(a=d=0\). After similarity by the square root of the path weight \(T_{ab}T_{bc}T_{cd}\), the orthogonal *image* projectors become the conditional resampling operators \(K_b,K_c\), where the updated label \(j\) between \(i,k\) has probability \(T_{ij}T_{jk}/(T^2)_{ik}\). Apply \(K_bK_c-K_cK_b\) to \(1_{\{b=0\}}\) at \(b=c=0\). The value is exactly \(63/4000\), so the original Hermitian parent terms do not commute.

For the opposite behaviour choose \(T=\tfrac12\begin{pmatrix}1+t&1-t\\1-t&1+t\end{pmatrix}\) at \(t=1/5\). The same range estimate gives \(\delta\le1/5\). The nonstationary eigenvalue is \(t\), hence no finite power has equal rows. The above two boundary conditions give the explicit lower bound \(2[1-(1-t^{2\ell})^{h/2}]\) on the inner trace-norm difference.

## Relation to prior work and scope

Local-TQO and Local-Gap in stability theory were developed by Michalakis and Pytel (Zwolak), and quantitative boundary screening for PEPS and injective MPS was studied by Cirac, Michalakis, Pérez-García and Schuch. Boundary factorization as a gap criterion, finite-size projector methods and the connection between one-dimensional transfer operators and exact finite correlation length precede this work. The claims here concern the four-leg cancellation and perpendicular commutator, the two-dimensional amplification converse and the associated quantitative tests. The first tensor couples both lattice axes. Only the second theorem assumes the crossed-chain structure. The registered Lean implication for every one-site injective tensor with periodic gap has weaker hypotheses than our positive results and remains outside their scope. [Michalakis–Pytel](https://arxiv.org/abs/1109.1588) · [Cirac et al.](https://arxiv.org/abs/1306.4003) · [Boundary factorization and a gap](https://arxiv.org/abs/1709.07691) · [Tensor renormalization fixed points](https://arxiv.org/abs/1606.00608) · [PEPS review](https://arxiv.org/abs/2011.12127) · [AKLT-specific results](https://arxiv.org/abs/2605.12184) · [Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7064)
