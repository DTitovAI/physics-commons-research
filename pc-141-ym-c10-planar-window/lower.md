# Temporal correlations and the polynomial cut estimate

Use the model and notation of [proof.md](proof.md). The site and bond arguments start from [Huai-Ming Yu, #4702, §8](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C10/proof.md). For the polynomial commutator see also [Bo Chen #4258](https://github.com/OpenRSI-Foundation/physics-commons/issues/4258) and [#4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684). The new estimates below keep the time-separated correlation and resolve the derivative costs on the two different slices.

## A. A correlation estimate without a decay assumption

Fix one positive spatial link and a time direction. On consecutive slices temporarily gauge all temporal links between them to identity. Write $X_j$ for the spatial configuration at time $j$ and $U_j$ for the chosen link there. Define $B_j$ as the sum of the imaginary parts of the four spatial plaquettes starting with $U_j$, and $S_j=\operatorname{Im}(U_j U_{j+1}^*)$. In a general gauge all matrices are transported to the common initial vertex along the time line. The temporal plaquette at $j$ pointing backward has imaginary part $-S_{j-1}$. Write

$$
 d_j=\beta\mathbb E\operatorname{tr}B_0 B_j,\quad
 b_j=\beta\mathbb E\operatorname{tr}B_0 S_j,\quad
 c_j=\beta\mathbb E\operatorname{tr}S_0 S_j,
 \quad A_0=d_0,\quad r=b_0,\quad q=u-c_0 .
$$

Each expectation uses just the temporal segment needed for its insertions. For example $c_{L-1}$ would require a winding convention and is unnecessary.

**Positivity.** On one spatial slice use Haar measure, $M$ the square root of the spatial weight as a multiplication operator, $\Pi$ the projection averaging all site gauges and $K(X,Y)=\exp(N\beta\sum_e\operatorname{Re}\operatorname{Tr}X_eY_e^*)$. The kernel $K$ is positive trace class by its real monomial expansion with finite integrated diagonal. Both $K,M$ commute with $\Pi$. Put $J=MKM$ and $T=J\Pi$. Both are positive and the partition function is $Z=\operatorname{Tr}_{op}T^L$. Indeed integrating one layer of temporal links averages the gauge of the next slice. On a marked segment of $j<L$ steps make the successive endpoint gauge changes before averaging. Haar invariance absorbs the temporal links inside the segment, with the residual gauge absorbed by the projection in the complement. Thus its steps use $J$, the other steps use $T$. For $P_a$ multiplication by the real function $\operatorname{Tr}(H_a B)$ this gives

$$
 d_j=\frac{\beta}{NZ}\sum_a
 \operatorname{Tr}_{op}(P_a J^j P_a T^{L-j})\ \ge0,\qquad 1\le j<L .
$$

Each trace is a squared Hilbert–Schmidt norm. There is no commutation assumption on $P_a$.

**Site inequalities.** The total link force is $B_j+S_j-S_{j-1}$. The integration identity of [upper.md](upper.md), applied at the common site with tests $B$ and the forward temporal plaquette, has respective expected divergences $4u$ and $u$. Reflection interchanges the forward and backward plaquettes. The reflected Gram matrix of $B$ and the forward imaginary part is therefore

$$
 \begin{pmatrix}A_0&r\\ r&q-r\end{pmatrix}\succeq0,
 \qquad A_0=4u-2r.
$$

For positivity fix the common slice $X$. For each real component of a linear combination use the same function of $(X,Y)$ on either neighbor, multiplied by $J(X,Y)$. Its two copies are paired by the positive operator $T^{L-2}$. Sum components and integrate over $X$. This also covers odd $L$.

**Time identities.** Vary the chosen spatial link at time $j$ with test $B_0$ for $1\le j\le L-2$. The temporal transport uses no spatial link. The divergence of the test vanishes, so

$$
 d_j=b_{j-1}-b_j .
$$

Next take the test $S_0$ for $2\le j\le L-2$. It too has zero divergence there. Reflection about the midpoint between slices 0 and $j$ gives $\beta\mathbb E\operatorname{tr}(S_0 B_j)=-b_{j-1}$, since the forward temporal face reverses. Hence

$$
 b_{j-1}=c_j-c_{j-1}.
$$

The first identity and positivity make $b_1,\ldots,b_{L-3}$ nonincreasing, and their sum is $c_{L-2}-c_1\ge-2\beta$. For $L\ge5$ this proves

$$
 0\le d_1=r-b_1\le r+2\beta/(L-3).
$$

The possible finite-side loss tends to zero at any rank. Nothing here requires decorrelation in time.

## B. Bond inequality

On a single marked step $(X,Y)$ the measure is $\pi=Z^{-1}H(X,Y)K(X,Y)\,dX\,dY$ with $H=M T^{L-1} M$ positive semidefinite and pointwise nonnegative. Set $t=N\beta$ and write $X$ also for the real vector of real and imaginary entries of all the spatial links. Use the feature

$$
 v_X(\nu)=(\sqrt t X)^\nu/\sqrt{\nu!},\qquad
 [F,G]=Z^{-1}\int H(X,Y)\langle F_X,G_Y\rangle\,dX\,dY .
$$

This is a positive semidefinite pairing, summed over any list indices. The feature dot product is $K$. Let $D_a$ differentiate $v_X$ in the chosen link by left multiplication by $\exp(isH_a)$. For $p_a(X)=\operatorname{Tr}(H_a B(X))$ use ordinary adjoints on reversed links, so these are real multilinear polynomials in the four links of each summand. With lowering operators $(b_i v)_\nu=\sqrt{\nu_i+1}\,v_{\nu+e_i}$ define $W_a=p_a(b/\sqrt t)^*v_X$. Factorial tails justify the finite-degree operations at fixed volume and rank. The identities of Yu §8.2 give

$$
 [D,D]=\beta N^3 q,\qquad [D,W]=N^2(4u-r),\qquad
 (\beta/N)[W,W]=d_1+D_0,
$$

$$
 D_0=\frac{\beta}{N}\sum_{|\alpha|\ge1}
 \frac{t^{-|\alpha|}}{\alpha!}
 \mathbb E_\pi\sum_a (\partial^\alpha p_a)(X)(\partial^\alpha p_a)(Y).
$$

In detail, the summed mixed derivative of $K$, divided by $K$, is $tN\operatorname{Re}\operatorname{Tr}(U_0 U_1^*)-t^2\operatorname{Tr} S_0^2$. Differentiating the lowering eigenvector identity $p_a(b/\sqrt t)v_X=p_a(X)v_X$ gives the divergence $4N^2u$ in expectation plus the derivative of the first kernel argument, $-t\mathbb E\operatorname{Tr}(B_0 S_0)$. Finally commuting the lowering powers through their adjoints with $[b_i,b_j^*]=\delta_{ij}$ contracts each chosen pair of derivatives with coefficient $t^{-1}$, with the multi-index factorial removing the ordering. The term with no derivatives is exactly $d_1$ after scaling. Cauchy–Schwarz yields

$$
 q\ge0,\qquad (4u-r)^2\le q(d_1+D_0).
$$

## C. Differentiated words

For a particular square, choose a nonempty subset of $k$ of its four links. The unchosen links form $k+1$ consecutive runs with empty runs allowed, splitting the **linear** word at the chosen links. For each run $I$ write $Z_I=\operatorname{tr}(X_I Y_I^*)$, using the ordered products with their indicated orientations in the two slices. Empty runs contribute 1. The contribution of this subset to $D_0$ is

$$
 (2/\beta)^{k-1}\ \mathbb E\operatorname{Re}\prod_I Z_I .
$$

Here is the contraction. Replace each chosen link by a matrix unit or $i$ times it, taking adjoints on reversed steps. Both copies use the same insertion. Summing the Hermitian components and the $2^k$ real/imaginary choices gives $2^{k-1}$ times the real Hilbert–Schmidt inner product of the two resulting words with ordinary units. This uses orthogonality of their two Hermitian parts over the reals. Each matrix unit sum splits off a trace by $\sum E_{ij} A E_{ij}^*=\operatorname{Tr}(A)I$, also for the transposed units. The $k+1$ traces contribute $N^{k+1}$ on normalization, canceling the powers of $N$ in $\beta/(Nt^k)$. Distinct squares share just the first link. For each ordered pair the only term differentiates that link and compares their two different three-step detours, with coefficient 1. [contract.py](contract.py) checks the algebra on a two-colour example.

## D. Contour bound

The nonempty runs trace closed contours back in the original gauge. Each consists of a spatial path, a temporal step, a reversed spatial path in the other slice, and the opposite temporal step. The two paths can differ in the cross term. For a simple-edge contour of $n$ links let $a$ count unordered pairs lying on a common elementary face, counting multiplicity. Set $Z_c=\operatorname{tr}W=x_c+iy_c$ for its holonomy and $M_c=\mathbb E|Z_c|^2$. Take all its edges with their cyclic prefixes, and average their forces as $V_c$. By the diagonal and mixed identities of [upper.md](upper.md) in expectation,

$$
 \beta\mathbb E\operatorname{tr} V_c^2\le(6n+2a)/n^2 .
$$

Test with $F=x_c\operatorname{Im}W-y_c\operatorname{Re}W$. Its normalized divergence is $|Z_c|^2-1/N^2$. The two scalar derivatives subtract $\operatorname{tr}[(\operatorname{Im}W)^2+(\operatorname{Re}W)^2]/N^2=1/N^2$. Moreover $\operatorname{tr}F^2\le |Z_c|^2-|Z_c|^4$ by taking the real part of $\overline{Z_c}W$ and bounding its second moment below by the square of its trace. Thus

$$
 (M_c-1/N^2)^2\le \frac{\beta(6n+2a)}{n^2}(M_c-M_c^2).
$$

The limiting root-mean-square modulus is at most $\sqrt{D/(D+n^2)}$ with $D=10(6n+2a)$. The following values suffice.

|Run|$n$|$a$|Upper bound|
|---|---:|---:|---:|
|One link|4|use §1 input|0.9757|
|Two links turning a corner|6|8|0.968|
|Same three-step detour|8|14|0.961|
|Two distinct detours|8|11|0.958|

For the corner, there are two pairs within paths, two across slices and four involving a temporal edge. For the detours, there are six within paths, four involving one temporal edge and one between the two temporal edges. Only equal detours add three pairs across slices. The one-link bound uses both $x$ and $y$ from [proof.md](proof.md). [loops.py](loops.py) checks these counts.

For each square the one-link derivative has two cases with a run of three and two with runs of one and two. Two derivatives leave three cases each of a run of two or two separate singles. Three derivatives leave four singles in total. There is one fully differentiated term. For two nonempty runs use Cauchy–Schwarz on their product. With $m=0.9757$ this gives

$$
 \limsup D_0\le
 4[2(0.961)+2m(0.968)+0.2(3(0.968)+3m^2)+0.04(4m)+0.008]
       +12(0.958)<32.005 .
$$

Together with §A and §B this is the required limiting bond inequality in [proof.md](proof.md).
