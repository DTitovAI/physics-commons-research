# Mathematical checks for the moving-corner derivation

The checks below use the conventions in [the derivation](derivation.md).

## Translation, edge and trace checks

Direct substitution \(x'=x-u\) gives
\[
 \widehat{W_{u+iv}h}(y)
 =e^{-2iuy+iuv}\widehat h(y-v).
\]
Thus an index \(l=-1\) shifts the \(y\) density to the left by \(L\), and the cost of the negative sign in the shifted density is \((y-L)_+\) in the original density. The same holds for \(j=-1\) in \(x\). In the exhaustion estimate, \(j\ge1\) forces \(x-jL\le R-L\), whereas \(j\le-2\) forces \(x-jL\ge2L-R\). Both give the claimed lower bound \(L-R\) on \(b\). The frequency spacing \(2L\) in the overlap sum requires an integer number of periods \(\pi/L\) on the testing interval. The chosen length gives an upper bound of order \(1/L\) at fixed \(R\) after division by \(L-R\).

For a trace check in a single edge, put \(R=qB^{1/2}\) and \(A=VBV^*\) with \(Vq=qV\). Then \(qA^{1/2}=VRV^*\). Its full squared Hilbert-Schmidt norm is \(\|R\|_{\rm HS}^2\), while its squared norm observed in \(P\) is \(\|PV R\|_{\rm HS}^2\). The two observed norms for \(B,A\) add to
\(\|PR\|_{\rm HS}^2+\|PVR\|_{\rm HS}^2\), bounded by \((1+\|PVP\|)\|R\|_{\rm HS}^2\). The corresponding full norms add to \(2\|R\|_{\rm HS}^2\). Taking the weak limit at each fixed \(P\) before taking the supremum is essential to the coefficient in (9).

## Variation and tail checks

For the perturbed lower bounds set \(c=1-\delta\), \(d=\delta/4\). Completing the square gives, for either sign,
\[
 c|f\rangle\langle f|+d|g\rangle\langle g|
 \ \pm r(e^{i\theta}|f\rangle\langle g|+e^{-i\theta}|g\rangle\langle f|)
 =
 c|f\pm r e^{-i\theta}g/c\rangle\langle f\pm r e^{-i\theta}g/c|
 +(d-r^2/c)|g\rangle\langle g| .
\]
Since \(c\ge1/2\) and \(d=2r^2\), the remainder is nonnegative, including at \(r=1/4\). This works for nonorthogonal columns. With inner product linear in the second slot, the trace of the first cross term against a bounded self-adjoint \(w_m\) is \(e^{i\theta}\langle g,w_m f\rangle=e^{i\theta}\langle w_m g,f\rangle\). It converges on the test vector \(g\), so the argument avoids products of an unbounded weight with an arbitrary \(f\).

For the tail argument, an orthonormal sequence \(u_k\) is unnecessary. Weak convergence to zero already follows from \(|\langle h,u_k\rangle|\le\|T_kh\|\). If \(S_k=\sum_j A_j^{(n_k)}\), then
\[
 |\langle h,S_k u_k\rangle|
 \le \|(S_k-I)h\|+|\langle h,u_k\rangle|\to0 .
\]
The limit is valid for moving vectors because \(S_k\) converges strongly on fixed vectors and is self-adjoint. A positive \(X\)-tail leaves only labels \(++,+-\), a negative \(X\)-tail only \(-+,--\), a positive \(Y\)-tail only \(++,-+\), and a negative \(Y\)-tail only \(+-,--\). In each case the two signs differ exactly once. The product cutoff has squared Hilbert-Schmidt norm \(4R^2/\pi\) and is used only at fixed \(R\).

## A test of the localization requirement

The two finite \(Y\)-marginal costs alone need not make \(K-P\) compact. In the \(y\) representation, take unit vectors \(h_j\) supported in the disjoint intervals \((-2^{-j},-2^{-j-1})\), \(j\ge1\). The projection \(K=P+\sum_j |h_j\rangle\langle h_j|\) has \(\operatorname{tr}((-Y)_+K)\le\sum_j 2^{-j}\) and \(\operatorname{tr}(Y_+(I-K))=0\). Its difference from \(P\) is an infinite-rank projection. This example tests just the two marginal bounds. In the proof the low-frequency part is always multiplied on one side by a bounded multiplier of compact position support before invoking compactness.

At \(x=0\), localization on either open half-line alone does not control \([g,B]\) for \(g(0)\ne0\). The central and outer block estimate in (14) uses \(BT_-\), \(GT_+\) and \(S(K-P)\) individually. In particular it never requires \(T_+(K-P)\) to be compact. This permits translating the nontrivial phase through zero.

## Second calculation of the Fredholm index

On \(L^2(0,\infty)\), let \(Vh(y)=\int_0^y e^{-2(y-z)}h(z)\,dz\). The derivation yields \(T=I-4V\). Direct kernel multiplication on compactly supported functions gives the following kernels, up to the diagonal of measure zero,
\[
 \begin{aligned}
 V+V^*&:\quad e^{-2|y-z|},\\
 V^*V&:\quad \int_{\max(y,z)}^\infty e^{-2(2t-y-z)}\,dt
              =\tfrac14 e^{-2|y-z|},\\
 VV^*&:\quad \int_0^{\min(y,z)}e^{-2(y+z-2t)}\,dt
              =\tfrac14(e^{-2|y-z|}-e^{-2(y+z)}).
 \end{aligned}
\]
These identities extend by boundedness, since the exponential convolution kernel is integrable and the separated term has rank one. It follows that
\[
 T^*T=I,\qquad TT^*=I-|\psi\rangle\langle\psi|,\qquad
 \psi(y)=2e^{-2y},\qquad \|\psi\|_2^2=1 .
\]
This verifies the sign \(-1\) and the coefficient \(4\) independently of the adjoint differential equation.

## Consequences as consistency checks

If \(C=0\), attainment would force the \(X\)-positive and \(X\)-negative marginals to be supported on complementary position half-lines. This follows from (5) at every \(a>0\) and the absence of a zero eigenvalue. Their sum is \(I\), so they are exactly the projections on those half-lines. Likewise the positive \(Y\) marginal is \(P\). Each positive effect is supported in the position projection determined by its first sign because it is bounded by that projection. Therefore \(P\) commutes with the positive position projection. But its block from \(x'\in[-2,-1]\) to \(x\in[1,2]\) has nonzero kernel \(i/(2\pi(x-x'))\), by the separated-set calculation. Thus the attained \(C\) is strictly positive.

Finally, taking \(I_0=(1/4,3/4)\) in (17) gives
\[
 \operatorname{rank} E^{(n)}-n
 \ \ge\ \tfrac14\,\operatorname{rank}1_{I_0}(E^{(n)})
 \ \longrightarrow\ \infty,
\]
since \(\operatorname{Tr}E^{(n)}=n\) and all positive eigenvalues are at most one. Infinite rank is allowed on the left. Hence no sequence of uniformly bounded excess rank can have \(D(E)\to C\). This is qualitative and supplies no numerical gap estimate.
