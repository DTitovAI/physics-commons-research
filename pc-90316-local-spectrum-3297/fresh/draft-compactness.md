# Estimate for a moving corner and a Fredholm calculation

Use the Weyl convention \(W_{u+iv}h(x)=e^{2ivx-iuv}h(x-u)\), consistent with the given Fourier kernel. For the sets of indices \(j\notin\{-1,0\}\) and \(l\notin\{-1,0\}\), the corresponding sums of positive operators tend strongly to zero. For example, test on bounded \(f\) supported in \([-R,R]\) and expand \(E\) into rank-one summands \(|h_k\rangle\langle h_k|\). At each \(j,k\), summing squares of overlaps over \(l\) costs at most
\[
 a_L\|f\|_\infty^2 \int_{-R}^R |h_k(x-jL)|^2\,dx,\qquad
 a_L=\lceil 2RL/\pi\rceil\pi/L,
\]
by Bessel's inequality for a subset of the harmonics on an interval of length \(a_L\). For \(L>2R\), the shifted intervals are disjoint. Those for excluded indices lie in the region \(b(x)\ge L-R\). Thus the sum of the displayed bounds over the excluded \(j\) and all \(k\) is at most \(a_L\|f\|_\infty^2D(E)/(L-R)\). Contractions give strong convergence by density. Fourier conjugation gives the other estimate.

For the lower bound test \((-sX)_+\) by the bounded finite-rank form \((-sX)_+^{1/2}P(-sX)_+^{1/2}\) with \(P\) a projection onto finitely many test functions. The two translated probes in that sign are asymptotically orthogonal because their relative modulation tends weakly to zero. The norm of their sum is at most \(1+o(1)\). This counts each edge only once, as required by \(D\). The argument for \(Y\) uses translations in \(x\) in place of modulations. Pass to weak limits at fixed \(P\), then use a form core.

For the spectral question write \(F=F_{++}\), \(K=F_{++}+F_{-+}\), \(P=1_{(0,\infty)}(Y)\). For bounded \(g\) of compact support, \(g(X)(K-P)\) is Hilbert-Schmidt by splitting into \(|Y|\le1\) and the two tails. In particular \(g(X)F\) agrees modulo compacts with \(g(X)P\) for a compactly supported \(g\) away from zero on the positive side. It is compact on the negative side. For every \(g\in C_0(\mathbb R)\), \([g(X),F]\) is compact. The point \(x=0\) needs a separate estimate. Approximate by smooth \(g\) constant near zero, and use the preceding equalities on the complement of a smaller interval about zero. For the remaining matrix blocks with one coordinate in the smaller interval, the other is separated if \(g(x)-g(x')\ne0\). For \(x'\) large positive replace \(F\) on the right by \(K\) at Hilbert-Schmidt cost, then by \(P\) on the compact interval on the left. For \(x'\) large negative use the position weight on \(F\). The separated \(P\)-kernel is square integrable on such a block.

A gap at \(0<\tau<1\) in the essential spectrum would give a projection \(Q\), modulo compacts a continuous function of \(F\) taking the values 0 and 1 at 0 and 1. Its localized products agree with \(P\) on the positive side and with zero on the negative side modulo compacts. The index of \(I+(U-1)Q\) on a winding-one loop \(U=U(X)\) supported relative to 1 in a compact interval is independent of translating that interval. It is zero on the negative side and equals the compression index for \(P\) on the positive side. The latter is \(-1\). For the loop \(U_0=(x-i)/(x+i)\), the positive-frequency compression in the \(Y\) representation is the isometry
\[
 h(y)\longmapsto h(y)-4\int_0^y e^{-2(y-z)}h(z)\,dz .
\]
Its adjoint has kernel spanned by \(e^{-2y}\). A phase homotopy preserves the limits and index.
