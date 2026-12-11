# Two receivers for the ten-dimensional entangled composition of PPT maps

Denis Titov · Independent researcher · Physics Commons, Problem 99 · 11 December 2026

**Theorem.** Let \(Z\) be the exact \(10\)-by-\(10\) bipartite Choi operator in equations (6.3)–(6.5) and (7.1) of the OpenAI preprint. There is a positive density matrix \(X_{AB_1B_2}\), invariant under exchanging \(B_1,B_2\), with
\[
  X_{AB_1}=X_{AB_2}=Z/\operatorname{Tr}Z .
\]
Consequently the trace-preserving pair on \(M_{10}\) obtained by Soga's normalization has an **antidegradable composition with entangled Choi state**. Its maximum number of receivers lies between **2 and 9 inclusive**. The upper bound comes from earlier work. The contribution here is to certify the two-output extension for the exact example. The general existence question of Problem 99 remains open. [OpenAI, §§6–8](https://github.com/openai/math/blob/main/preprints/Entanglement-with-zero-distillable-secret-key-in-local-dimension-ten-September-27-2026/paper.pdf) · [Soga's submission and paper](https://github.com/OpenRSI-Foundation/physics-commons/issues/462) · [Problem 99](https://openrsi.foundation/openrsi-physics/#task-frontier-ppt2-antidegradable)

## From the published maps to the channel assertion

Write \(F=S\circ T_{10}:M_{10}\to M_6\), \(G=R^\dagger:M_6\to M_{10}\), as in (6.5). The embeddings on the middle six coordinates cancel in the composite. OpenAI proved that its nonzero positive Choi operator \(Z\) has a range containing no product vector. In particular \(Z/\operatorname{Tr}Z\) is entangled. Soga showed how to make both steps trace preserving. Set \(D=G^\dagger(I)\), \(C=F^\dagger(D)\), both positive definite, replace the two steps by
\[
 F'(x)=D^{1/2}F(C^{-1/2}xC^{-1/2})D^{1/2},
 \qquad G'(y)=G(D^{-1/2}yD^{-1/2}),
\]
and use the six-coordinate embedding on the intermediate system. The composite's Choi operator changes by an invertible congruence on the reference \(A\). Applying the same reference congruence to the joint operator, with the scalar restoring the Choi normalization, transports the extension. Its reference marginal then guarantees the joint map preserves trace. Entanglement also survives the invertible local congruence. A channel has an extension with two identical output marginals precisely when it is antidegradable. The independent exclusion of ten receivers for this exact \(Z\) is in Soga's application of the product-kernel theorem to the OpenAI construction. [Soga, section on the composition from Problem 99](https://github.com/OpenRSI-Foundation/physics-commons/issues/462) · [Myhr and Lütkenhaus, Lemma 5](https://arxiv.org/abs/0812.3667)

The certificate uses the four numerical matrices printed in (7.1). The evaluator forms \(L(E_{ij})=M_i^\mathsf{T}M_j\), \(L\otimes L\), both rectangular maps, and their composition on all matrix units using integers. Its symmetric basis consists of the four diagonal tensors and pairwise sums and differences of the six off-diagonal symmetric basis tensors in lexicographic order. Twice this rotated basis is integral. The exterior basis multiplied by \(\sqrt{2}\) is integral as well. The resulting Choi numerator equals \(64Z\) in these orthonormal coordinates. Its trace is \(8\,333\,334\,450\,048\). Its first diagonal entry divided by 64 is \(10\,077\,696\), the explicit test value printed after the proof of Theorem 1.2. The independent readback agrees entrywise with the two live corners of the earlier eleven-dimensional channel records. Their erasure components play no part in this proof. Put \(J=Z/\operatorname{Tr}Z\). [Source reconstruction](forward_core.py) · [Earlier published matrices](https://github.com/DTitovAI/physics-commons-research/blob/4ac95308f017275aa8601ffad23c1861f8eff386/problem-99-flagged-sharing/submission/certificate.json)

## An exact extension from a certified residual

All spaces in the calculation can be taken real. A real positive semidefinite matrix is positive semidefinite on the complexification. The following changes of coordinates and estimates define an exact joint operator.

1. Take the invertible dyadic \(10\times10\) matrix \(r\) in the certificate, \(t=r^{-1}\), and \(J'=(t\otimes t)J(t\otimes t)^\mathsf T\). Returning to the original coordinates applies \(r\) on all three systems. The marginal in the transformed coordinates must therefore trace the spectator against \(r^\mathsf T r\). This weight is essential for a nonunitary output transformation.

2. Let \(P_0\) be the exact orthogonal projector onto \(\ker J'\), and \(Q=I-P_0\). The rank of \(J\) is 80. The two receiver-swap projectors are \(E_\pm=(I\pm\mathrm{Swap})/2\). Define
   \[
   \mathcal H_\pm=\operatorname{ran}E_\pm\ \cap\ \ker(P_0\otimes I),\qquad
   P_\pm=\operatorname{proj}_{\mathcal H_\pm}.
   \]
   A vector in either space is also supported on \(Q\) for the other reference/receiver pair, by the swap relation. The two dimensions are 350 and 270. Integer ranks of the constraints in the original coordinates are 200 and 180 on spaces of dimensions 550 and 450. The common invertible change of variables preserves the ranks separately in both parities.

3. Write \(V,H_\pm,C_\pm\) for the proposed support frame, joint frames and square factors in the certificate. The columns of \(H_\pm\) have exact swap parity. Set \(Y=QV\), \(B_s=P_s H_s\), for \(s\in\{+,-\}\). The columns of \(Y\) span \(\operatorname{ran}J'\). For each receiver coordinate \(b\) set
   \[
       W_{s,b}=(Y^\mathsf T\otimes\langle b|r)B_s .
   \]
   With Frobenius inner products on symmetric matrices, define
   \[
     \mathcal L(X_+,X_-)=\sum_{s,b}W_{s,b}X_sW_{s,b}^\mathsf T,\qquad T=Y^\mathsf TJ'Y .
   \]
   If the two input blocks are positive and \(\mathcal L(X_+,X_-)=T\), then \(\sum_s B_s X_s B_s^\mathsf T\) has the required weighted marginal. Indeed the marginal is supported on \(\operatorname{ran}Q\), where compression by \(Y\) determines it uniquely. The joint operator is invariant under receiver exchange, so the same equality holds for the other marginal.

4. Start with \(X_s^0=C_sC_s^\mathsf T+\delta I\), \(\delta=2^{-21}\). The certifier establishes
   \[
       \sigma_{\min}(\mathcal L)>1,\qquad
       \|T-\mathcal L(X^0)\|_F<3.91\,10^{-9}.
   \]
   Here the first inequality means that \(\mathcal L\mathcal L^*\) is invertible on the entire \(3240\)-dimensional codomain of real symmetric \(80\times80\) matrices, with least eigenvalue greater than one. The exact correction
   \[
       \Delta=\mathcal L^*(\mathcal L\mathcal L^*)^{-1}(T-\mathcal L(X^0))
   \]
   then satisfies \(\|\Delta\|_F<3.91\,10^{-9}\), using the direct-sum Frobenius norm on the pair of input blocks. Each block correction has operator norm at most this bound. Both \(X_s^0+\Delta_s\) therefore have least eigenvalue greater than \(4.72\,10^{-7}\). The marginal of the corrected operator equals \(T\) exactly. Finally conjugate the joint operator by \(r^{\otimes3}\). This gives both physical marginals \(J\) and trace one. This formula defines the extension by finite linear algebra. In these rotated coordinates the exact projectors, blocks, linear map and corrected joint operator are rational, as is seen in matrix-entry coordinates with their Frobenius inner products.

The same proof gives a relative neighborhood of the given marginal. If a real symmetric target is supported on \(Q\) in the transformed coordinates and its compression by \(Y\) differs from \(T\) by less than \(4.72\,10^{-7}\) in Frobenius norm, the same right inverse gives positive joint blocks. Trace-one targets in the original coordinates consequently have symmetric extensions. This neighborhood is within the specified support.

## How the inequalities are certified

The exact integer nullspace and the rational formula \(K_0(K_0^\mathsf TK_0)^{-1}K_0^\mathsf T\), for a full basis \(K_0\) of the transformed kernel, determine \(P_0\). It and \(J'\) are rounded to a grid of spacing \(2^{-50}\) with an explicit Frobenius enclosure. A proposed orthonormal kernel frame \(\widehat K\) is replaced conceptually by \(K=P_0\widehat K\). The script bounds this change and shows \(K\) has full column rank. It does the same for \(Y\).

In each parity, the exact constraint \(A_s=(K^\mathsf T\otimes I)E_s\) has the rank computed in step 2. The verifier compresses it between near-isometric left and right frames of that rank and compares the compression with a positive diagonal matrix. The stated errors give a lower bound \(1/4\) on every nonzero singular value of \(A_s\). Therefore \(\|H_s-P_sH_s\|_F\le4\|A_sH_s\|_F\) for the supplied parity frame. Both frame changes are below \(1.8\,10^{-10}\). This controls joint support before matching the marginal.

Let \(\widehat W_{s,b}\) be the computed receiver fields, and \(\epsilon_s\) bound the Frobenius norm of the stacked errors. For the marginal map, the induced Hilbert–Schmidt operator error is bounded by
\[
  \|\mathcal L-\widehat{\mathcal L}\|\le
  \sum_s(2\|\widehat W_s\|_F+\epsilon_s)\epsilon_s <1.17\,10^{-7}.
\]
This follows by expanding the two-sided products for each receiver and applying Cauchy–Schwarz over receivers. It also bounds the marginal error for each proposed block by the corresponding summand times that block's Frobenius norm. The target compression, block-factor contractions and residual include their own arithmetic bounds.

To certify surjectivity, form \(D^s_{bc}=\widehat W_{s,b}\widehat W_{s,c}^{\mathsf T}\). The Gram map sends \(M\) to \(\sum_{s,b,c}D^s_{bc}M(D^s_{bc})^\mathsf T\). Its matrix in Frobenius-orthonormal symmetric coordinates is computed by contracting these tensors. A proposed triangular factor \(L\) obeys
\[
       \|\widehat{\mathcal L}\widehat{\mathcal L}^*-2I-LL^\mathsf T\|_F
       < 2.4\,10^{-10}.
\]
Thus the smallest singular value of \(\mathcal L\) exceeds \(\sqrt{2-2.4\,10^{-10}}-1.17\,10^{-7}>1\). The matrices proposed by the eigensolver, SVD and Cholesky routines are checked by their residuals.

Each verified matrix product splits its inputs into three signed base-\(2^{19}\) digits after scaling by powers of two. Every partial integer dot product and every partial sum fits below \(2^{53}\) in absolute value. The slower verifier accumulates these products in signed 64-bit integers. The fast path uses binary64 dot products in their exact integer range. Both then convert the resulting integers to binary64 exactly. The verifier bounds the omitted digit tails, the rounding in combining the nine scaled products and all subsequent arithmetic. Frobenius norm upper bounds include a factor \(1.000001\), compared with less than \(2\,10^{-8}\) relative error even for sequential positive summation over any array used. CPU double precision and assertions enabled are required. [Verifier](verify_extension.py) · [Recorded verification](verification.json)

## Reproducing and interpreting the result

Run the following in this directory with Python 3, NumPy, SciPy and python-flint installed. The saved frames are sufficient. The second command can also take the path to the public dimension-eleven channel records from issue 508.

~~~sh
python3 -B verify_extension.py --integer-products
python3 -B readback.py
~~~

The data file is [forward-frames.npz](forward-frames.npz), SHA-256 \(\texttt{b5c94d5afe163c914f50162fa3920da0b65b0e2f92ef7048d66a1b52d24ec3d8}\). The second calculation rebuilds all 10,000 source entries by composing the earlier serialized channels and checks both physical marginals directly before the exact correction. Each residual is less than \(4.3\,10^{-13}\) in that floating-point cross-check. The proof of exact equality is step 4. [Independent readback](readback.py) · [Recorded readback](readback.json)

The proposal was found by positivity projections on the two reduced parity spaces while enforcing the weighted marginal. To regenerate a proposal use the following command. Numerical solver conventions can change the bases and the file hash. Each regenerated proposal can be tested by the same verifier.

~~~sh
python3 -B search_extension.py --balance 5 --steps 160 --every 10 --floor 4e-6 --output /tmp/pc99-proposal.npz --certificate /tmp/pc99-frames.npz
python3 -B verify_extension.py /tmp/pc99-frames.npz
~~~

The computation is a post-freeze mathematical contribution. Its input is the exact matrix specified in the public paper. The rank-80 support is used throughout, so the proof makes no identification with a separately rounded benchmark submission. The earlier flagged forward construction in issue 508 and the trace-preserving dimension-21 switch are different channels. Physics Commons' 100-point target requires a composition that **fails** this two-output test. Other pairs remain possible. [Earlier flagged result](https://github.com/OpenRSI-Foundation/physics-commons/issues/508) · [Benchmark goal](https://openrsi.foundation/openrsi-physics/#task-frontier-ppt2-antidegradable)
