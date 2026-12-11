# Sharing a non-entanglement-breaking composition of PPT channels

Denis Titov · Independent researcher · OpenPhysics-Bench Problem 99

The question asks whether two trace-preserving PPT channels can compose to a channel without a two-receiver extension. Here an extension to \(k\) receivers is a channel whose marginal at each of its \(k\) outputs equals the specified channel, on every input, including inputs entangled with a reference. The receivers' outputs can be correlated. A two-receiver extension is equivalent to antidegradability. We study a concrete construction for which such extensions exist and bound how far sharing can go. [Problem 99](https://openrsi.foundation/openrsi-physics/#task-frontier-ppt2-antidegradable) · [Myhr and Lütkenhaus, Lemma 5](https://arxiv.org/abs/0812.3667)

**Results.** The trace-preserving dimension-21 channel of Proposition 8.1 of the OpenAI preprint, applied to its dimension-ten example with exactly its stated scalings, has a square admitting a **three-receiver extension**. Keeping the forward order gives two trace-preserving PPT channels on dimension **11**, within the dimension limit of Problem 99. Their composition is entanglement preserving in the precise sense that its Choi state is nonseparable. It admits at least **38** receivers and cannot admit **350**. Each integer in the effect comparisons below was certified with rational arithmetic. The interval for the true maximum is \([38,349]\). A further dilution gives, for each prescribed finite \(k\), a dimension-eleven non-entanglement-breaking composition with at least \(k\) receivers. These pairs can depend on \(k\). The existence of a composition failing the two-receiver test, including the status of the benchmark's differently normalized dimension-ten reference pair, is open here. [OpenAI preprint, §§6–8](https://github.com/openai/math/tree/main/preprints/Entanglement-with-zero-distillable-secret-key-in-local-dimension-ten-September-27-2026)

## A channel with a distinguishable failure outcome

Let \(\Gamma\) be a completely positive trace-nonincreasing map into a live output subspace \(B\), and set \(E=\Gamma^\dagger(I)\). Write \(P_e\) for an orthogonal one-dimensional failure flag. The trace-preserving completion is
\[
 \mathcal F_\Gamma(X)=\Gamma(X)\oplus\operatorname{Tr}[(I-E)X]P_e .
\]
There is a permutation-symmetric \(k\)-receiver extension **with at most one live receiver on every trial** if and only if \(kE\preceq I\). For sufficiency use
\[
  \mathcal B_k(X)=\sum_{j=1}^k P_e^{\otimes(j-1)}\otimes\Gamma(X)
         \otimes P_e^{\otimes(k-j)}
       +\operatorname{Tr}[(I-kE)X]P_e^{\otimes k}.
\]
Each term is CP, and the traces sum to \(\operatorname{Tr}X\). A single receiver sees precisely \(\mathcal F_\Gamma\), because the other \(k-1\) live branches and the all-flag branch give it the required failure probability. Conversely the expected number of live outcomes is \(k\operatorname{Tr}(EX)\) on every density operator \(X\), so the restriction to at most one implies \(kE\preceq I\). The same necessity gives \(kE\preceq qI\) if one can rule out more than \(q\) simultaneous live outcomes. General extensions need not meet a one-live restriction. Flagged trace-preserving completion itself is a prior construction; the source attributes it to Filippov and the block switch to Christandl, Müller-Hermes and Wolf. [OpenAI preprint, §8](https://github.com/openai/math/tree/main/preprints/Entanglement-with-zero-distillable-secret-key-in-local-dimension-ten-September-27-2026)

## The two particular channels

Use the printed data \(M_i\), \(i=0,\ldots,3\), in equation (7.1) of the preprint. Define \(L(|i\rangle\langle j|)=M_i^\mathsf T M_j\), and take the usual real isometries \(U:\mathbb C^{10}\to\mathrm{Sym}^2\mathbb C^4\), \(V:\mathbb C^6\to\wedge^2\mathbb C^4\) in the symmetric and alternating tensor bases. Let \(K\) be the signed complementary-pair permutation from equation (6.3), and \(i:\mathbb C^6\hookrightarrow\mathbb C^{10}\) the first-coordinate embedding. The source defines
\[
 S(X)=V^*(L\otimes L)(UXU^*)V,\quad R(X)=K S(X)^\mathsf T K^*,\quad
 \Phi_1(X)=i S(X^\mathsf T)i^*,\quad \Phi_2(Y)=R^\dagger(i^*Yi).
\]
The preprint proves that these two square maps are PPT and \(Z=J(\Phi_2\Phi_1)\) is nonzero, positive and has product-free range. It also gives 20 kernel rays \(u_\ell\otimes u_\ell\) of \(Z\) such that any ten of the \(u_\ell\) span \(\mathbb C^{10}\). These are inputs from the original authors. [OpenAI preprint, Proposition 6.1 and Theorem 1.2](https://github.com/openai/math/tree/main/preprints/Entanglement-with-zero-distillable-secret-key-in-local-dimension-ten-September-27-2026)

Write \(A_i=\Phi_i^\dagger(I)\) and \(c_i=1/(1+\operatorname{Tr}A_i)\). On \(\mathbb C^{10}\oplus\mathbb Ce\) make two separate channels \(\Lambda_i\) by discarding off-diagonal input blocks, sending the input flag to itself, and sending the live block \(X\) through \(\mathcal F_{c_i\Phi_i}(X)\). Positivity of \(A_i\) gives \(c_i A_i\preceq I\). Each map is CP and trace preserving, and output transposition preserves complete positivity since the live map is PPT and the flag is real. Their forward composition has live map \(\Gamma_f=c_1c_2\Phi_2\Phi_1\). Its successful Choi corner, obtained by projecting the reference and output onto the ten live coordinates, is \(c_1c_2 Z\). Local projection preserves separability, so the full Choi matrix is entangled.

The single channel \(\Theta\) in the source has two ten-dimensional inputs/outputs in a switch and one terminal flag. Equation (8.3) discards coherences between the three blocks and transfers the first live block through \(c_1\Phi_1\) to the second, and the second through \(c_2\Phi_2\) to the first. After two applications the orthogonal live blocks have success effects
\[
  E_f=c_1c_2\Phi_1^\dagger(A_2),\qquad E_r=c_1c_2\Phi_2^\dagger(A_1).
\]
The total live effect of \(\Theta^2\) is \(E_f\oplus E_r\oplus0\). The dimension-eleven pair above retains the forward effect and one absorbing flag. Its forward branch and the forward branch of the dimension-21 square are related by isometries.

## Exact effect comparisons

Both traces before scaling are 1,485,979. Thus \(c_1=c_2=1/1{,}485{,}980\). For each row the fourth column gives an order at which the leading principal minor of the next margin is strictly negative in the unrotated coordinates used by the first computation. At the stated last integer all the relevant leading minors are strictly positive.

| Effect \(E\) | Budget \(q\) | Last \(k\) with \(kE\preceq q I\) | Negative order at \(k+1\) |
| --- | ---: | ---: | ---: |
| First step \(c_1 A_1\) | 1 | 1 | 9 |
| Second step \(c_2 A_2\), active six coordinates | 1 | 1 | 4 |
| Forward \(E_f\) | 1 | 38 | 10 |
| Reverse \(E_r\), active six coordinates | 1 | 3 | 2 |
| Forward \(E_f\) | 9 | 349 | 10 |

In particular \(3(E_f\oplus E_r\oplus0)\preceq I\), establishing the three-output result. The single-live construction also proves the forward lower bound 38. Failure at 39 only rules out that restricted construction. The upper bound on unrestricted extensions uses the following argument.

**Reconstruction of the arithmetic.** Let \(U_0,V_0\) have unnormalized symmetric and alternating columns, \(D=U_0^\mathsf T U_0\) with entries 1 on diagonal pairs and 2 on off-diagonal pairs, \(Q_r[a,i]=M_i[r,a]\), and \(B_{rt}=V_0^\mathsf T(Q_r\otimes Q_t)U_0\). A Kraus family for \(S\) is \(B_{rt}D^{-1/2}/\sqrt2\). All \(M_i^\mathsf T M_j\) are symmetric and invariant under swapping \(i,j\); it follows that \(S\) is invariant under input and output transpose. In unnormalized coordinates set
\[
 \begin{split}
 F&=\tfrac12\sum B^\mathsf T B,\quad
 G=\tfrac12K\Big(\sum B D^{-1}B^\mathsf T\Big)K^\mathsf T,\\
 P&=\tfrac12\sum B^\mathsf T G B,\quad
 Q=\tfrac12K\Big(\sum B D^{-1}F D^{-1} B^\mathsf T\Big)K^\mathsf T.
 \end{split}
\]
The first effect before scaling is \(D^{-1/2}F D^{-1/2}\); the second is \(G\) on its six active coordinates. The two composite effects are \(c_1c_2D^{-1/2}P D^{-1/2}\) and \(c_1c_2 Q\). Congruence by \(D^{1/2}\) makes every sign comparison rational. One implementation uses these sums and exact leading minors. A second constructs the action on all matrix units from \(M_i^\mathsf T M_j\) and uses Newton identities for characteristic coefficients. The test matrices are similar to symmetric ones. Positive coefficients of \(\det(xI+H)\) exclude negative eigenvalues for real-spectral \(H\), and a negative coefficient rules out positive semidefiniteness. The exported Choi matrices provide a third route to the forward and reverse effects. [Leading minors](verification.json) · [Characteristic coefficients](crosscheck.json) · [Choi readback](serialized.json)

## An upper bound for general extensions

Dephase every receiver between live and flagged subspaces in an arbitrary joint extension. Each marginal is already dephased, so this preserves it. Restrict the reference to the forward ten-dimensional input. A block with ten or more simultaneous live outputs must vanish. To see this, select ten live sites. The positive joint Choi matrix has zero expectation on the kernel projector of \(u_\ell\otimes u_\ell\) on the reference and any selected receiver, tensored with the identity elsewhere: its expectation is zero already in their reference/receiver marginal. A positive matrix with that expectation is supported in the corresponding kernel. These conditions pass to each positive flag-pattern block.

Take a vector in the range of such a block and contract its ten chosen receivers with \(u_{\ell_1},\ldots,u_{\ell_{10}}\), with all labels distinct. The resulting vector is orthogonal on its reference index to all ten \(u_{\ell_j}\); they span, so it vanishes, with arbitrary spectator indices. The tensor products from distinct labels span the ten-fold tensor product. Indeed, successively expand each factor of an arbitrary elementary tensor as a linear combination of unused frame vectors. After at most nine exclusions at least eleven vectors remain, so every expansion is possible. This forces the block to vanish. This argument uses the previously recognized ten-live kernel obstruction. We apply it to all flag patterns of a different trace-preserving pair; a flagged extension may have many more than ten receivers since most can see the flag. [Yohtaro Soga, issue 462 and the earlier benchmark result cited there](https://github.com/OpenRSI-Foundation/physics-commons/issues/462)

The sum of live probabilities at \(k\) receivers is at most 9 on every input supported on the live reference, hence \(kE_f\preceq9I\). The last row of the table excludes \(k=350\), and larger counts would marginalize to 350. This yields the claimed upper bound 349.

Finally, for a prescribed finite \(k\ge1\), multiply the first channel's successful operation by \(1/k\), moving all missing trace to its absorbing flag. The channels remain PPT and trace preserving. Their composite has forward effect \(E_f/k\), so the displayed joint construction works for \(k\) receivers. The nonseparable successful Choi corner survives multiplication by this strictly positive scalar. This is an explicit fixed-dimension instance of the familiar dilution mechanism; the success probability decreases with \(k\).

## The submitted matrices, priority and scope of the check

To export exact real rational coordinates, pair the six off-diagonal symmetric basis vectors and replace each pair by its normalized sum and difference. Their coefficients in the original tensor product are now \(\pm1/2\). The four diagonal symmetric vectors retain coefficient 1. Twice this basis is an integer matrix, and \(V_0/\sqrt2\) enters every Choi coefficient twice. This gives a common Choi denominator \(8(1{,}485{,}980)\). Only the initial and final ten-dimensional live basis is rotated. The six intermediate coordinates stay in the same basis for the two steps. The program reads the exported pair of dimension 11 and verifies both maps' PPT and trace-preserving conditions. It returns L0, 0 points; no dual witness against two receivers was submitted. The mathematical claims about sharing and nonseparability are assessed by the arguments and exact computations above. [Choi data](submission/certificate.json) · [Official output](check_output.txt)

This is a post-freeze written contribution. The four input matrices come from printed equation (7.1). During source comparison the public authors' verification file was also consulted to check their transcription. The computations of the effects, real rational channel export and joint channels here are our own. We consulted the later public discussion in issue 462, and the separate December work on secret-key capacity for context. We request mathematical review without a claim to historical leaderboard credit. [OpenAI preprint and associated files](https://github.com/openai/math/tree/main/preprints/Entanglement-with-zero-distillable-secret-key-in-local-dimension-ten-September-27-2026) · [Issue 462](https://github.com/OpenRSI-Foundation/physics-commons/issues/462) · [Das, Bäuml and Horodecki](https://arxiv.org/abs/2612.02372) · [Reproduction](README.md)
