# Optimal output fidelity of separated optical cat states after final loss

Denis Titov (Independent researcher), PC-1557. Partial theoretical result.

## Model and result

Consider a fixed finite number of optical modes and independent unobserved pure-loss channels \(\mathcal L_\eta\) as the final optical element, with common intensity transmission \(0<\eta\le1\) and vacuum environment. The source may prepare **any** joint input density operator. Any ancilla measurement used for heralding is completed before this channel. For a pure target \(\psi\), fidelity here is the overlap \(F=\langle\psi|\rho_{\rm out}|\psi\rangle\). The optimal fidelity is
\[
 F_*=\|\mathcal L_\eta^*(|\psi\rangle\langle\psi|)\|.
\]
This variational identity follows by taking the supremum over input states. It also covers mixed inputs obtained by discarding auxiliary modes and all individual upstream heralds.

Fix finitely many distinct coherent amplitudes \(x_j\in\mathbb C^d\) and arbitrary complex coefficients \(c_j\) with \(\sum |c_j|^2=1\). Write \(G(y)_{ij}=\langle y_i|y_j\rangle=\exp[-(\|y_i\|^2+\|y_j\|^2)/2+y_i^\dagger y_j]\). For \(a>0\) the target is
\[
 |\psi_a\rangle=Z_a^{-1/2}\sum_j c_j|a x_j\rangle,\qquad
 Z_a=c^\dagger G(ax)c.
\]
Relative phases, positions in phase space and branch weights are programmable. The target mean total photon number is asymptotic to \(a^2\sum_j|c_j|^2\|x_j\|^2\) when this coefficient is positive, by the coherent-state matrix elements of the number operator.

**Theorem.** Set \(q=1-\eta\), allowing transmission to vary with \(a\).

1. If \(a\to\infty\) and \(q a^2\to\ell<\infty\), then
   \[
   F_*\ \longrightarrow\ \lambda_{\max}\!\left[
     c_i\bar c_j\,G(\sqrt{\ell}\,x)_{ij}\right]_{ij}.
   \]
2. If \(q a^2\to\infty\), then \(F_*\to\max_j |c_j|^2\). This includes every fixed \(0<\eta<1\).
3. In the first regime the limit is attainable with a superposition of the input coherent states \(|a x_j/\sqrt\eta\rangle\). For \(m\) branches an ideal source using a label of dimension \(m\), controlled displacements and one selected label outcome has heralding probability tending to \(1/m\). In the second regime one appropriately displaced coherent state attains the limiting fidelity.

For two equally weighted branches \(x=\pm1\) the critical limit is \((1+e^{-2\ell})/2\), independent of their relative phase. Thus limiting fidelity at least \(0.9\) requires \(\ell\le-\log(0.8)/2=0.11157177\ldots\) along sequences with a limiting scaled loss. Section 4 gives a finite bound at intensity 100.

## 1. Adjoint of a coherent-state dyad

Write \(D(v)\) for displacement, \(N\) for the number operator, and \(0^N=|0\rangle\langle0|\). For real coherent amplitudes \(\alpha,\beta\), set
\[
 u={\alpha+q\beta\over\sqrt\eta(1+q)},\qquad
 v={\beta+q\alpha\over\sqrt\eta(1+q)}.
\]
Then the exact operator identity is
\[
 \mathcal L_\eta^*(|\alpha\rangle\langle\beta|)
 = e^{-q(\alpha-\beta)^2/[2(1+q)]}\,D(u)q^N D(v)^\dagger. \tag{1}
\]
Indeed, between coherent vectors \(\langle z|\) and \(|w\rangle\), remove the common factor \(\exp[-(|z|^2+|w|^2)/2]\). The left side, from the vacuum beam-splitter dilation, has kernel
\[
 e^{q\bar z w+\sqrt\eta(\bar z\alpha+\beta w)-(\alpha^2+\beta^2)/2}.
\]
For \(D(u)q^ND(v)^\dagger\) the corresponding exponent is \(q\bar z w+(u-qv)\bar z+(v-qu)w-(u^2+v^2)/2+quv\). Substitution gives (1), since coherent vectors form a total set. The operator norm of the right side is exactly its scalar prefactor. The same calculation gives
\[
 \|q^{N/2}D(d)q^{N/2}\|=\exp[-d^2(1-q)/(2(1+q))] \tag{2}
\]
for real \(d\). In fact its kernel is that of \(D(y)q^ND(-y)^\dagger\) times this scalar, with \(y=\sqrt q\,d/(1+q)\).

The following consequences of (1)–(2) extend to complex amplitudes. A common displacement translates the two output amplitudes and translates the inputs by the displacement divided by \(\sqrt\eta\), by beam-splitter covariance. It only changes the dyad by the corresponding Weyl phases. Subtract the midpoint of \(\alpha,\beta\) and apply a passive rotation of the \(d\) modes sending their difference to the real first axis. Loss of equal transmission commutes with that rotation. Apply (1) in the first mode and the vacuum diagonal case in the other modes, then undo the rotation and displacement. Up to a scalar phase, the result is (1) with \((\alpha-\beta)^2\) replaced by \(\|\alpha-\beta\|^2\), \(N\) the total number and the same vector formulas for \(u,v\). Likewise (2) holds with \(\|d\|^2\) in its exponent. The phases needed in the final fidelity are kept by the exact compression below.

## 2. Optimality for arbitrary input states

If \(qa^2\) stays bounded, \(q\to0\) and \(\|q^N-|0\rangle\langle0|\|=q\). With \(\alpha=ax_i,\beta=ax_j\), the displacements in (1) differ from \(b_i=ax_i/\sqrt\eta,b_j=ax_j/\sqrt\eta\) by at most \(qa\|x_i-x_j\|/(\sqrt\eta(1+q))=o(1)\). The norm of the part of \(|u\rangle\) outside the line spanned by \(|b_i\rangle\) is \(\sqrt{1-\exp(-\|u-b_i\|^2)}=o(1)\), and similarly for \(v,b_j\). Let \(P\) project onto all the \(|b_i\rangle\). The adjoint target operator \(E\) therefore satisfies \(\|E-PEP\|=o(1)\) by the dyad formula, since the number of branches is fixed and \(Z_a\to1\).

Let \(V_a e_i=|b_i\rangle\). The beam splitter gives the exact entries
\[
 (V_a^\dagger E V_a)_{ij}=
 \langle ax_i|\psi_a\rangle\langle\psi_a|ax_j\rangle\,G(\sqrt q\,b)_{ij}.
\]
They tend to \(M_{ij}=c_i\bar c_jG(\sqrt\ell\,x)_{ij}\), including its complex phases. Since \(V_a^\dagger V_a=G(b)\to I\), the matrix of the compression in an orthonormal frame differs by \(o(1)\) in norm. Its largest eigenvalue tends to \(\lambda_{\max}(M)\). A normalized \(V_a v\) for a unit top eigenvector of \(M\) attains that value in the limit.

If \(qa^2\to\infty\), all off-diagonal terms vanish in operator norm by (1). For diagonal terms let \(B_i=D(b_i)q^{N/2}\). The weighted sum is \(B B^\dagger\), for the block row with columns \(|c_i| B_i\). Diagonal blocks of \(B^\dagger B\) have norm \(|c_i|^2\). By (2) the off-diagonal blocks have norms
\[
 |c_i c_j|\exp[-a^2\|x_i-x_j\|^2/(2(1+q))],
\]
which vanish uniformly over \(0<\eta\le1\). The norm is therefore at most \(\max_i|c_i|^2+o(1)\). The input \(|b_j\rangle\) produces \(|ax_j\rangle\) exactly, giving the matching lower limit at a largest weight.

## 3. Ideal preparation and its scope

Prepare the label in \(\sum v_j|j\rangle\), condition a displacement of vacuum by \(b_j\) on \(j\), and project the label onto \(m^{-1/2}\sum |j\rangle\). Its probability is \(v^\dagger V_a^\dagger V_a v/m\to1/m\). This uses exactly the state in section 2. It is an ideal resource construction counting success per attempt. Bounds on laboratory clock rate, internal control errors and the experimental implementation are separate questions. The universal upper bounds concern the last unmonitored loss segment. Operations on the emitted light or measurements on the lost light after that segment describe a different receiver.

For a single-mode regular polygon \(x_j=e^{2\pi i j/m}\), \(c_j=1/\sqrt m\), the Fourier eigenvalues of \(M\) are the Poisson residue probabilities
\[
 e^{-\ell}\sum_{n\equiv r\pmod m}\ell^n/n!,\qquad 0\le r<m .
\]
Indeed expand \(\exp(\ell e^{2\pi i(k-j)/m})\) in entry \(j,k\) of the Gram matrix. The maximizing input uses phases \(e^{-2\pi i rj/m}\) for the most probable residue. For four branches and \(\ell=2\), the unchanged phases give limiting fidelity about \(0.2264\). Choosing residue one gives about \(0.30695\). Number residues and their relation to discrete rotations are established in rotation-symmetric bosonic codes. The conclusion here is optimality over all incident states for this final-loss fidelity. [Grimsmo, Combes and Baragiola](https://arxiv.org/abs/1901.08071)

## 4. Finite bounds for a balanced even cat

Take target \((|a\rangle+|-a\rangle)/\sqrt{2(1+s)}\) with \(s=e^{-2a^2}\). Write \(b=a/\sqrt\eta\), \(d=\sqrt\eta\,a/(1+q)\), \(h=e^{-2qa^2/\eta}\), \(k=e^{-2qa^2/(1+q)}\), and \(E(v)=e^{-2v^2\eta/(1+q)}\). Then
\[
 \frac{(1+s)(1+h)}{2(1+s h)}
 \ \le\ F_*\ \le\
 \min\!\left(1,\frac{1+E(b)+k[1+E(d)]}{2(1+s)}\right). \tag{3}
\]
The lower test is the even cat of amplitude \(b\) at the input. The beam splitter gives environment overlap \(h\) and input branch overlap \(s h\). For the upper bound use (1). For \(T_\pm=D(\pm v)q^{N/2}\) the block row \(R=[T_+,T_-]\) has \(\|R\|^2\le1+E(v)\) by (2). The diagonal pair in (1) is \(RR^\dagger\) at \(v=b\). The cross pair is \(k R J R^\dagger\) at \(v=d\), where \(J\) exchanges the two blocks and has norm one. This proves (3) in the full oscillator space.

At \(a^2=100\) the mean photon number is \(100\tanh(100)\). At transmission \(0.998883\) the upper bound is below \(0.899998\). At transmission \(0.998886\) the explicit input gives fidelity above \(0.900037\). Thus the transmission threshold for fidelity \(0.9\) lies between **99.8883% and 99.8886%**. Monotonicity of \(F_*\) follows from the composition law for pure loss. The assertions at the two transmissions are certified by rational bounds on exponentials in [the verification script](verify.py).

## Sources and comparison

The source question specifies scalable non-Gaussian optical-state preparation. [Physics Commons PC-1557](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1557)

Input optimization via an adjoint channel is a known error pre-compensation method. The effect of attenuation on a prescribed coherent superposition is also established. The result above optimizes over all input states of the modes, gives a spectral formula for any fixed finite coherent constellation in the critical regime, and supplies a two-sided finite transmission test. These claims are made for the specified loss model. [Quantum error pre-compensation](https://arxiv.org/abs/2309.01434) · [Optimizing decoherence in the generation of optical Schrödinger cat states](https://arxiv.org/abs/2509.02726)
