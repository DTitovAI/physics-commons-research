# Eliminating a nearly bypassed helper in a heralded controlled-sign gate

Denis Titov (Independent researcher), OpenPhysics Problem 93. Partial mathematical result.

Two qubits use four designated optical rails, one photon per pair. A single fixed outcome on all other output modes must induce \(s\,\mathrm{CZ}\) on the whole dual-rail code, including zero leakage. Its input-independent probability is \(p=|s|^2\). Three independent ancillary single photons and any number of vacuum modes are allowed. The unrestricted comparator is \(2/27\), obtained by including a bypass photon in Knill's gate. We give a two-helper approximation with a uniform error bound, an exact optimum for independent arms and a restriction on arbitrary interferometers.

## Removing a nearly bypassed helper

Select one occupied helper input \(a\) and one of the three one-photon herald outputs \(h\). Set \(t=|U_{ha}|\) for the single-particle interferometer and \(\varepsilon=1-t^2\). For \(\varepsilon\le1/2\) there exists a static passive circuit with **two** single-photon helpers, extra vacuum modes and one fixed counting pattern whose unnormalized heralded map \(K_2\) satisfies
\[
 \|K_3-K_2\|\le 6t\varepsilon^2\le 6\varepsilon^2 . \tag{A}
\]
An overall phase may be chosen freely. This bound is on the operator from the whole two-photon signal space to its two-photon output, including leakage rails within that space. It applies to any \(K_3\), even when it fails to implement a gate. The success probabilities on every input differ by at most \(12\varepsilon^2\), since both branches are contractions. For 99% single-particle transmission into the selected detector this is at most \(0.0012\) in absolute probability. The two-helper approximation can have a small gate error, so (A) by itself does not compare exact optima.

**Reduction to one optical mode.** Absorb input and output phases to make the selected matrix entry \(t\) real. Unitary changes of basis on the remaining modes reduce the mixing across the selected one-dimensional port to a two-mode beam splitter with amplitude transmission \(t\); all other modes bypass it. To see this, resolve \(U|a\rangle\) into its component \(t|h\rangle\) and its unit complementary direction, and do the same for \(U^\dagger|h\rangle\). Unitarity carries the orthogonal complements of the resulting two-dimensional subspaces isometrically onto each other. Both passive changes of basis remain part of the circuit.

Taking the matrix element between one photon in \(a\) and one in \(h\) induces a diagonal filter on the coupled collective mode. On \(n\) photons its amplitude is
\[
 f(n)=t^{n+1}-n(1-t^2)t^{n-1}
      =t^{n+1}(1-ny),\qquad y=\varepsilon/t^2 .
\]
The two terms are the unchanged path and the exchange of the helper photon with any of the \(n\) signal photons. This single-photon catalysis identity is standard. [Lvovsky and Mlynek](https://arxiv.org/abs/quant-ph/0202164)

Replace the filter by \(g(n)=t[t(1-y)]^n\). The mode transmission amplitude \(t(1-y)\) is in \([0,1]\); realize it by coupling to vacuum and heralding vacuum. The scalar \(t\) can be supplied by attenuating one of the two remaining single-photon helper inputs with amplitude \(t\) and heralding vacuum in the tap, before all other optics. Thus the replacement is a physical two-helper branch. It agrees exactly for zero and one photon. For \(0\le y\le1\) and \(2\le n\le4\),
\[
 0\le g(n)-f(n)
 =t^{n+1}\big[(1-y)^n-1+ny\big]
 \le {n\choose2}t^{n-3}\varepsilon^2
 \le 6t\varepsilon^2 .
\]
The first upper bound follows by Taylor's formula with second derivative at most \(n(n-1)\). The last uses \(t\ge1/\sqrt2\). There are only four photons left after isolating the helper port, including the other two helpers. Unitaries and fixed herald projections cannot increase the resulting operator-norm error. This proves (A). On the four-photon component \(g(4)-f(4)=6\varepsilon^2+O(\varepsilon^3)\), so the quadratic order of this specific filter replacement is attained.

## A. Independent arms with arbitrary input and output couplers

Let the logical zero rail of each qubit be a lossless bypass. The two one rails enter an arbitrary passive two-port \(U\), then an independent single-mode optical process in each arm, then another arbitrary passive two-port \(V\). Each arm can contain a passive interferometer, its own number-state resources and its own fixed photon-count outcome. An additional unchanged photon on a spectator line is allowed. No ancillary or measured mode is shared between arms. Both arm processes maintain signal photon number on success. In fact this last condition is forced for a nonzero vacuum-to-vacuum amplitude with number-state inputs and fixed counts, as the photon-number shift of each arm is fixed and neither arm can have negative output occupation on vacuum. The two zero rails can carry known fixed phases, which are absorbed in the choice of rail coordinates.

**Rigidity and sharp probability.** In this architecture every exact controlled-sign with \(p>0\) requires a balanced input coupler. After one-particle phases are absorbed, the output coupler undoes it and each arm realizes the single-mode nonlinear sign on occupations \(0,1,2\). Consequently \(p\le 1/16\). The value \(1/16\) is attained with three auxiliary single photons, counting the spectator.

**Proof.** Write the two arm amplitudes on \(n\) signal photons as \(f_n,g_n\). Both logical photons on their zero rails give \(s=f_0g_0\ne0\). In the single-active-photon sector the active photon must return to its original rail with amplitude \(s\), since the other qubit occupies a lossless bypass. This holds for either incident rail and includes leakage into the wrong rail. Therefore
\[
 V\,\mathrm{diag}(f_1/f_0,g_1/g_0)\,U=I_2 .
\]
Both ratios have unit modulus. Absorb their phases by single-mode phase shifts, multiplying the \(n\)-photon amplitudes by the \(n\)-th powers of the inverse phases. The corrected \(V\) is then \(U^\dagger\). For the logical input \(11\), let \(v=\Gamma_2(U)|1,1\rangle\), where \(\Gamma_2\) is the induced two-photon transformation. In the normalized occupation basis \(20,11,02\), the remaining requirement is
\[
 \mathrm{diag}(u,1,w)v=-v,\qquad
 u=f_2 f_0/f_1^2,\quad w=g_2 g_0/g_1^2 .
\]
The middle component of \(v\) is the permanent of \(U\). Writing the first row of \(U\) as \((a,b)\), the second is \(e^{i\delta}(-\bar b,\bar a)\), so the permanent is \(e^{i\delta}(|a|^2-|b|^2)\). It must vanish. Then both bunched components \(\sqrt2 U_{11}U_{12}\) and \(\sqrt2 U_{21}U_{22}\) are nonzero, forcing \(u=w=-1\). Each compensated filter therefore has amplitudes proportional to \((1,1,-1)\). Eisert's theorem bounds each independent single-mode nonlinear-sign success probability by \(1/4\) under static passive optics and postselection. Multiplication gives \(1/16\). [Eisert, PRL 95, 040502](https://arxiv.org/abs/quant-ph/0409156)

For attainment, a single arm has the real symmetric submatrix on its signal and single-photon helper
\[
 \begin{pmatrix} t&b\\ b&d \end{pmatrix},
 \qquad t=1-\sqrt2,\quad b=2^{-1/4},\quad d=1/2 .
\]
Its eigenvalues are \(1\) and \(1/2-\sqrt2\); it dilates to an orthogonal interferometer with one vacuum mode. Select one helper photon and vacuum on the extra output. The amplitudes for \(n=0,1,2\) are \(d,\ td+b^2,\ t^2d+2tb^2\), giving \(1/2,1/2,-1/2\). Use two independent copies between balanced inverse couplers, and put the third single photon on a bypass ending at the third designated detector. This reproduces the familiar KLM success probability. The converse above allows arbitrary unbalanced couplers and arbitrary independent filters at the start of the argument. [Knill, Laflamme and Milburn](https://arxiv.org/abs/quant-ph/0006088)

## B. A quantitative restriction on any interferometer

Let \(H\) be the \(4\times3\) submatrix taking the **three occupied** ancillary input modes to the four signal output rails. Write \(\sigma_2(H)\) for its second largest singular value. The vacuum columns are omitted. Allow an arbitrary static passive network including mixing between arms, bypass rails and helpers. Then
\[
 p\le 2\sigma_2(H)^2 . \tag{1}
\]
For a probability strictly above \(2/27\) the second squared singular value must therefore be strictly greater than \(1/27\). Rank at most one precludes any positive exact success. The argument does not require independence of the accepted counts within the fixed pattern.

**Proof.** Feed in \(|+\rangle|+\rangle\). This is one photon in each of two orthogonal single-particle modes. Write \(u,v\in\mathbb C^4\) for their projections to the signal output rails after the interferometer. The unconditioned one-particle density matrix on these rails, with trace equal to the mean signal photon number, is
\[
 R=uu^\dagger+vv^\dagger+HH^\dagger .
\]
This follows immediately by propagating the initially diagonal occupations of five orthogonal one-photon modes. A normalized maximally entangled dual-rail two-qubit state has one-particle matrix \(I_4/2\). The two diagonal blocks are its single-qubit reductions, while off-block one-body operators change the rail occupations. The success output \(\mathrm{CZ}|++\rangle\) is such a state. Since an unconditional number expectation is the sum over detection outcomes of their nonnegative contributions, \(R\succeq p I_4/2\). Take a unit vector orthogonal to \(u,v\) and a leading left singular vector of \(H\). Its expectation of \(R\) is at most \(\sigma_2(H)^2\). This proves (1).

**A phase-resolved test.** Write \(T_0,T_1,T_2,T_3\in\mathbb C^4\) for the four signal columns, projected to the four signal output rails and ordered by qubit. For any unit rail vector \(z\),
\[
 p\le (|z^\dagger T_0|-|z^\dagger T_1|)^2+
       (|z^\dagger T_2|-|z^\dagger T_3|)^2+2\|H^\dagger z\|^2 . \tag{2}
\]
Apply the same proof to the equatorial inputs \((|0\rangle+e^{i\phi}|1\rangle)/\sqrt2\) and \((|0\rangle+e^{i\theta}|1\rangle)/\sqrt2\). The ideal output remains maximally entangled. For fixed \(z\), minimize its unconditional occupation over the two independent phases. The two differences of magnitudes are exactly these minima.

**Finite fidelity variant.** For the \(++\) input, suppose the normalized successful output has exactly two signal photons and fidelity \(F\) (squared-overlap convention) to the ideal output. With \(m=\min(1/4,\sigma_2(H)^2/p)\) for \(p>0\), one also has
\[
 F\le\left(\sqrt{3(1-m)/4}+\sqrt{m/4}\right)^2.
\]
Use the dark direction \(z\) in (1). The conditional probability that at least one photon occupies \(z\) is at most \(\sigma_2(H)^2/p\). For the ideal output it is at least \(1/4\), since its mean occupation is \(1/2\) and the maximum is two. Fidelity cannot decrease on making this binary measurement. For \(m<1/4\) the largest overlap of the two binary distributions occurs at the nearest endpoints, giving the displayed bound. For \(m=1/4\) the bound is one.

## Comparison and verification

The \(2/27\) circuit, single-photon catalysis, the conventional balanced two-filter construction and the single-filter \(1/4\) theorem are prior results. Numerical optimization with extra ancillas has also been reported. The claims submitted here are the passive two-helper approximation (A), the converse for independent arms and the occupied-helper bounds (1)–(2) with their specified assumptions. The unrestricted success optimum remains open. [Catalogue](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-cz-3photons) · [Uskov et al.](https://arxiv.org/abs/0808.1926) · [Related resource no-go theorems for state preparation](https://arxiv.org/abs/2602.09495)

The [local replay](verify.py) checks the algebra and computes all heralded output amplitudes of an explicit passive circuit, including bunched logical outputs. It also verifies the occupation argument against independent five-photon Fock propagation on small networks. The mathematical upper bounds follow from the proofs above.
