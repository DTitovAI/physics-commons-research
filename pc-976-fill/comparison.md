# A sharp comparison on one fixed surface

The observable being compared here is (5) of [the two-component paper](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md). It agrees with [the unlabelled rule (U)](proof.md) on a sphere. The [earlier perturbation calculation](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/spinors.md) concerned the different, one-component measurement of [#12352](https://github.com/OpenRSI-Foundation/physics-commons/issues/12352).

## C1. One round sphere

Take $R>0$, $0<k<1$, a round metric of radius $R$, $h=(k/R)g_S$, $K=0$, $Z=0$. A realizing ball is a polar cap of a three-sphere of radius $R/\sqrt{1-k^2}$ up to colatitude $\arccos k$. In the static product with time the density and three pressures in units of $8\pi$ are $3(1-k^2)/R^2$ and $-(1-k^2)/R^2$, so the dominant energy inequalities are strict. A normal boost of constant rapidity $f$ gives $a=A/2=k e^f/R$ and $b=B/2=k e^{-f}/R$.

In units of $1/R$ the operator on the angular block of positive integer frequency $\ell$ is
$$
 \begin{pmatrix}-ke^f&\ell\\ \ell&-ke^{-f}\end{pmatrix},
 \qquad -k\cosh f\ \pm\sqrt{\ell^2+k^2\sinh^2 f}.
$$
The round spin Dirac spectrum is $\pm\ell/R$, each with multiplicity $2\ell$. For example on the unit sphere use $D=\sigma\cdot\mathcal L+I$ in the Cartesian spin frame, with $\mathcal L$ orbital angular momentum. On degree $l$ harmonics $(\sigma\cdot\mathcal L)^2=\mathcal L^2-\sigma\cdot\mathcal L$, so its possible values are $l,-(l+1)$ with multiplicities $2l+2,2l$ by trace zero. Pair the two chiralities using the polar factor of $D^+$. The blocks above have strictly negative determinant. The cut starts at the first positive pair by deforming the reference to $D$ and turning on $k$. The positive pair at $\ell=1$ is also the first singular pair. By $|F\psi|\le\sqrt2|\mathcal A\psi|$ the residual cap is inactive. Hence
$$
 m_5(f)=R\big(\sqrt{1+k^2\sinh^2 f}-k\cosh f\big).                   \tag{C1}
$$

## C2. Comparison class and sharp infimum

Use area averages and write $\Psi=[\psi_1,\psi_2]$, $\psi_i=(u_i,v_i)$. Both smooth columns must satisfy the same one of the two equations
$$
 Tu_i=bv_i\qquad\text{or}\qquad T^*v_i=au_i .
$$
There is no condition on a second propagation equation. Let
$$
 H_{ij}=\langle\psi_i,F\psi_j\rangle_{\rm av},\qquad
 m_{\rm pair}=R^2\sqrt{\det H}/D_0,\qquad
 0<D_0\le\langle|\det\Psi|\rangle_{\rm av}.                          \tag{C2}
$$
The determinant uses the unit spin volume. The class includes the absolute constant determinant when it is nonzero and constant, the modulus of the mean determinant when nonzero, and the mean absolute determinant. All comparisons use the normalization displayed in (C2).

**Theorem C.** For every smooth normal boost of the data in C1, the infimum over this class is attained and equals $R(1-k^2)/2$. In particular, under constant boosts,
$$
 m_5(f)<\inf m_{\rm pair}
 \quad\Longleftrightarrow\quad \cosh f>(3+k^2)/(4k).                \tag{C3}
$$
This separates numerical outputs even if the second propagation equation and the pair are changed with the observer.

**Proof.** The congruence $G_f^\dagger F_f G_f=F$ intertwines the first equations because the output rows are multiplied by nonzero scalars. Both $H$ and the pointwise determinant are preserved on transporting the columns. Work at rest where $a=b=k/R$ and $T=D^+$. Assume the first equation and diagonalize $H$ by a constant unitary change of columns. This preserves the absolute determinant and the first equation. For a general smaller denominator use the upper bound in (C2) before changing columns. With average norms,
$$
 H_{ii}=\frac{k}{R}(\|v_i\|^2-\|u_i\|^2),
 \qquad \|v_i\|\ge k^{-1}\|u_i\|.
$$
Thus $H_{ii}\ge (1-k^2)\|u_i\|^2/(kR)$ and $H_{ii}\ge k(1-k^2)\|v_i\|^2/R$. The determinant condition excludes dependent columns. By Cauchy–Schwarz,
$$
 D_0\le\|u_1\|\|v_2\|+\|u_2\|\|v_1\|
      \le 2R\sqrt{\det H}/(1-k^2).
$$
Interchange the two lines and use $D^-$ for the opposite equation.

For equality, use an orthonormal constant Cartesian pair $\chi_i$ on the Euclidean reference sphere. The projections $\Pi_\pm=(I\pm\Gamma)/2$ give $u_i=\Pi_+\chi_i$, $v_i=k^{-1}\Pi_-\chi_i$ because $D\chi_i=\chi_i/R$. The averaged projections are $I/2$, so $H=(1-k^2)I/(2kR)$ and $|\det\Psi|=1/k$ everywhere. Transporting the pair gives equality at every boost. For the other equation exchange the factors on the two projections.

Finally $x=m_5/R$ is the positive root of $x^2+2k\cosh(f)x+k^2-1=0$. Substitution of $(1-k^2)/2$ into the increasing polynomial gives (C3). At $k=1/2$ and $f=\log4$ the two answers are $(\sqrt{481}-17)R/16$ and a minimum of $3R/8$. At rest the ordering reverses against the minimum, with difference $R(1-k)^2/2$. Thus this test shows inequivalence. It provides no ranking by physical accuracy.

## C3. Robustness and limits of the comparison

For nearby smooth data in the unboosted frame, let $s>0$ be the least singular value of $T$, and let $a_+$, $b_+$, $b_-$ be the maximum of $a$ and the maximum and minimum of $b$, with $a,b>0$. The same argument gives
$$
 H_{ii}\ge c_u\|u_i\|^2,\quad H_{ii}\ge c_v\|v_i\|^2,\qquad
 c_u=s^2/b_+-a_+,\quad c_v=b_--a_+b_+^2/s^2 .
$$
Indeed $H_{ii}=\langle Tu_i,b^{-1}Tu_i\rangle-\langle u_i,au_i\rangle$ and $s\|u_i\|\le b_+\|v_i\|$. When both constants are positive the lower bound becomes $R^2\sqrt{c_uc_v}/2$. For the other chirality exchange $a,b$ and use $T^*$. The constants are sharp together at the round datum. Small smooth changes preserve positivity and the strict separation after applying the chosen fixed boost. This follows from continuity of these singular values by form comparison on the common $H^1$ domain and continuity of the two indexed slots. If a subclass has no pair at perturbed data, the inequality is conditional on existence there.

Even allowing $D_0\le C\langle|\det\Psi|\rangle_{\rm av}$ for any fixed $C>0$ only divides the lower bound by $C$. Formula (C1) tends to zero as $|f|\to\infty$. By [Theorem B](boosts.md) one can also use zero-mean boosts. Unrestricted observer-dependent normalization, altered boundary forms and prescriptions dropping the common first equation are outside this comparison.

## C4. Attribution

[G. Bergqvist, Classical and Quantum Gravity 9 (1992), 1917](https://iopscience.iop.org/article/10.1088/0264-9381/9/8/012) already reports many positive prescriptions with flat and total-momentum tests and spherical calibration. These properties alone cannot establish originality. [Reall, §3.1 after (37), and (38)–(41)](https://arxiv.org/pdf/2410.11956#page=14) explicitly discusses varying the second equation, credits Bergqvist and describes the determinant for the standard pair. This motivates the class above. We use our specified Pauli and area normalization. The accessible Bergqvist abstract does not classify every possible first equation and normalization. We have no full-text verification of that classification. We claim a theorem for the defined class and make no priority claim against the entire 1992 family. In particular (C1) gives the Brown–York round rest value and generally loses the spherical Misner–Sharp calibration $R(1-k^2)/2$. That trade-off matters when selecting a physical observable.
