# A stability test without truncating the sidebands

Use the exact pump, constants and signs of [the nonlinear proof](proof.md). We distinguish two statements. The first detects the precise local linear instability in the target frequency band. The second excludes an instability with a visible, vertically varying, very long horizontal wave away from all the predicted windows. It does not exclude growth elsewhere in Fourier space.

## 1. Linear instability in the selected ladder

A perturbation of the pump of the form
$$
       e^{\lambda t+i(q\cdot x+Ft)}
            \sum_{n\in\mathbb Z} V_n e^{in(K\cdot x+\rho Ft)}
$$
is an invariant ladder in the complexified linearized equations. The ladder includes all three polarizations. The physical perturbation can be obtained by taking a real part. The only two resonant components at bounded $\lambda$ are the positive wave at $q$ and the conjugate wave at $-s=q-K$. Call their amplitudes $Q,Z$. All other components can be eliminated by (13) with $l=1$ and with $\lambda$ in any fixed complex disk in place of $i\sigma$. Indeed the unperturbed complex denominators on this complement are uniformly large, so adding a bounded complex number preserves the inverse estimate for large $F$. Advection by the pump couples neighboring $n$ only. The analytic inverse on the complement follows by a Neumann series. One can equally work in the square-summable ladder because the pump coupling is bounded there, uniformly for bounded $m$.

The resulting matrix converges uniformly with first derivatives on compact sets to
$$
        \begin{pmatrix}
          \lambda+\gamma & i c J/\gamma \\
          -i d c J/\gamma &\lambda+\gamma-iBu
        \end{pmatrix}.
$$
The limiting characteristic roots are
$$
            -\gamma+iD\ \pm\ \sqrt{CJ^2/\gamma^2-D^2}.                \tag{15}
$$
Analytic zero counting on small circles gives convergence, including the sum of multiplicities at a double root. There are exactly two roots in any sufficiently large fixed disk containing both with a uniform margin, uniformly on $[-U,U]$. Here the determinant has no poles on the disk since we eliminated only the complement. In particular one root has positive real part on compact subsets between the limiting edges. On exterior compact subsets neither does. At an edge the neutral root is simple with nonzero derivative of its real part in $u$. For large $F$ its neutral point is **exactly** the corresponding edge in the nonlinear proof. At $\lambda=i\sigma$ the ladder is the $l=1$ linearization of the two-phase equations at the pump. The $l=0$ pump correction vanishes to first order by parity. Eliminating the conjugate daughter and normalizing the $Q$ coefficient to one gives precisely the divided residual of Section 5 there at $y=0$. The simple-root property and continuity fix the unstable side. This is a claim about the selected ladder and bounded shifted frequencies. Other instabilities have not been ruled out by this calculation.

## 2. A necessary height condition for a visible growing long wave

Consider any compact height interval $0<H_1\le H\le H_2<\infty$. Let $F\to\infty$, $\nu$ satisfy the same rate as in (1), and let the target horizontal vector $p$ satisfy $|p|=o(1/F)$. This narrower scale is available, for instance, when $L/F\to\infty$. Consider linearized ladder eigenmodes with physical vectors $k_n=(p+n e_1,m)$, $m=2\pi j/H$, $j\ne0$. Use the phase $n\rho F t$ only and denote their exponent by $\lambda_0$ (no restriction on imaginary part). Suppose $\operatorname{Re}\lambda_0\ge0$ and a fixed positive fraction of their squared norm is in $n=0$.

Then $|j|$ stays bounded, and necessarily
$$
          \left|F\big(|2\pi j/H|-m_*\big)\right|\le u_*+o(1).         \tag{16}
$$
Thus away from the union of narrow height intervals, no growing eigenmode of this kind can have such a projection. The argument does not bound a transient nonmodal gain or impose a decay statement on a nonlinear turbulent state.

Normalize the ladder to unit norm. Its energy estimate gives $\nu m^2\le C$ since the pump advection is skew and the pump gradients are bounded. The operator coupling adjacent $n$ has norm at most $C(1+|m|)$: the velocity of the pump is vertical, so differentiating a perturbation in that term costs $|m|$, not $|n|$. For large $|m|$ the unperturbed imaginary frequencies divided by $F$ are $\tau w(k_n)-n\rho$. The three at $n=0$ tend to $0,\pm1$ and remain separated. All the others stay a fixed distance from this set as $|m|\to\infty$: for $|n|\ge2$ their absolute values are at least $\rho$, and at $|n|=1$ the wave frequency tends to one. Projection onto a visible $n=0$ component puts $\operatorname{Im}\lambda_0$ within $C(1+|m|)$ of one such frequency times $F$. The constant depends on the visibility threshold. The other components then have joint norm at most $C(1+|m|)/F$ by the diagonal equation. There is no diagonal pump coupling. The original component's real-part equation implies $\gamma\le C(1+|m|)^2/F=o(1)$, impossible under the viscosity assumption. This proves boundedness of $|m|$ and $|j|$.

Now $|m|$ is bounded above and separated from zero. At $n=0$ the slow frequency zero has a uniform gap to all $|n|\ge1$, because $w(k_{\pm1})$ stays strictly below $\rho$. The same projection argument excludes a visible slow component. A visible positive or negative wave requires another frequency at bounded **unscaled** distance, since a diverging distance makes the other components vanish and cannot offset the fixed drag. The only candidate is $n=-1$ with negative sign for the positive wave, or the conjugate pairing for the negative wave. This forces $w(1,0,|m|)=\rho-1+O(1/F)$ by $F|p|=o(1)$. Hence $|m|=m_*+O(1/F)$. Near that point the resonant two by two reduction gives (15) up to $o(1)$, possibly conjugated. For negative vertical wavenumber the two coupling magnitudes are unchanged. For example at a vertical target reflection of the vertical coordinate, reversal of the vertical velocity and buoyancy, and a pump half-period translation map one linearization to the other. In the limit $p\to0$ the eigenprojections vary continuously. Nonnegative growth therefore requires (16).

Taking $p=(0,1/L)$, $L/F\to\infty$, the branch in Section 1 realizes growing perturbations with nonvanishing target fraction on all interior compact subsets. In that sense (16) is sharp at the displayed resolution. There is no fixed-aspect or fixed-Rossby limit in this assertion.

## 3. A sharp test using the actual horizontal lattice

There is a broader linear statement, useful for understanding [the turn of the receiving wave](heights.md). Fix **any** $\rho>2+\sqrt3$ and $J>\gamma^2/\sqrt C$. Keep $H$ in a compact positive interval, allow $|p|=o(1)$ at **any** rate, and assume the same bounds on viscosity. For $m=2\pi j/H\ne0$ set
$$
  \Delta_\pm(p,m)=F\{w(p,m)+w(e_1\pm p,m)-\rho\},\qquad
  \Lambda=2\sqrt{CJ^2/\gamma^2-\gamma^2}.
$$
A growing or neutral eigenmode with a visible target in this ladder requires
$$
                  \min_\pm|\Delta_\pm|\le\Lambda+o(1).             \tag{19L}
$$
Conversely, a strict interior margin $\min_\pm|\Delta_\pm|\le\Lambda-\epsilon$ for fixed $\epsilon>0$ is sufficient for a growing ladder eigenmode with a visible target. This is a leading-order critical condition for the specified **linear** mechanism. In particular, at fixed finite height independent of $F$, a receiving horizontal wavenumber tending to zero is possible in this sense only at $H=2\pi|j|/m_*$. At those heights a choice $p=(0,1/L)$, $L\ge F$, realizes this linear instability.

To prove necessity, the large-$m$ exclusion and projection argument of Section 2 only need $p=o(1)$ until taking the unscaled frequency difference. They force $|m|\to m_*$ and a bounded value of one of the two detunings above. For the positive target use the exact shift $iFw(p,m)$ and the neighbor $q-K$. Every other unperturbed shifted frequency stays at distance at least $cF$ from zero. Indeed $|n|\ge2$ gives a gap because $w\le\rho$ and $w(q)\to1$, while $n=0,\pm1$ are checked separately as in Section 2. No algebraic assumption on the ratio or transverse rate is involved. The neighbor coupling is bounded, so the square-summable complement is eliminated with norm $O(1/F)$ for any bounded shifted spectral parameter. The two limiting off-diagonal couplings are those of Section 1 after harmless phase choices. The diagonal entries are $\lambda+\gamma$ and $\lambda+\gamma+i\Delta_-$ up to vanishing error. The positive-target growth prediction at bounded detuning is therefore
$$
           -\gamma+\operatorname{Re}\sqrt{CJ^2/\gamma^2-\Delta_-^2/4}+o(1).
$$
The negative target uses conjugation and the other sign. This proves necessity by subsequences, and sufficiency by persistence of the simple root with strictly positive real part. Both resonant components remain visible since neither coupling vanishes. The proof also covers the mechanical drive (17). As $H$ increases without bound, the compact-height necessity argument cannot simply be reused for $m\to0$. The construction of the tall-box branch uses existence only.
