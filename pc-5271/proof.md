# Recovering a Chern number from signed, optically pumped signals alone

Denis Titov · Physics Commons PC-5271

## 1. Claim and measurement class

Fix an oriented two-dimensional crystal with translations and no other required symmetry (class A). Use a finite number $d$ of orbitals per cell, independent electrons, a filled rank-$r$ occupied projector $P(k)$ at zero temperature and a $C^2$ Bloch Hamiltonian $H(k)$. The occupied and empty groups are separated at every momentum by a positive direct gap. There can be arbitrary degeneracies within either group. Use dimensionless reciprocal coordinates and $\hbar=1$. Write $\langle\cdot\rangle_k$ for normalized integration on a $2\pi$ by $2\pi$ cell. The integer and sign convention are

$$
C=\frac{2\pi}{i}\left\langle {\rm tr}\,P[\partial_xP,\partial_yP]\right\rangle_k.
\tag{1}
$$

The light coupling is the uniform Peierls coupling $H(k+A(t))$ with current vertices $v_j=\partial_j H$. Charge, orientation and cell factors in the measured current are calibrated in these units. We first take periodic matrices, then allow known orbital positions in Section 6. This specifies the optical model as well as the symmetry class. In particular, independent unknown intracell dipole matrices, environmental decoherence and changes of the initial occupations are outside the claim.

**Theorem.** In this class a finite sequence of nonlinear pump–probe contrasts recovers $C$ by rounding with a certified spectral approximation. It uses no unpumped response as an input. For each probe delay, at most $2(d^2-1)$ different pump lengths are needed, where length counts the number of independent pump slots. A contrast at length $m$ is a signed sum of $3^m$ ensemble means. In the ideal protocol each mean averages over a continuous distribution of shifts. Each individual experiment can fit in any prescribed positive coherent time window. The precision and number of repetitions need not be practical. Section 5 gives an alternative with an explicit error bound for imperfect data, potentially using many more slots.

For a single fixed design one may specify common bounds $0<g\le\Delta_{ab}(k)\le W$ on occupied-to-empty energy differences, with $W$ also bounding the entire pointwise spectral diameter, and $\|v_j\|\le V$. Every gapped finite-band model in the stated class has such bounds. A compact smooth gapped deformation admits common bounds. The shifts, times and postprocessing for a given set of bounds are identical across the two sectors. Section 5 explains the pointwise limit without knowledge of the gap or velocity bound.

## 2. Optical data

For a prepared one-particle density $X(k)$ read the real antisymmetric retarded kernel, at a positive delay $t$ from a weak probe,

$$
L_t(X)=\left\langle \frac{1}{2i}{\rm tr}\,X(k)
\left([v_x(t),v_y]-[v_y(t),v_x]\right)\right\rangle_k,
\qquad v_j(t)=e^{itH(k)}v_j e^{-itH(k)} .
\tag{2}
$$

Indeed a small vector-potential impulse of area $\epsilon$ in direction $j$ gives the density change $-i\epsilon[v_j,X]$ to first order. Read the transverse current after the probe is over, divide the probe-odd part by its strength and antisymmetrize over the two directions. The instantaneous mixed second derivative of $H$ cancels in this antisymmetrization. The value at delay zero denotes the right limit. Both probe and pump can be defined by short vector-potential rectangles that return to zero, so the associated electric field has zero time integral. For the probe take the linear derivative first, then the narrow-pulse limit at fixed integrated vector potential per unit probe strength.

Before the probe, use $m$ consecutive pump slots. Each slot selects an independent uniform vector-potential shift $q$ in the centered Brillouin cell, holds it for one of $h,2h,3h$ and returns to zero. Switching is sudden in the model. Use the same canonical momentum $k$ throughout a run. Independence refers to the choices of shifts between slots, with the same field applied to all electrons. Choose $0<hW<\pi/6$. For a shift held for $s$, the action is conjugation by $\exp(-isH(k+q))$. Its average over $q$ is a single operator $\Phi_s$ on $d$ by $d$ matrices, independent of $k$ by periodicity. Process the three duration choices with weights $(-1,2,-1)/(hW)^2$ **in every slot**. Thus, writing

$$
Z=\frac{-\Phi_h+2\Phi_{2h}-\Phi_{3h}}{(hW)^2},
\qquad y_m(t)=L_t(Z^m P),\quad m\ge1,
\tag{3}
$$

the $y_m$ are exactly the signed experimental means. All physical evolutions use positive durations. One can sum data after the runs, without implementing a nonpositive channel. The signed weight kills any response independent of slot duration, including the entire unpumped kernel because $P$ is stationary. The shift distribution is even. Scaling all pump shifts by a common amplitude, the averaged response is even and the contrast vanishes at zero amplitude. In particular it contains no linear background in the applied fields. The weak probe reads a pump-dependent nonlinear signal. This is an all-orders finite-field observable, not a proposed universal coefficient of one harmonic.

## 3. Why no optically visible mode is lost

Equip the matrix space with the Hilbert–Schmidt inner product. Put $A_p={\rm ad}_{H(p)}$, acting by commutator. This is self-adjoint with spectrum in $[-W,W]$. Equation (3) averages the spectral multiplier

$$
z(\omega)=\frac{4\sin^2(h\omega/2)}{(hW)^2} e^{-2ih\omega}.
$$

Its real part is strictly positive for $\omega\ne0$ in the band. Consequently

$$
\ker Z=\ker Z^*=\mathcal K
=\{X:[H(p),X]=0\ \text{for every }p\}.
\tag{4}
$$

Indeed a zero real quadratic form forces vanishing of the commutator almost everywhere and continuity removes the exception. Conversely every matrix commuting with all the Hamiltonians is annihilated in both orientations. Thus $\mathcal K^\perp$ reduces $Z$, and $Z$ restricted to it is invertible. No diagonalizability of that restriction is required. Since $I\in\mathcal K$, the dimension of the restriction is at most $D=d^2-1$. Every element of $\mathcal K$ commutes with both velocities by differentiation, so $L_t$ vanishes on *any* matrix field taking values there. In particular the component of $P(k)$ projected onto $\mathcal K$ is invisible even if its coefficients depend on $k$.

At each delay solve the linear system in $D$ unknowns

$$
y_i=\sum_{j=1}^D b_j y_{i+j},\qquad i=1,\ldots,D .
\qquad \widehat y_0=\sum_{j=1}^D b_j y_j . \tag{5}
$$

A solution exists because Cayley–Hamilton on the invertible restriction expresses its identity as a combination of powers 1 through $D$. For *any* solution, the sequence of residuals $y_i-\sum b_j y_{i+j}$, with the true $y_0=L_t(P)$ included, obeys the characteristic recurrence of that restriction from $i=0$. Its constant coefficient is nonzero. The $D$ vanishing residuals therefore imply the zeroth residual vanishes. With zero-dimensional restriction all signals vanish and the assertion is immediate. This proves $\widehat y_0=L_t(P)$. The finite dimension used here is that of a **common** linear map on matrices independent of $k$. The occupied states themselves need not admit a global eigenvector frame.

## 4. From the recovered delays to the integer

At fixed momentum diagonalize $H$. With $a$ occupied and $b$ empty, let $\omega_{ba}=E_b-E_a$ and $w_{ab}=2\,{\rm Im}((v_x)_{ab}(v_y)_{ba})$. Pairing the two orders of occupied-occupied terms in (2) removes them. Differentiating $[H,P]=0$ gives $(\partial_jP)_{ab}=-(v_j)_{ab}/\omega_{ba}$ across the gap. Consequently

$$
L_t(P)=\left\langle \sum_{a,b} w_{ab}\cos(\omega_{ba}t)\right\rangle_k,
\qquad C=2\pi\left\langle \sum_{a,b} w_{ab}/\omega_{ba}^2\right\rangle_k .
\tag{6}
$$

Cauchy–Schwarz gives $\sum |w_{ab}|\le2rV^2$. Thus a filter $\sum_{j=0}^n c_j\cos(jb\omega)$ approximating $\omega^{-2}$ to uniform error $\epsilon$ on $[g,W]$ yields an error at most $4\pi r V^2\epsilon$ in $2\pi\sum c_j\widehat y_0(jb)$. Choose this below $1/2$ and round. Equation (6) is used *after* reconstruction. Pumped states can have coherences and need not give even kernels.

Two explicit filters are useful.

* **Short window.** Choose $b>0$ with $Wb\le1$. Write $x=2(1-\cos(b\omega))/b^2$, $\eta=(1-W^2 b^2/24)^2$. Then $\eta\omega^2\le x\le\omega^2$, with $\omega^2-x\le b^2\omega^4/12$. Use the degree-$n$ cosine polynomial $W^{-2}\sum_{j=0}^n(1-x/W^2)^j$. The error is at most
$$
\frac{b^2}{12\eta}+\frac{(1-\eta g^2/W^2)^{n+1}}{\eta g^2}.
$$
For instance take $b=\min(1/W,T/(2n))$ and $6Dh<T/2$ so the whole ideal run fits within $T$. Small additional slack allows the right-limit sample. This filter can have extremely large coefficients.
* **Longer window used in the numerical examples.** On $[0,W]$ continue $1/\omega^2$ below $g$ by $2/g^2-\omega^2/g^4$, and extend evenly and $2W$-periodically. Use the degree-$n$ trigonometric interpolant from $2n+1$ equally spaced frequencies, with $b=\pi/W$. Integration by parts twice bounds the absolute cosine coefficient of order $j>0$ by $8W/(\pi^2 g^3 j^2)$, since $|f'(W)|+\int_0^W|f''|=4/g^3$ and $f'(0)=0$. Aliasing increases the tail bound by at most a factor of two, giving $\epsilon\le16W/(\pi^2 g^3 n)$. The numerical tests compare with direct band integrals separately from this conservative guarantee.

## 5. An alternative to inverting a poorly conditioned recurrence

The rank test in (5) can be very sensitive to noise. Here is a uniform construction for bounded families. Suppose $\|\partial_j^2 H\|\le B$ in addition to the earlier bounds. Put $Q=I-Z$ on matrix space, $\mathcal D=\langle A_p^2\rangle_p$, and

$$
c=(2\cos(2hW)-1)(1-(hW)^2/24)^2>0,\qquad
S_M=M^{-1}\sum_{\ell=0}^{M-1}Q^\ell .
$$

Since $|z(\omega)|\le1$, Jensen's inequality yields
$\|Z X\|_2^2\le\langle (X,|z|(A_p) X)\rangle_p$, where the subscript 2 denotes Hilbert–Schmidt norm. Also $\operatorname{Re}z\ge\cos(2hW)|z|$. Expansion of the squared norm gives

$$
\|QX\|_2^2\le\|X\|_2^2-c(X,\mathcal D X)/W^2,\qquad
(S_M X,\mathcal D S_M X)\le W^2\|X\|_2^2/(cM). \tag{7}
$$

The second inequality follows by telescoping and convexity. Use the polynomial $I-S_M=\sum_{m=1}^{M-1} a_m Z^m$ (zero constant term). This estimates $L_t(P)$ by $\sum a_m y_m(t)$ with a uniform bound. For a fixed unit Hilbert–Schmidt matrix $E$ put $Y=S_M E$. Periodic integration by parts gives

$$
\left\langle \|[v_j,Y]\|_2^2\right\rangle_k
=-\operatorname{Re}\left\langle ([H,Y],[\partial_j^2H,Y])\right\rangle_k
\le \frac{2 B W}{\sqrt{cM}} .
$$

Here $\|Y\|_2\le1$ by (7). Expand $P(k)$ in a fixed orthonormal basis of $d^2$ matrices. The squared coefficients sum to $r$ at each $k$. Applying Cauchy–Schwarz before integration bounds the mean squared commutator for $S_M P(k)$ by $2rd^2 B W/\sqrt{cM}$. Move the commutator in (2) onto the unevolved velocity by trace cyclicity. Since $\|v_j(t)\|_2\le\sqrt d\,V$,

$$
|L_t(S_M P)|\le V\sqrt{2rd^3BW}\,(c M)^{-1/4}=:\delta_M .
\tag{8}
$$

For errors at most $\sigma$ in each raw duration-specific ensemble kernel, the error in the final integer before rounding is bounded by

$$
4\pi r V^2\epsilon+
2\pi\sum_j |c_j|\left(\delta_M+\sigma\sum_{m=1}^{M-1}|a_m|
\left(\frac{4}{(hW)^2}\right)^m\right). \tag{9}
$$

First fix the filter, then take $M$ sufficiently large with $hW\le1/4$ and $3Mh<T/2$, then take $\sigma$ sufficiently small. These choices allow a strict error below $1/2$. This is a finite-precision existence bound. The required precision may be extreme.

For clarity, the shift integrals in (9) can themselves be replaced by finite uniform midpoint grids. With $N$ bins per direction each held Hamiltonian changes by at most $2\pi V/N$ in norm. A telescoping Duhamel estimate on a run of total pump duration at most $T$ bounds the propagator error by $2\pi VT/N$. The change in the density in trace norm is at most $4\pi r VT/N$ and the kernel error at most $8\pi r V^3 T/N$. Narrowing the switch intervals also converges, since the Hamiltonian modulo an irrelevant scalar is bounded and the sequence is finite. All delays may be shifted by a small common positive time if a strict post-probe readout is required. The kernel change per run is at most $2r W V^2$ times this shift, by the commutator bound after subtracting a spectral midpoint. Such errors can be included in $\sigma$.

Even without supplied $g,V,B$, the exact-ensemble reconstruction has a pointwise interpretation. With a fixed diameter bound $W$, take the short-window filter as $n\to\infty$. Every fixed model has some positive $g$ and finite $V$, so rounding eventually stabilizes. One can even take declared upper scales $W_n$ increasing as $n^{1/4}$, in fixed units, with $h$ chosen for that scale. The filter converges for each model once $W_n$ dominates its diameter. Without prior bounds this limit gives no uniform finite stopping criterion.

## 6. Orbital positions

For Peierls coupling with known intracell positions one can use the physical Bloch convention $H(k+2\pi n)=D_n H(k)D_n^*$, where the $D_n$ are fixed commuting diagonal unitaries from the positions. The constant gluing defines a flat orbital bundle. Equation (1) uses its flat connection and computes the usual first Chern number. Equivalently trivialize by the position-dependent diagonal phases. The two induced determinant connections on the occupied bundle differ by a global one-form, so their integrated curvatures agree.

Use $q=u+2\pi n$ with uniform centered cell variable $u$ and an independent finite symmetric distribution of $n\in\mathbb Z^2$ as follows. In the matrix units, reciprocal translation conjugates the superoperator $\exp(-is A_p)$ by $\mathrm{Ad}_{D_n}$. Every entry thus transforms by one of finitely many characters of $\mathbb Z^2$. For each nontrivial character $\chi$, choose $n_\chi$ with $\operatorname{Re}\chi(n_\chi)<0$. Such a power exists for any nonidentity phase, by the finite cyclic or dense-circle alternative. Put mass $-a/(1-a)$ at zero, with $a=\operatorname{Re}\chi(n_\chi)$, and split the remaining mass equally between $\pm n_\chi$. Convolve the resulting finitely many laws. Every nontrivial entry character now has zero mean and zero translation has positive mass $p_0$. This recipe uses positions alone.

The integer average makes the remaining entries periodic before integration over $u$, so the map in (3) is again independent of $k$. The same argument applies to $\mathcal D$ and the quadratic forms used in (7). For the kernel argument, $p_0>0$ puts a neighborhood of $p=k$ in the support for every $k$. A common zero commutes with all $H(k)$ and all velocities, which proves (4). Integration by parts for (8) can be performed on the averaged scalar inner product, whose boundary terms cancel by periodicity after the character average. The unshifted nonnegative gradient integral is bounded by $1/p_0$ times the averaged one. Thus (8) holds with an extra factor $p_0^{-1/2}$. The extra translations may require large fields. The periodic convention with coincident orbitals needs no integer mixing.

## 7. Interpretation

The invariant is constant along gapped smooth deformations because (1) is continuous and integer-valued. Identical optical protocols at fixed bounds thus distinguish $C=0$ from $C\ne0$ even if individual harmonic selection rules coincide. The class here admits arbitrary finite-band mixing and includes degenerate and reducible models. The experimental input is a collection of nonlinear contrasts. The intermediate quantity reconstructed from them is the familiar equilibrium commutator. A direct equilibrium Hall or dichroism experiment would typically be simpler.

[Neufeld et al.](https://arxiv.org/abs/2303.17300) tested specific harmonic signatures. [Tran et al.](https://arxiv.org/abs/1704.01990) give an equilibrium integrated circular-dichroism route. [Ünal et al.](https://arxiv.org/abs/1608.04395) analyze a fractional Hall change in a Dirac-cone quench. [Sufyan and Neufeld](https://arxiv.org/abs/2604.21121) study a helicity-resolved two-pulse signal. The proposed step here is (3)–(5), with the alternative (7)–(9), for an ideal coherent multipulse observable. It does not assert that high harmonic emission alone, one fixed harmonic, or one finite-order susceptibility is universal. [Schüler et al.](https://arxiv.org/abs/2101.01143) discuss light coupling in orbital models. Applying this construction to a material requires justifying its optical Hamiltonian.
