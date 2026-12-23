# Four stop frequencies and a yield gap with imperfect ring frequencies

## 1. A finite device specification

This is an existence result in linear temporal coupled-mode theory. Fix a passive add-drop filter with one traveling mode per ring in the signal sector, negligible parasitic reflections, no direct input-to-drop path, frequency-independent rates on the band and real reciprocal inter-ring hoppings. Use units of a reference angular frequency splitting. The Hamiltonian $H$ contains the onsite detunings and the four inter-ring couplings on a connected five-site tree. Both buses touch ring 0 with equal external **amplitude** decay rates $g/2$. Intrinsic amplitude loss is $h$ at every ring. With $e=e_0$, an irrelevant fixed phase removed, the drop amplitude is

$$
 F(\omega)=g e^T[(h-i\omega)I+iH+g ee^T]^{-1}e,\qquad
 g=1/100,\quad h=1/100000 .
$$

Indeed each port couples with amplitude $\sqrt{g}$, and the decay terms sum. Loss and bus coupling are fixed common specifications. Use

$$
 (J_1,J_2)=(1,4/3),\quad (a_1,a_2)=(9/10,6/5),\quad z=h-i\omega .
$$

Require the **entire nominal complex response**

$$
 F_*(\omega)=g\Big/ \left(g+z+\sum_{i=1}^2 \frac{a_i^2z}{z^2+J_i^2}\right).
$$

In particular the nominal carrier power exceeds $0.994$ since the denominator at zero is at most $g+2.62h$. At each of the four frequencies $\pm J_i$ one partial fraction contributes real part $a_i^2/(2h)$, all others have positive real part. Thus each stop power is below $10^{-12}$. A bare ring cannot meet this transfer specification.

**Process and metric.** Add independent $D U_j$ to the five resonances, $D=0.005$, with $U_j$ uniform on $[-1,1]$. Multiply each of the four physical couplings independently by a uniform $x$ on $[0.99,1.01]$, independent also of the resonances. For exponential evanescent coupling with common length $\ell$ this is the same additive gap offset law $-\ell\log x$ at each link. No trimming or frequency tracking. Yield is the probability of power at least $0.90$ at the fixed carrier and power at most $0.0036$ at **each** fixed stop frequency. This is an explicit process model. No independence of fabrication errors on actual wafers is assumed as a fact.

**Result.** The five-ring interface below has yield above $0.506$. Every inequivalent matched resonant tree has yield below $0.463$. A detuned conventional star with the very same transfer has yield below $0.315$. This gives strict, finite-disorder advantages greater than 4.3 and 19.1 percentage points respectively. The comparison includes a conventional dark mode which is itself pinned under hopping errors.

## 2. Interface and conventional controls

Take a chain with couplings $J_1,a_1,a_2,J_2$ from left to right, zero onsite energies and port on the middle ring. To define the topology explicitly, label site $2j$ by $A_j$ and $2j+1$ by $B_j$. Continue the two dimerizations away from the interface. The hoppings from $B_j$ to $(A_j,A_{j+1})$ are $(J_1,a_1)$ for $j<0$ and $(a_2,J_2)$ for $j\ge0$. In this common cell convention the two off-diagonal Bloch functions $J_1+a_1e^{ik}$ and $a_2+J_2e^{ik}$ have windings 0 and 1. The zero-energy interface state has vanishing B amplitudes, with A amplitudes decreasing by a factor $-0.9$ at each step outwards. Retain just five sites, ending at the two outer A sites. The same zero-mode equations hold exactly on them. This uses the spatial SSH interface, with no need for a macroscopic bulk or auxiliary synthetic modes. Winding refers to the continuations. The finite open system and its port losses are evaluated directly.

Eliminating the side rings gives $F_*$ arm by arm. A conventional star realizes it too, via four uncoupled satellites at detunings $\pm J_i$ with respective couplings $a_i/\sqrt2$ to the central port ring. This is partial-fraction synthesis.

Here is an exhaustive comparison for **resonant** trees (all onsite energies nominally zero). A tree allows removal of hopping phases by site phases. Delete the port. Its side Hamiltonian $H_s$ has all four simple eigenvalues $\pm J_i$ since all four poles are visible in the scalar self-energy. Since it is bipartite and invertible it has two sites of each color. Denote the two opposite to the port by B, and the other two by A. Write

$$
 H_s=\begin{pmatrix}0&V\\ V^T&0\end{pmatrix},
 \qquad \Sigma(z)=z c^T(z^2 I+VV^T)^{-1}c
$$

where $c$ couples the root to B. Thus $p=\|c\|=1.5$. The two intensities of the zero mode on outer A sites, normalized to unit intensity at the port, are the componentwise squares $w=(V^{-1}c)^{\circ 2}$. Their sum is $\sum a_i^2/J_i^2=1.62$.

* For port degree two, $V$ has just two nonzeros and is invertible. It is diagonal up to permutation. The residues force the interface above, with weights $(0.81,0.81)$.
* For port degree one take $c=(p,0)^T$. By the spectral weights in $\Sigma$, allowing a row sign, the Gram matrix is
  $G=VV^T=R\,\mathrm{diag}(J_1^2,J_2^2)R^T$, where $R$ has rows $(a_1,a_2)/p$ and $(-a_2,a_1)/p$. Three entries of $V$ are nonzero. Permute its columns to make it triangular. The positive-diagonal lower factor is unique (Cholesky), as is the upper one by reversing both indices. Both give positive links since $G_{12}>0$.
* Lower triangular gives an ordinary path fed at an end. The first weight is $p^2/G_{11}=0.81(625/337)>1.502$. Upper triangular gives a fork with a compact zero mode on two leaves. Its first weight is $1.62$, the second is zero. Both have the same chiral pinning in the isolated hopping problem. The fork needs only local cancellation at a shared neighbor.

No higher port degree is possible. All cases have four distinct physical links. The classification does not purport to cover every detuned network, extra mode, bus geometry or feedback loop.

## 3. Four stop conditions survive every allowed realization

All four closed nominal $H$ have the same spectrum. Indeed the side determinant is $\prod_i(z^2+J_i^2)$ and the closed Schur denominator is $z+\Sigma(z)$. Thus the eigenvalues are zero and both signs of the square roots of the two eigenvalues of
$M=\mathrm{diag}(J_1^2,J_2^2)+aa^T$. The smaller eigenvalue of $M$ is between $1.21$ and $1.44$ by the determinant signs and the larger exceeds $3.2$ by its second diagonal. Hence the distance from every stop frequency to the closed spectrum exceeds $0.1$. At a stop, the lossless closed resolvent has zero port entry by the side determinant.

The squared couplings sum to at most $p^2+J_1^2+J_2^2$. In operator norm the perturbation of $i(H-\omega I)$ before adding buses is bounded, including loss, by

$$
 h+D+0.01\sqrt{2(p^2+J_1^2+J_2^2)}<\epsilon=0.03701.
$$

Here the hopping part uses its Frobenius norm. By the resolvent identity the perturbed port entry $m$ has modulus at most $\epsilon/[0.1(0.1-\epsilon)]$. Its real part is nonnegative by passivity (take the real part of the quadratic form on the inverse image of $e$). Adding buses gives $F=gm/(1+gm)$. Consequently $|F|^2<0.0036$ at all four stops, uniformly. Only the carrier remains random in the pass decision.

## 4. Uniform carrier remainder for the resonant trees

Use primes for hopping changes only, $Z=\mathrm{diag}(h+iD U_j)$ on the four side sites and $b=(c',0)^T$ in block notation. The carrier denominator is

$$
 d=g+h+iD U_0+b^T(iH_s'+Z)^{-1}b,\quad F(0)=g/d,\quad \Re d\ge g.
$$

We have $\|c'\|\le1.515$, $\|Z\|<s=0.00501$, and the least singular value of $V'$ is at least $1-0.01\|V\|_F=1-0.01(5/3)>\beta=0.98$. Expand in $Z$. Every inverse hopping flips colors, every diagonal factor preserves them, so terms of even degree in $Z$ vanish. The first degree term has positive sign from the two inverse factors and the Neumann minus sign. With $w'=((V')^{-1}c')^{\circ 2}$, its sum of weights is less than $2.4$. Bounding the two end inverse factors on $b$ and summing the odd tail gives

$$
 d=g+h(1+\sum w'_j)+iD S+r,\qquad
 S=U_0+\sum w'_j U_{A_j},\qquad
 |r|\le\frac{2.4s^3}{\beta^2(1-(s/\beta)^2)}<0.00004g.
$$

Here $A_j$ runs over the two nonport A sites. A sufficient condition is $|S|\le L=0.645$, since

$$
 (1+3.4h/g+0.00004)^2+(DL/g+0.00004)^2<10/9 .
$$

A necessary condition is $|S|\le0.668$ since $\Re d\ge g$ forces $|\Im d|\le g/3$ on a pass.

## 5. From the shift to a process yield

Condition on the gap factors. In each triangular case the first amplitude is the ratio of the first coupling in $c'$ to the first diagonal entry of $V'$. Thus $w'_1\ge w_1(99/101)^2$. Conditioning additionally on all other frequency errors leaves an interval in $U_{A_1}$, giving

$$
 Y\le\frac{0.668}{w_1(99/101)^2} .
$$

This is below $0.463$ for the path and $0.430$ for the fork.

On the interface each weight is at most $0.81(101/99)^2<0.845$. For a centered interval the probability for a sum of independent centered uniforms can only decrease on increasing any one half-width. Indeed the density of the sum of the others is symmetric decreasing away from zero (convolve centered interval indicators and then use their positive mixtures). Its integral over a translated centered interval decreases with the absolute translation. Average over the remaining uniform variable. Thus for the sufficient test take both weights equal to $0.845$. Their two terms have triangular sum density $(B-|x|)_+/B^2$ with $B=1.69$. Convolution with $U_0$ gives density $\tfrac12[1-((B-1)^2+x^2)/B^2]$ for $|x|\le L<B-1$. Therefore

$$
 Y_{\rm interface}\ \ge L\left(1-\frac{(B-1)^2+L^2/3}{B^2}\right)>0.506 .
$$

Finally in the star, vary only the coupling multiplier $x$ of the $+J_2$ satellite. Its denominator term is $a_2^2 x^2/[2(h+it)]$ with $t=J_2+D U_j$. The imaginary part is strictly decreasing in $x$ with derivative magnitude at least $1.44(0.99)(J_2+D)/[(J_2+D)^2+h^2]>1.06$. The same necessary imaginary interval of width $2g/3$ gives $Y_{\rm star}\le(2g/3)/(0.02\cdot1.06)<0.315$. All conditional bounds survive averaging.

## 6. Interpretation and provenance

The winding construction supplies a pinned mode with split weight on the two sides. Chiral pinning alone cannot account for this comparison, as the conventional fork demonstrates. Independent diagonal errors break chiral symmetry. The finite yield survives because of the spatial distribution of weights and the small higher-order self-energy, with a separate check on rejection. A common frequency offset without hopping error shifts the matched transfers identically and removes the advantage. There is no claim of an invariant-only advantage, protection against all disorders, or an experimental demonstration.

[Commons #3052](https://github.com/OpenRSI-Foundation/physics-commons/issues/3052) already used a short interface and a matched star. Its gap-only comparison and its detuning test motivate this different specification. Here the nominal transfer, four simultaneous rejections, full resonant tree classification, finite detuning inequalities and yield comparison go together. The numbers are for this design and process.

Background on rings and synthetic alternatives includes [Leykam and Yuan](https://arxiv.org/abs/2007.11807) and [Yuan, Dutt and Fan](https://arxiv.org/abs/2105.04069). Related but different aims include [interferometric tolerance in a theta cavity](https://arxiv.org/abs/2607.09915) and [measurement of synthetic frequency lattice topology](https://arxiv.org/abs/2609.21440).
