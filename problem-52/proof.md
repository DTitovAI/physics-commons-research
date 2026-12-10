# Strict atomic energy convexity at two electrons and at high-charge shell closures

Denis Titov · Independent researcher · 9 December 2026

Write $E_N(Z)$ for the infimum of the nonrelativistic Coulomb Hamiltonian with a single fixed point nucleus of charge $Z$, $N$ spin-half electrons, kinetic energy $-\Delta/2$ per electron, and the usual positive pair repulsion. Use Hartree atomic units. Put $\Delta_N=E_{N-1}+E_{N+1}-2E_N$. The inequalities below concern the exact interacting energies.

**Theorem 1.** At $N=2$, $\Delta_2(Z)>0$ for every integer $Z\ge1$. For $Z=1$ a certified lower bound is $7711/631072$ hartree. For $Z\ge2$, set $t=Z-2$. Then
$$
\Delta_2(Z)\ \ge\
\frac{185}{128}-\sqrt{2}
+\left(\frac74-\frac{3}{2\sqrt2}\right)t+\frac38t^2. \tag{1}
$$
The constant term is greater than $0.03109$ hartree. Thus removing the more tightly bound electron takes strictly more energy than the adjacent removal in the comparison of the one-, two- and three-electron energies.

**Prior result.** Briet, Duclos and Hogreve proved the strict ordering $E_1-E_2>E_2-E_3$ for the three-electron isoelectronic series at integer $Z\ge2$. At $Z=1$, nonbinding of a third electron gives $E_3=E_2$, and binding of the negative hydrogen ion gives $E_2<E_1$. Hence $\Delta_2=E_1-E_2>0$ also there. These earlier results already give the strict sign for every positive integer charge. Theorem 1 supplies an alternative derivation and explicit quantitative margins. [Briet, Duclos and Hogreve, 1987](https://doi.org/10.1007/BF00955202) · [Lieb, 1984](https://doi.org/10.1103/PhysRevA.29.3018) · [Chandrasekhar, 1944](https://ui.adsabs.harvard.edu/abs/1944ApJ...100..176C/abstract)

### Charge comparison including dissociation thresholds

For a normalized antisymmetric trial vector denote the kinetic, nuclear-attraction magnitude at unit charge, and pair-repulsion expectations by $T,V,W$. Dilation through scale $s>0$ gives $s^2T-s(ZV-W)$. Taking the infimum over all dilations and trial vectors gives
$$
\sqrt{-E_N(Z)}=\sup_\psi (ZV-W)_+/(2\sqrt{T}).
$$
With $W=0$, filling the spin-degenerate hydrogenic orbitals gives independent-particle ground energy $-\sigma_N Z^2$. Consequently $V/(2\sqrt T)\le\sqrt{\sigma_N}$ for every admissible vector. The positive-part inequality now gives, for $b\ge a$,
$$
\sqrt{-E_N(b)}\le \sqrt{-E_N(a)}+(b-a)\sqrt{\sigma_N}.
\tag{2}
$$
The variational infimum includes minimizing sequences at the continuum threshold. Hofacker's charge interpolation and recursion already supply this bound. We use its two least expensive anchors and the exact values $\sigma_2=1$ and $\sigma_3=9/8$. [Hofacker, Theorem 2.1](https://arxiv.org/html/2610.34480v1)

Lieb's strict ionization bound allows binding only for $N<2Z+1$. Together with the single-atom bottom-of-essential-spectrum formula $E_{N-1}(Z)$ and the variational monotonicity $E_N\le E_{N-1}$, it gives $E_2(1/2)=E_1(1/2)=-1/8$ and $E_3(1)=E_2(1)$. Apply (2) first to two electrons between $1/2$ and $1$, then to three between $1$ and $Z$. For $Z\ge1$ this gives
$$
\sqrt{-E_3(Z)}\le\frac12+\frac{3Z-2}{2\sqrt2}.
$$
[Lieb, Phys. Rev. A 29 (1984)](https://doi.org/10.1103/PhysRevA.29.3018)

### The two-electron trial state

Take two opposite spins in the normalized orbital $\phi_a(r)=(a^3/\pi)^{1/2}e^{-ar}$. Its energy is $a^2-2Za+5a/8$. The choice $a=Z-5/16$ gives $E_2(Z)\le-(Z-5/16)^2$. Combining this with $E_1=-Z^2/2$ and the three-electron lower bound yields (1) by expansion. Both its constant and linear coefficient are positive. For the constant, $185^2-2\cdot128^2=1457>0$.

At $Z=1$, $\Delta_2=E_1-E_2$. Use the normalized spatial singlet factor proportional to $\phi_a(1)\phi_b(2)+\phi_b(1)\phi_a(2)$ with $a=1,b=1/4$ and the antisymmetric spin factor. This is the classical Chandrasekhar trial family. In terms of the overlap $S$ and the direct and exchange Coulomb integrals,
$$
 S^2=\frac{64(ab)^3}{(a+b)^6},\qquad
 J=\frac{ab(a^2+3ab+b^2)}{(a+b)^3},\qquad K=S^2\,\frac{5(a+b)}{16}.
$$
For example, the potential of the spherical density $|\phi_b|^2$ at $r$ is $r^{-1}[1-(1+br)e^{-2br}]$, which gives $J$ by integration. The product $\phi_a\phi_b$ is $S|\phi_{(a+b)/2}|^2$, giving $K$. The one-electron off-diagonal element equals $S[ab-Z(a+b)]/2$ by integrating the gradients. With $h(a)=a^2/2-Za$, the trial energy is
$$
\frac{h(a)+h(b)+S^2[ab-Z(a+b)]+J+K}{1+S^2}=-\frac{323247}{631072}.
$$
Subtracting from $-1/2$ proves the stated hydride bound. [Chandrasekhar's variational family](https://ui.adsabs.harvard.edu/abs/1944ApJ...100..176C/abstract)

### A sufficient condition at all shell closures

**Theorem 2.** Let $N_k=2\sum_{s=1}^k s^2$, $D_k=k(k+1)(k^2+k+1)/3$, and $\delta_k=(1/k^2-1/(k+1)^2)/2$. For $Z>D_k/(2k)$,
$$
\Delta_{N_k}(Z)\ \ge\ \delta_k Z^2-2D_k Z+D_k^2/(2k). \tag{3}
$$
In particular it is strictly positive for $Z\ge 2D_k/\delta_k$. The quadratic also proves strict positivity at any charge in this domain where its right-hand side is positive.

For fixed $k$, the usual dilation of the atomic Hamiltonian gives a free shell gap $\delta_k Z^2$ and a repulsion expectation of order $Z$ on a fixed filled-shell trial. This already implies positive curvature for sufficiently large $Z$. The contribution of (3) is its explicit charge condition and margin as functions of $k$.

Indeed, use the determinant of all orbitals through principal shell $k$ with trial charge $a>0$. Its kinetic and attraction energies are $ka^2$ and $-2kZa$. Dropping the nonnegative exchange term bounds the pair repulsion above by half the Coulomb self-interaction of its one-particle density. Each fully occupied shell has a spherical density with mass $2s^2$ and normalized mean inverse radius $a/s^2$. By Newton's theorem the angularly averaged interaction of two unit radial shells is $1/\max(r,r')$. Its expectation is at most $a/\max(s,t)^2$ for two normalized shell densities. Therefore the direct upper bound is
$$
\frac{a}{2}\sum_{s,t\le k}\frac{(2s^2)(2t^2)}{\max(s,t)^2}
=2a\sum_{s,t\le k}\min(s,t)^2=aD_k .
$$
Optimizing over $a$ yields $E_{N_k}(Z)\le-k(Z-D_k/(2k))^2$. For both neighbours, discard the positive repulsion to bound their energies from below. With a completely filled shell the free $N_k-1$ energy exceeds the free $N_k$ energy by $Z^2/(2k^2)$, and the free $N_k+1$ energy adds $-Z^2/[2(k+1)^2]$. Their sum is $-2kZ^2+\delta_k Z^2$, proving (3). For example, (3) is positive at $k=2,N_k=10,Z=402$.

### Scope and sources

For ten electrons, a sharper finite-charge illustration follows directly from Tables 14 and 16 of Friesecke and Goddard. They give the expectation of the repulsion in the normalized filled $1s^2 2s^2 2p^6$ determinant at charge one as $c=2455271/279936$. At orbital charge $s$, dilation gives trial energy $2s^2-4Zs+cs$. This is an exact variational expectation at finite $Z$. Dropping the repulsion for the adjacent sectors gives $E_9+E_{11}\ge(-4+5/72)Z^2$. Setting $s=Z$ gives $\Delta_{10}\ge5Z^2/72-2cZ$, positive for every integer $Z\ge253$. Optimizing at $s=Z-c/4>0$ gives the stronger bound $5Z^2/72-2cZ+c^2/4$, positive for every integer $Z\ge252$. The optimized margin at $Z=402$ exceeds 4189.98 hartree, whereas the estimate (3) for this shell gives $31/2$ there. At $Z=252$ the optimized margin exceeds 8.73 hartree. These comparisons credit the published determinant and coefficient. [Friesecke and Goddard, Tables 14 and 16](https://arxiv.org/pdf/0807.0628) · [Rational check](review_check.py)

This is a partial answer to Simon's atomic-energy question. It supplies an explicit inequality for the exact energies, with elementary constants. Monotonicity of a lower envelope of the energies alone would not imply (1). High-charge closed-shell convexity at each fixed shell is already suggested by the free hydrogenic gap and standard scaling. For each shell index $k\ge1$, (3) holds at every $Z>D_k/(2k)$. It guarantees $\Delta_{N_k}(Z)>0$ for $Z\ge 2D_k/\delta_k$. This sufficient charge depends on the shell index. At that threshold and above, $Z(\delta_k Z-2D_k)\ge0$ and the remaining term $D_k^2/(2k)$ is positive. Neither the two-electron case nor that range settles arbitrary electron number and charge. This is an independent follow-up for mathematical review. It uses established charge bounds, a classical trial state and the public OpenPhysics question. We do not claim priority for two-electron binding, a sharp atomic energy, or a blind benchmark score. Later accounts of helium and lithium binding were consulted for overlap after the task's November 6 source cutoff and are not used in either proof. [Simon, Problem 10A](https://math.caltech.edu/SimonPapers/R27.pdf) · [Di Marino, Lewin and Nenna](https://arxiv.org/abs/2409.08632) · [OpenPhysics-Bench Problem 52](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-atomic-convexity)
