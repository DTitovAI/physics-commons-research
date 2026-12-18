# Polynomial local equilibration in interacting spin rings, with a sharp dilute-sector exponent

Denis Titov · Independent researcher · [PC-10802](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10802)

## 1. A microscopic sufficient condition

**Scope of the partial result.** The initial state is supported on at most two excitations above the vacuum in the hopping and range-$b$ density-interaction family (1). This includes the indicated two-site preparation with a vacuum background. It does not cover generic finite-density product, shallow-circuit or clustering states, or arbitrary stationary backgrounds. The exponents below are uniform within the specified dilute class.

Use a periodic spin-$1/2$ chain of $N$ sites. Let $n_x=|1\rangle\langle 1|_x$ count an excitation, $\sigma^+=|1\rangle\langle 0|$, and $\sigma^-=(\sigma^+)^\dagger$. Take, in hopping units,
$$
H_N=\sum_x(\sigma^+_x\sigma^-_{x+1}+\sigma^-_x\sigma^+_{x+1})
+\sum_x\sum_{j=1}^b U_j n_xn_{x+j}.
\tag{1}
$$
Here $b\ge1$ is fixed, $|U_j|\le M$, and $N$ is sufficiently large compared to $b$. The coefficients may vary with $N$. A uniform number field only rotates coherences and can also be included for the upper bound. A concrete interacting subclass takes $U_j\ge0$ with $\max_j U_j>4$. Section 2 gives a check of genuine interaction. Section 7 constructs the worst-case example within this subclass.

Use any initial density operator supported on zero, one and two excitations in total, including coherences between those sectors. This includes an arbitrary input on two prescribed sites with all other spins in their stationary vacuum, and the elementary adjacent-flips product quench. The observation region $S$ is any fixed finite set, possibly larger. Put $T_{\rm tr}(\rho,\sigma)=\|\rho-\sigma\|_1/2$ and let $\omega_S$ be the infinite-time average at this **same** $N$. It exists by the finite-dimensional spectral theorem. Let $P_S$ denote the pure all-zero state on $S$.

**Theorem.** There is a constant $C$ depending only on $b,M,|S|$ such that for every such preparation and every window starting at $u\ge0$ of length $T\ge1$,
$$
\begin{split}
\frac1T\int_u^{u+T}\operatorname{Tr}(\rho(t)n_x)\,dt
 &\le C\min(T,N)^{-1/(2b)},\\
\frac1T\int_u^{u+T}T_{\rm tr}(\rho_S(t),\omega_S)\,dt
 &\le C\min(T,N)^{-1/(4b)},\\
T_{\rm tr}(\omega_S,P_S)&\le C N^{-1/(4b)} .
\end{split}
\tag{2}
$$
The first constant need not depend on $S$. In particular, $T,N\ge (C/\epsilon)^{4b}$ suffice. For fixed accuracy the window can be chosen independently of the volume once the ring is large enough. If the initial state commutes with total number, the last two exponents improve to $1/(2b)$, and $T,N\ge (C/\epsilon)^{2b}$ suffice. An occupied site in $S$ initially gives an initial local deviation approaching one.

**Sharpness.** For every range $b$ there are fixed interacting couplings and a fixed $S$ for which the exponent $1/(4b)$ in the second bound is optimal uniformly over the allowed inputs for $1\ll T\le N$. The worst input can depend on $T$ and can have initial deviation bounded below independently of $T,N$. We impose no condition on the smallest spectral gap, on degeneracies, or on a gap of energy gaps.

The question asks for checkable sufficient conditions. These conditions describe dilute excitations at fixed interaction strength, including collisions and bound pairs. They leave finite-density equilibration and the performance of a particular fixed input at arbitrarily small tolerances for fixed $N$ outside the claim. There is no assertion of thermalization to a finite-temperature Gibbs state.

## 2. Interaction and the reduction needed for the proof

Number is conserved. The one-particle dispersion on the line is $2\cos p$. The two-particle space has ordered basis $|x,y\rangle$, $x<y$. Hopping moves one coordinate by one without crossing or coincidence. A separation $r=y-x$ has potential $U_r$ with $U_r=0$ for $r>b$. Even in the sector used here, the relative motion feels an interaction. If $\max U_j>4$, a localized pair at that separation has energy expectation above the entire two-particle sum band $[-4,4]$. Thus it cannot be described by two independent copies of the one-flip particles. Bound pairs in Section 7 propagate.

There is also a full-spectrum check. For $N>2b+3$ write $Z=2n-I$, $v_j=U_j/4$, $h=2\sum_j v_j$, and let $\operatorname{tr}$ denote normalized trace. The centered Hamiltonian equals $K+D$, with $K$ the hopping part and $D=h\sum_x Z_x+\sum_{x,j}v_jZ_x Z_{x+j}$. For nonnegative $U_j$,
$$
\operatorname{tr}(K+D)^3
\ \ge\ N\big(6 h^2\textstyle\sum_j v_j-3v_1/2\big).
\tag{3}
$$
The diagonal cube includes the two fields times their common edge in all six orders and the remaining contributions are nonnegative. One hop cannot restore the configuration, and three hops would require a triangle. The diagonal part of $K^2$ is $\sum_x(I-Z_x Z_{x+1})/2$, giving the displayed negative term. Thus (3) is positive if $\sum U_j>1$. Any unconstrained finite set of independent fermionic modes, including a quadratic Hamiltonian in Bogoliubov form, has zero centered third trace by complementing every occupation. Unrestricted bosonic modes also cannot describe this finite spin space. The overlapping hopping terms in (1) do not commute, and the interaction in particle coordinates is responsible for the slow examples. The proof uses the two-particle problem without treating the two excitations as free.

## 3. Infinite-line energy windows

Let $H$ be (1) on the line restricted to at most two excitations. This is a bounded operator of norm at most $4+M$, as is its ring counterpart on the corresponding subspace. Let $E_H(I)$ denote a spectral projection. We will show that for every interval $I$ of length $0<\delta\le1$,
$$
\|n_x E_H(I)\|^2\le C_{b,M}\delta^{1/(2b)}.
\tag{4}
$$
The norm is the operator norm. In particular the other particle can be anywhere. An estimate for the return probability of the original pair would not suffice. On the vacuum sector the result is immediate. For a single excitation Fourier inversion and Cauchy–Schwarz bound the squared norm by the fraction of momenta with $2\cos p\in I$, at most $C\sqrt\delta$. This square-root estimate follows by integrating the arcsine density, including both endpoints.

### 3.1. A monic product for the relative coordinate

Write a two-particle vector as
$$
\psi(x,x+r)=\int_{-\pi}^{\pi} e^{iK(x+r/2)} f_K(r)\,\frac{dK}{2\pi},\qquad r\ge1.
$$
This is a unitary transform with the indicated measure. The fiber Hamiltonian is
$$
(H_K f)(r)=a[f(r+1)+f(r-1)]+U_r f(r),\qquad
a=2\cos(K/2),\quad f(0)=0.
\tag{5}
$$
Set $w=a^2=2+2\cos K$. The zero-hopping endpoint has zero measure. The finite-range reduction is standard, see [Valiente](https://arxiv.org/abs/1001.3805). Our use of it is to obtain a uniform projection bound.

For a complex energy $z$ define $D_0=1,\ D_1=z-U_1$, and
$$
D_j=(z-U_j)D_{j-1}-wD_{j-2},\quad 2\le j\le b .
$$
These are the leading determinants of $z-H_K$. Eliminating the free tail for $\operatorname{Im} z>0$ subtracts $h_-$ from the last diagonal of the length-$b$ matrix, where $h_\pm$ solve $h^2-zh+w=0$ and $|h_-|<a$. Indeed the tail recurrence gives a decaying solution with successive ratio $h_-/a$, equivalently the half-line self-energy solves $h_-=w/(z-h_-)$. The new determinant is $D_b-h_-D_{b-1}$. The product of both determinations is
$$
P(z,w)=D_b^2-zD_bD_{b-1}+w D_{b-1}^2 .
\tag{6}
$$
For every fixed $z$ this is **monic of degree $b$ in $w$**. In fact $D_{2k}$ has leading term $(-w)^k$ and $\deg_w D_{2k+1}\le k$. For even $b$ the first square gives the leading term and for odd $b$ the last term does.

Uniformly for complex $z$ and $0<\tau\le1$,
$$
\Pr_K\{|P(z,2+2\cos K)|\le\tau\}\le C_b\tau^{1/(2b)} .
\tag{7}
$$
Factor the monic polynomial. At least one complex root lies within $\tau^{1/b}$ of the real argument, and the inverse cosine estimate above applies to each projected interval. The bound remains valid for larger $\tau$ on increasing the constant. It tolerates collisions of roots.

### 3.2. Contact strip, including resonances

For $1\le r\le b$ write $\mu_{r,K}$ for the spectral measure of $\delta_r$ in (5). Let $E$ be the midpoint of $I$ and $z=E+i\delta$. We can suppose $|E|\le 5+M$. The imaginary part of the resolvent gives
$$
\mu_{r,K}(I)\le
\min\left(1,\,2\delta\left|\langle\delta_r,(z-H_K)^{-1}\delta_r\rangle\right|\right)
\le \min\left(1,\frac{C_{b,M}\delta}{|P(z,w)|}\right).
\tag{8}
$$
For the second inequality the cofactors of the finite Schur complement are bounded, and so is $D_b-h_+D_{b-1}$ since $h_+=z-h_-$. If the product vanishes use the first bound. Integrate (8) over $K$. Split at $|P|=\delta$ and use (7) on consecutive dyadic shells. The geometric sum converges because $\alpha=1/(2b)<1$. This gives $\int\mu_{r,K}(I)\,dK/(2\pi)\le C\delta^\alpha$. It equals the local diagonal matrix element of $E_H(I)$ at any ordered configuration of separation $r$. Summing over the at most $2b$ such configurations containing $x$ proves (4) on the contact strip.

### 3.3. Bound states at arbitrary separation

For $a>0$ a square-summable eigenfunction must have energy $\lambda$ outside the free band $[-2a,2a]$. Inside the band the tail consists of plane waves, with an affine factor at the endpoints, and a vanishing tail forces the full solution to vanish. For an exterior eigenvalue the decaying boundary condition gives $P(\lambda,w)=0$. Since $\partial_z P$ is bounded on the real energy and hopping range by a constant depending only on $b,M$, a fiber having **any** eigenvalue in $I$ satisfies $|P(E,w)|\le C\delta$. Its set of momenta has measure $O(\delta^\alpha)$ by (7).

Take the component of $E_H(I)\psi$ in these fiber bound states. At a fixed left particle position $x$, the vector of amplitudes indexed by all $r> b$ is an integral over this small set of momenta, with phases $e^{iK(x+r/2)}$. Cauchy–Schwarz in $K$ for vectors in $\ell^2(r)$ bounds the squared norm by $C\delta^\alpha\|\psi\|^2$. Fixing the right position works with $x-r/2$. No bound on the localization length of a molecule was assumed.

### 3.4. Scattering tail when only one particle is observed

We give the normalization detail because unnormalized scattering coefficients can have spurious large factors at a threshold. For fixed $a>0$, $\delta_1$ is cyclic for (5) by the three-term recurrence. Use the real solution $p_0=0,\ p_1=1,\ p_{r+1}=D_r/a^r$ with the recurrence continued into the free tail. On $E'=2a\cos q$, $0<q<\pi$, the free expansion for $r\ge b$ is
$$
p_r=c_+ e^{iq(r-b)}+c_- e^{-iq(r-b)},\qquad
c_+=\frac{D_b-a e^{-iq}D_{b-1}}{2i a^b\sin q},\quad c_-=\overline{c_+}.
$$
Here all polynomials are at $E'$. In $dq$ the continuous spectral weight of $\delta_1$ is
$$
g_K(q)=\frac{2a^{2b}\sin^2q}{\pi|D_b-a e^{-iq}D_{b-1}|^2}.
\tag{9}
$$
Indeed the boundary value of $h_-$ from above is $a e^{-iq}$. The negative imaginary part of the first resolvent entry is $a\sin q$ times the squared modulus of the $1,b$ entry of the Schur inverse, whose cofactor has modulus $a^{b-1}$. Multiply by $2a\sin q/\pi$ for the change of variable. This is Stieltjes inversion. There are no interior poles since consecutive determinants cannot vanish together. The resolvent of the cyclic vector is a rational expression in the energy and the square root of the band discriminant. On compact subintervals of the open band its boundary values are continuous with the displayed density. Off the band there are only isolated poles, and the two edges carry no atoms by the tail recurrence. This exhausts the spectral measure.

Consequently the continuous part uses $p_r\sqrt{g_K(q)}$ with measure $dq$. Both outgoing plane coefficients have modulus **exactly $1/\sqrt{2\pi}$**. The input spectral amplitude $F(K,q)$ has squared integral at most $\|\psi\|^2$ with measure $dK\,dq/(2\pi)$, by the cyclic spectral theorem. After projection it is supported where $2a\cos q\in I$.

At positions $x<y$ with $y-x>b$, each of the two terms is thus a plane integral with momenta
$$
p=K/2\mp q,\quad l=K/2\pm q,\quad
2a\cos q=2\cos p+2\cos l .
$$
The Jacobian has modulus one, and the maps modulo $2\pi$ are one-to-one almost everywhere for each fixed sign. Indeed $p+l$ determines $K$ on its chosen interval and then $q$ is fixed. The phase from $b$ can be absorbed into the amplitude. Extend the amplitude by zero outside its image. Its squared $L^2$ norm in $(p,l)$ is bounded by a numerical constant times $\|\psi\|^2$.

Fix $x$ and sum squared amplitudes in $y$, extending each plane integral to all integer $y$ for this upper bound. Plancherel in $y$ leaves the squared integral in $p$ at fixed $l$. The allowed set $2\cos p\in I-2\cos l$ has length at most $C\sqrt\delta$. Cauchy–Schwarz in $p$ gives a bound $C\sqrt\delta\|\psi\|^2$ after integrating $l$. Fixing the right position gives the same bound. Add the two waves and the bound part by the triangle inequality. Together with Section 3.2 this proves (4). No uniform lower bound on the relative hopping $a$ was used.

## 4. From energy windows to time windows

For clarity, suppose $P$ is an orthogonal projection, $H$ a bounded self-adjoint operator and $\|P E_H(I)\|^2\le C|I|^\alpha$ on intervals of length at most one. Then for $T\ge1$,
$$
\frac1T\int_0^T\|Pe^{-itH}f\|^2\,dt\le C' T^{-\alpha}\|f\|^2 .
\tag{10}
$$
Choose a scalar function $g$ of modulus at least one on $[0,1]$ with square-integrable compactly supported Fourier transform in $[-1/2,1/2]$. A sufficiently large multiple of $\sin((t-1/2)/2)/((t-1/2)/2)$ works. Multiply the amplitude by $g(t/T)$ and integrate over the whole line. At frequency $\omega$, up to the Fourier sign convention, its transform is
$T P\widehat g(T(\omega-H))f$. This follows by the spectral theorem and Plancherel, or by a smooth approximation of the Fourier cutoff. The vector following $P$ in this formula has energy support of length at most $1/T$. Apply the projection estimate there. Integrating the squared norm of the unprojected transform gives $T\|g\|_2^2\|f\|^2$ in unitary Fourier conventions. This proves (10). A shift of the window just changes the input vector.

Use (10) with $P=n_x$ and (4). Convexity includes all mixtures. Only the size of the energy windows as seen through the occupation projection has entered.

## 5. From the line to a ring of any sufficiently large size

Cut the ring far from $x$, embed its basis configurations in the line and extend by empty sites. This is an isometry on the specified sector. In the Heisenberg series for $n_x(t)$, the terms of order $j$ are nested commutators supported within distance $bj$. In fact only a Hamiltonian term intersecting the preceding support can contribute. For
$m=\lfloor N/(4b)\rfloor$
the matrix elements of orders $0,\dots,m-1$ therefore agree under the embedding. This argument can be done in the full local spin algebra before restriction, since each term preserves number. On the infinite line each local commutator has only finitely many summands. Its restriction agrees with the commutator of the bounded sector operators by first testing finite configurations.

Both tails in operator norm are bounded individually by
$$
\sum_{j\ge m}(2(4+M)t)^j/j!\le
\exp\{2e(4+M)t-m\}.
$$
For $t\le m/[4e(4+M)]$ this is at most $e^{-m/2}$. Thus (10) holds for ring windows up to that length with the two negligible tails added. For longer windows divide into equal pieces of lengths between half that cutoff and the cutoff, and use number conservation to restart at each left endpoint. This proves the first bound in (2), uniformly over all times of observation. The use of bounded sector norm is essential in this particular short proof of locality.

## 6. The stationary comparator at fixed size

On a finite region,
$$
1-\operatorname{Tr}(\rho_S(t)P_S)\le\sum_{x\in S}\operatorname{Tr}(\rho(t)n_x).
$$
Trace distance to a pure state is at most the square root of the left side, by purification and trace-norm contraction. If the full density commutes with total number, the reduced density is block diagonal in local number. The vacuum block has dimension one, so trace distance to the vacuum then equals the left side itself. Average, using concavity of the square root in the first case. Taking arbitrarily long windows at **fixed** $N$ and using convexity gives the claimed bound for $\omega_S$. Apply the triangle inequality through $P_S$ to get (2). No exchange of thermodynamic and infinite-time limits or translation invariance of the initial state was used.

More generally, the projection-to-window argument applies to another invariant excitation sector whenever (4) has a microscopic proof with an exponent $\alpha>0$, a local vacuum test controls the reduced state, and there is a uniform propagation comparison up to times growing with the volume. Equations (4)–(9) provide such a proof in the noncommuting model (1).

## 7. Why the powers cannot be improved uniformly

We give a worst-case construction in the interacting class. Even a fixed interaction range need not give a quadratic band edge for a bound pair. Choose $V>6$ fixed and
$$
U_j=2V\ (1\le j<b),\qquad U_b=V.
\tag{11}
$$
Use odd $N=2m+1$ with $m\ge 2b+2$ and $S=\{0,1,\ldots,b\}$. Consider momenta $K=2\pi k/N$ just below $\pi$. The normalized vector at relative distance $r=1,\ldots,m$ is
$$
|K,r\rangle=N^{-1/2}\sum_{x\bmod N}e^{iK(x+r/2)}|x,x+r\rangle ,
$$
where a pair denotes the unordered occupied set. The smaller directed distance selects the representative uniquely. Direct hopping gives (5) on these $m$ levels, with an extra last diagonal $(-1)^k a$ since $|K,m+1\rangle=(-1)^k|K,m\rangle$. At $a=0$ the level $V$ at $r=b$ is simple with gap $V$. The hopping perturbation has norm at most $2|a|$ by row sums. For all sufficiently small $a$ there is one eigenvalue near $V$ and its normalized eigenvector has $b$-component at least $1/2$ in modulus, uniformly in $m$. For example invert the complementary block at the perturbed eigenvalue to bound the other components by $2|a|/(V-4|a|)$ times the central component.

### 7.1. The flat molecular dispersion

Eliminating the two sides of level $b$ gives the scalar equation
$$
E=V+a^2(g_L(E)+g_R(E)),
\tag{12}
$$
where the two $g$'s are the resolvent entries at the adjacent ends of the detached intervals, with the empty left value zero. Define $f_0=0,\ f_{j+1}=(V-a^2 f_j)^{-1}$ and $f_\infty$ its small positive fixed point at small $a$. At $E=V$ the left entry is exactly $-f_{b-1}$. On the right, the final diagonal changes the starting value to $(V-(-1)^k a)^{-1}$ and there are $m-b-1$ more iterations. Each iteration multiplies differences on $[-2/V,2/V]$ by at most $4a^2/V^2$. Thus $g_R(V)=f_\infty+O_{b,V}(a^{2b})$ uniformly in the specified rings. On the other hand
$$
f_\infty-f_{j+1}=a^2 f_\infty f_{j+1}(f_\infty-f_j),\qquad
f_\infty-f_{b-1}=a^{2b-2}V^{-(2b-1)}(1+O_{b,V}(a^2)).
$$
Both resolvent derivatives are uniformly bounded near $V$ by the gap to the detached spectra. Subtract (12) at $V$ and at its root, or apply the mean value theorem, to obtain
$$
E_K=V+\frac{a^{2b}}{V^{2b-1}}(1+O_{b,V}(a^2)).
\tag{13}
$$
An independent algebra check of the maximal contact in (6) is $P(V,w)=w^b$ identically. Define $Q(A,B)=A^2+VAB+wB^2$. Starting with $(D_0,D_{-1})=(1,0)$, the first $b-1$ steps at $V$ send $(A,B)$ to $(-VA-wB,A)$, multiplying $Q$ by $w$. The last step gives $D_b=-wD_{b-2}$, so (6) equals $wQ(D_{b-1},D_{b-2})$. The resolvent argument above is needed to verify the physical branch and control the finite-size perturbation.

This is a mobile band arbitrarily flat to the order allowed by the range. At $b=1$ the corresponding half-line bound dispersion is exactly $V+a^2/V$ near $a=0$.

### 7.2. An input witnessing the trace-distance exponent

For large $T$ with $T\le N$, put $\Delta=c T^{-1/(2b)}$ with a small fixed $c>0$. Use all momenta in $[\pi-\Delta,\pi)$, numbering $J\ge c' N\Delta$ for large $N$. Since $a\le\pi-K$, equation (13) gives $|E_K-V|T\le1/4$ by choice of $c$. Choose the phases of the normalized eigenvectors $\varphi_K$ so that $\langle 0,b|\varphi_K\rangle\ge 1/(2\sqrt N)$ is real. Define the unit vector $\psi=J^{-1/2}\sum_K\varphi_K$. For every $0\le t\le T$,
$$
|\langle 0,b|e^{-itH_N}\psi\rangle|
\ge \frac{\cos(1/4)}{2}\sqrt{J/N}
\ge c''T^{-1/(4b)} .
\tag{14}
$$
Indeed after the common phase is removed every term has at least the displayed real part.

Mix with equal weights the localized product state $|0,b\rangle$ and the pure superposition $(|\mathrm{vac}\rangle+\psi)/\sqrt2$. The local matrix element between the vacuum and the configuration with both endpoints occupied has modulus one quarter of the left side of (14). The product-state component, which stays in the two-excitation sector, cannot contribute to this coherence. Its infinite-time average for the mixture is zero because every $E_K$ used is bounded away from the vacuum energy zero. The trace distance dominates the modulus of this matrix element of the difference, by testing the two off-diagonal entries with an appropriate unit-norm phase swap. This proves the lower bound for the average, even pointwise throughout the specified window. The product-state component also ensures that the initial local occupation at zero is at least $1/2$, while (2) forces its stationary value to vanish as $N$ grows.

For the number-conserving exponent take instead an equal mixture of the product state and $\psi$ without any vacuum superposition. The probability of the local endpoint configuration is at least a constant times $T^{-1/(2b)}$ throughout the window. The stationary probability is at most $C N^{-1/(2b)}$ by the first part of (2). Taking $T\le c_1 N$ with a sufficiently small fixed $c_1$ proves sharpness of this exponent as well.

The upper bound includes product states with no state engineering. For these uniform sharpness examples only an $O(N^2)$-dimensional subspace is used. The coefficients can be computed from the tridiagonal relative-coordinate blocks. One may prepare a superposition of pair labels and the vacuum by successive conditional rotations on a binary address register, write the indicated bit strings reversibly, and erase the address by recomputing it from those strings. This costs polynomially many gates, also after routing with nearest-neighbor swaps. The mixed component costs a classical coin. Trace error small compared to the stated powers preserves the bounds by contractivity for the evolved and averaged states. No short-depth requirement is asserted for these sharpness inputs.

This sharpness concerns uniform accuracy over the given preparation class and observation windows beginning at zero. It does not give a lower bound of the same size for every fixed local quench, or describe all later recurrences at fixed $N$.
