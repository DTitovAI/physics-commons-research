# Local charge equilibration in every time window, including finite-size revivals

Denis Titov, independent researcher. AI-assisted partial result for [Physics Commons PC-1067](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1067). See the [research context and independent checks](README.md).

## 1. Result

Use a ring of length $L\ge 4$ with states $0,\uparrow,\downarrow$ per site. The Hamiltonian is the sum of the nearest-neighbour exchanges

$$
 H=-\sum_{j,\alpha=\uparrow,\downarrow}
 (|\alpha,0\rangle\langle 0,\alpha|+|0,\alpha\rangle\langle\alpha,0|)_{j,j+1}.
$$

Here $j+1$ is periodic and hopping sets the units. This is a constrained interacting system with infinite on-site exclusion between colours. Its charge sectors admit a special free-particle reduction. Let $A$ be any function of occupations $n_j=1-|0\rangle\langle0|_j$ on a fixed set of at most $b$ sites. Write $f(t)=\langle A(t)\rangle$ and $\bar f$ for the actual infinite-time Cesàro mean at this finite $L$, including all degeneracies.

**Theorem.** Under the initial-state condition below, uniformly for all interval starts $u$ and lengths $T\ge1$,

$$
 \frac1T\int_u^{u+T}|f(t)-\bar f|^2\,dt
 \le C_b\|A\|^2\left(\frac{\eta(T)}{T}+\frac1L\right). \tag{1}
$$

One may take $\eta(T)=1$ for a stationary one-body covariance in each component (in particular for one-site translation-invariant charge states in uniform gauge). In general $\eta(T)=\log(2+T)$ for a fixed period $p$. Constants can depend on $p,b$ and the uniform bounds below, but are independent of the flux, sector, volume, starting time and duration. The estimate requires no nondegeneracy of many-body gaps. It controls the bad-time fraction at absolute tolerance $\xi$ by the right side divided by $\xi^2$.

For example, given a bad-time fraction $\rho>0$ and fixed $\xi>0$, take $L\ge 2C_b\|A\|^2/(\rho\xi^2)$ and any $T$ with $T/\eta(T)\ge 2C_b\|A\|^2/(\rho\xi^2)$. Every window of this length or longer works, even the first one. This is a uniform bound on the observation time needed for most-time equilibration in sufficiently large systems. A time after which there are no more exceptional instants is neither required nor proved.

**Initial-state condition.** Resolve the ordered-colour rotation and total particle number as in Section 2. For each nonzero diagonal sector, take the reduced charge state in the uniform gauge. It may be any convex mixture of gauge-invariant fermionic states invariant by $p$ sites ($p\mid L$), with the following bound for each component. For every ordered word of $2m$ creation and annihilation fields, $1\le m\le b$, its connected expectation $K$ satisfies

$$
 \sup_{x_1}\sum_{x_2,\ldots,x_{2m}} |K(x_1,\ldots,x_{2m})|\le C_m. \tag{2}
$$

The constants and $p$ are uniform. It suffices to impose this on the words in the observable expansion and their subwords. For the first rate require each component's covariance to commute with the hopping matrix. More generally, a convex mixture of initial states satisfying these hypotheses has the same conclusion by Jensen's inequality. A fully homogeneous non-Gaussian example is given below. The convex provision matters because global random translations need not preserve clustering.

For spinless uniform twisted hopping alone the same result holds for *all* observables in a fixed finite CAR region and for the squared trace distance of its state to its time average. We do not assert equilibration of arbitrary colour observables in the constrained system, of all homogeneous states, or of general nonintegrable models.

## 2. Exact sector reduction

For fixed number $M$ order the occupied positions $x_1<\cdots<x_M$ and record the colour word in that order. All interior hops leave it fixed. A hop from $L-1$ to $0$ moves the last letter to the front, acting by a cyclic rotation $R$, and the reverse hop acts by $R^{-1}$. This directly diagonalizes the colour dependence. In a rotation eigenspace with eigenvalue $\omega$, use the usual ordered spinless occupation basis. The fermionic hop across the cut contributes a sign $(-1)^{M-1}$, so choose the single-particle boundary weight $e^{i\theta}=(-1)^{M-1}\omega$ on that forward hop. The total amplitude is then $-\omega$ as required. Empty and filled sectors are stationary. A site phase change distributes the boundary phase uniformly. The dispersion is

$$
 \varepsilon(k)=-2\cos(k+\phi),\qquad k\in (2\pi/L)\mathbb Z \pmod{2\pi}
$$

with a real shift $\phi$ (its sign depends on the Fourier convention). All estimates below are uniform in $\phi$. Charge observables are diagonal in particle number and identity on the colour word. Thus their means and time means depend only on the convex combination of diagonal sector traces. No dephasing assumption about the colour state is needed.

## 3. A window estimate for frequency measures

For a finite complex exponential sum $g(t)=\sum_\nu a_\nu e^{it\nu}$ put $w_j=\sum_{\nu\in[j/T,(j+1)/T)}|a_\nu|$, counting repeated frequencies separately. Then

$$
 \sup_u\frac1T\int_u^{u+T}|g(t)|^2dt\le C\sum_j w_j^2. \tag{3}
$$

Majorize the interval indicator by $e^{1/4}\exp[-(t-u-T/2)^2/T^2]$. The normalized Fourier integral of this Gaussian has modulus $\sqrt{\pi}\exp[-T^2(\nu-\nu')^2/4]$ before the prefactor. The bin kernel is bounded by $C\exp[-((|j-k|-1)_+)^2/4]$. Its row sums are bounded. Apply $2w_jw_k\le w_j^2+w_k^2$. This estimate ignores all start-dependent phases and does not break down at a recurrence.

Write $\delta=1/T$. For a probability law $\mu$ denote the vector of its bin masses at width $\delta$ by $B_\delta\mu$. We use two elementary facts.

1. Replacing a uniform angle by any rotated grid of $L$ equally spaced angles changes the probability of an interval under $a\cos x+c$ by at most $C/L$, uniformly in the interval, shift and amplitude. The preimage has at most two circular arcs, with endpoints accounted for. This is exact for zero amplitude. The same bound with twice the constant holds for the sum of two independent cosines by conditioning and replacing one variable at a time. For any two probability vectors $v,w$, $|\|v\|_2^2-\|w\|_2^2|\le 2\|v-w\|_\infty$. Thus the finite-size cost in **squared** bin norm is $O(1/L)$, even when there are many bins.
2. A continuous cosine of nonzero amplitude $a$ has density $h_a(x)=1/(\pi\sqrt{a^2-x^2})$ on $(-|a|,|a|)$. For fixed nonzero amplitude its squared bin norm is at most $C_a\delta\log(2/\delta)$, uniformly under translation. The bins meeting either endpoint have mass at most $C_a\sqrt\delta$. At distance comparable to $j\delta$ from the nearer endpoint the mass is at most $C_a\sqrt{\delta/j}$, giving a harmonic sum. Also $\|h_a\|_{4/3}=C|a|^{-1/4}$ by scaling and integrability. Young's convolution inequality then gives
$$
 \| B_\delta (h_a*h_{a'})\|_2\le
 \sqrt{\delta}\|h_a*h_{a'}\|_2\le C\sqrt{\delta}|aa'|^{-1/4}. \tag{4}
$$
The first inequality is Cauchy–Schwarz on each bin. Translations and either sign of a cosine have no effect on these bounds.

## 4. Connected terms and the missing logarithm

Use the signed partition expansion for ordered fermion words. An expectation is the sum over set partitions of products of connected expectations, with the sign of the permutation that groups the blocks in order of first occurrence and keeps the order inside each block. Define the connected terms recursively by isolating the one-block contribution. This makes them multilinear and bounded at any fixed order since single fields have norm one. Gauge invariance kills every block with unequal creation and annihilation counts, by induction. Evolution is linear in the fields, so in Fourier space a block with $m$ of each type acquires just the phase

$$
 \nu=\sum_{i=1}^m\varepsilon(k_i)-\sum_{i=1}^m\varepsilon(l_i).
$$

Period $p$ forces $\sum k_i-\sum l_i=2\pi j/p$ modulo $2\pi$. With normalized Fourier fields, (2) gives a momentum cumulant of modulus at most $C_m L^{1-m}$ by summing first in the relative sites. The inverse transform back to the measured sites contributes another $L^{-m}$. At each allowed transfer, every tuple therefore has weight bounded by $C_m/L^{2m-1}$. This is precisely a bounded multiple of the uniform law on the $L^{2m-1}$ tuples with that transfer. There are only $p$ transfers. This argument works without smooth interpolation of any finite-size Fourier amplitude.

For $m=1$ the zero transfer is constant in time. Other transfers give a single sinusoid of amplitude $4|\sin(\pi j/p)|$. Use Section 3 to bound the time mean square of the nonconstant part by $C_p(\delta\log(2/\delta)+1/L)$. If the covariance commutes with the hopping, the entire quadratic expectation is stationary, including any exactly degenerate off-diagonal entries.

For $m\ge2$, fix all momenta except two of each sign. Write the first pair as $(x,P-x)$ and the second as $(y,P+c-y)$, with $c$ fixed by the transfer and the frozen momenta. Under the dominating uniform law, $P,x,y$ are independent uniform grid points. Given $P$, the frequency is a translate of the sum of independent, possibly shifted cosines with amplitudes

$$
 a=-4\cos(P/2+\phi),\qquad a'=4\cos((P+c)/2+\phi).
$$

Representatives of grid points can be lifted to real numbers since the starting dispersion is periodic. Discard from this estimate one nearest grid point to the zero of each amplitude on the $P$ circle. These at most two exceptional points have total weight at most $2/L$ and conditional bin norm at most one. On the remaining grid the average of $|aa'|^{-1/4}$ is uniformly bounded. Indeed this is at most the average of $(|a|^{-1/2}+|a'|^{-1/2})/2$. In increasing order of circular distance from the respective zero after removing its nearest point, the $j$th inverse square root is at most $C(L/j)^{1/2}$. The normalized sum is bounded independently of the relative location of the zeros.

By (4), grid replacement and the triangle inequality in bin $\ell^2$, averaging over $P$ costs at most $C(\sqrt\delta+L^{-1/2})+2/L$. The same estimate holds after averaging over all frozen momenta and summing the bounded number of transfers with their bounded weights. Squaring and using (3) gives

$$
 \sup_u\frac1T\int_u^{u+T}|K_{2m}(t)|^2dt
 \le C_m'(\delta+L^{-1}),\qquad m\ge2. \tag{5}
$$

This is a bound on the whole connected term, with its stationary atoms included. Taking the norm *before* averaging the conditional distributions avoids an artificial logarithm when the two amplitudes vanish together.

## 5. Return to the actual temporal mean

In the signed partition expansion discard all blocks of order at least four by dropping each product containing any such block. In the remaining pair products replace covariances by their stationary parts (the full covariance if stationary, otherwise the zero-transfer component). Call the resulting constant $a_0$. Each discarded product contains a factor controlled by (5), and every other factor is bounded in sup norm at fixed order. Telescope the differences of the remaining products using the quadratic estimate. There are finitely many terms depending only on $b$. A basis of normally ordered words spans the local CAR algebra, with coefficient sum bounded by $C_b\|A\|$ by finite-dimensional norm equivalence. This proves (1) first with $a_0$ in place of $\bar f$.

The finite system has a discrete spectrum. Taking $T\to\infty$ in that bound and applying Jensen gives $|\bar f-a_0|^2\le C_b\|A\|^2/L$. The squared triangle bound proves (1). For a reduced spinless state apply it to matrix units of the local CAR algebra and bound the squared trace norm by the dimension times the squared Hilbert–Schmidt norm. Convex mixing of sectors and preparations preserves the estimates with their own means by linearity and Jensen, as asserted.

## 6. Examples and sharpness of the rates

**Homogeneous non-Gaussian preparation.** Take $4\mid L$, $L\ge8$. Independently in every four-site cell choose occupation 1100 or 0011 with equal probabilities. Use a maximally mixed colour word and average the preparation over the four lattice shifts. This gives full one-site translation invariance. Before mixing, each component has $M=L/2$, period four, covariance $I/2$ and (2) at every fixed order. In fact the diagonal even state is a product across cells, so by the signed partition recursion the mixed connected terms between distinct cells vanish. To see this, group the word by cells with the fermionic sign, factor its expectation and expand each cell separately. Precisely the partitions internal to the cells occur, proving the assertion by subtraction. Phases from the uniform gauge act trivially on this diagonal preparation. Every colour sector has the same charge preparation.

For $A=n_0 n_1$ the four shifts give probabilities $1/2,0,1/2,1/4$ in some order. Thus $f(0)=5/16$ while the stationary pair reference is $a_0=1/4$. Section 5 gives $\bar f=1/4+O(L^{-1/2})$. Hence for all sufficiently large rings $|f(t)-\bar f|$ stays bounded below by a positive constant on a fixed initial interval by the local commutator norm bound on $|f'|$. The window starting at zero consequently has mean square at least $c/T$ for $T\ge1$. This shows that the first time exponent is sharp in joint limits with $L\gg T$.

**Period two.** For even $L$ start with every other site occupied and observe the density at an initially occupied site. Take one colour rotation sector. This preparation is periodic with a fixed two-site cell. Fourier transformation of the initial projector gives diagonal entries $1/2$ and off-diagonal entries $1/2$ at momentum transfer $\pi$. Thus $f(t)-1/2$ is

$$
 \frac1{2L}\sum_k e^{4it\cos(k+\phi)}
$$

up to a time reversal. Opposite momenta differing by $\pi$ make this real and even. Subtracting $\bar f$ simply removes at most two zero-frequency terms. Grouping equal frequencies shows that the infinite-time variance is at least $(L-2)/(4L^2)$. This makes the finite-size term necessary.

For $L\ge C T$ and large $T$, take width-$1/T$ bins $[4-(j+1)/T,4-j/T)$, $1\le j\le\lfloor T\rfloor$. The continuous cosine law gives each at least $c/\sqrt{jT}$ by the endpoint density. The discrepancy is at most $C'/L$, so for sufficiently large fixed $L/T$ their discrete masses are at least half that much. They contain no removed mode. The triangular time integral over $[-T,T]$ with weight $(1-|t|/T)_+/T$ is bounded above by twice the ordinary mean over $[0,T]$ for this even squared deviation. Its Fourier kernel is $\mathrm{sinc}^2((\nu-\nu')T/2)$ with $\mathrm{sinc}(x)=\sin(x)/x$. All coefficients in the centered sum are nonnegative. Retaining just pairs in the same indicated bin gives a lower bound $c'\sum_{j\le T}1/(jT)$, since the kernel is uniformly positive there. This proves the logarithm in the periodic rate is necessary in general. It does not claim a logarithmic obstruction for strictly one-site invariant covariances.
