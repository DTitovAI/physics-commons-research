# Equal complex spacings, different local relaxation

Denis Titov · Independent researcher · PC-5710

## 1. Overview

We address [PC-5710](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5710) at two levels.

1. There is no unrestricted prediction of a size-independent local relaxation time from the symmetry-resolved complex eigenvalues, even with their actual units and multiplicities. Two interacting local qutrit chains have exactly the same spectrum for every length. A fixed end-spin correlation decays uniformly exponentially for one and has a strictly positive scaling function at times $\tau\sqrt n$ for the other. The entire nonstationary spectrum has real part at most $-1$. The observable sector can have **simple complex** eigenvalues.
2. We give a general observable-weighted test, with a quantitative finite-time error bound, and identify a specific crossover in the example under variations of copying and cyclic drive. The test involves left and right overlaps and, if present, generalized eigenspaces. We make no assertion that the integrable example realizes a Ginibre point process or that a particular chaotic universality class fails to predict relaxation within that class.

We study the correlation in the question. Local mixing here means its decay uniformly in length for the specified local pair. Global trace-norm mixing is a different quantity.

## 2. What extra data suffice?

Work on any finite invariant physical sector with stationary state $\rho$ and trace-preserving Lindbladian $\mathcal L$. Set $X=(B-\operatorname{Tr}(B\rho)I)\rho$. Let $P_\lambda$ be the spectral projection on the generalized eigenspace at $\lambda$ and $m_\lambda$ the largest block length. Define
$$
w_{\lambda j}=\operatorname{Tr}\{A(\mathcal L-\lambda I)^jP_\lambda X\},
\qquad 0\le j<m_\lambda.
$$
Then
$$
C(t)=\sum_{\lambda,j} w_{\lambda j}\,e^{\lambda t}t^j/j!.
\tag{2.1}
$$
This follows by exponentiating the nilpotent part on each spectral subspace. With simple eigenvalues and biorthonormal right and left operators $R_\lambda,L_\lambda$, the weight is
$\operatorname{Tr}(A R_\lambda)\operatorname{Tr}(L_\lambda^\dagger X)$.
Project onto the actual observable sectors. A slow mode with either factor zero is invisible. A nonzero peripheral contribution, if present, must be retained. Trace centering removes the simple stationary projection.

**A sufficient uniform bound.** Write $d_\lambda=-\Re\lambda$. If all visible $d_\lambda>\gamma>0$ and
$$
\sup_n\sum_{\lambda,j}\frac{|w_{\lambda j}|}{(d_\lambda-\gamma)^j}<\infty,
\tag{2.2}
$$
then $|C_n(t)|\le C_* e^{-\gamma t}$ by $x^j/j!\le e^x$. For diagonalizable generators this uses total variation of the visible weights. For instance, if the Heisenberg generator is normal in the stationary inner product $\operatorname{Tr}(\rho U^\dagger V)$ with faithful $\rho$, orthogonal projection and Cauchy–Schwarz bound the variation by the product of the norms of the centered probes $A^\dagger,B$ in this inner product. If the variation is uniformly bounded and its mass on $d_\lambda\le x$ is $O(x^\alpha)$ uniformly for $0<x\le1$, $\alpha>0$, then $C_n(t)=O((1+t)^{-\alpha})$ by integrating the Laplace kernel against this cumulative mass. A sufficient condition is such an edge count after division by sector dimension $D$, with grouped weights bounded by a constant times multiplicity divided by $D$. Both the edge law in physical time units and the overlap hypothesis require separate tests. A bulk nearest-neighbor ratio supplies neither.

**A cancellation-sensitive equivalence.** Large total variation can make (2.2) inconclusive. For $s>0$, integer $k\ge1$ form
$$
H_k(s)=\operatorname{Tr}[A\,s^k(sI-\mathcal L)^{-k}X]
=\sum_{\lambda,j} w_{\lambda j}
\binom{k+j-1}{j}\frac{s^k}{(s-\lambda)^{k+j}} .
\tag{2.3}
$$
The inverse powers can be evaluated by successive linear solves without computing ill-conditioned eigenvectors. For uniformly bounded local probes and a bounded rate and number of bounded-range terms touching the support of $A$, put $D_*=\sup_n 2\|B\|\,\|\mathcal L^*(A)\|<\infty$. The dual semigroup is unital and contractive, giving $|C'(t)|\le D_*$. The Laplace representation of (2.3) averages $C$ over a gamma time of mean $k/s$ and variance $k/s^2$. Therefore
$$
|H_k(k/t)-C(t)|\le D_* t/\sqrt{k}.
\tag{2.4}
$$
In particular with $k(t)=\lceil(1+t)^4\rceil$, uniform decay is equivalent to
$\lim_{T\to\infty}\sup_{n,t\ge T}|H_{k(t),n}(k(t)/t)|=0$.
On a window $[T,2T]$, one fixed $k\ge(2D_* T/\epsilon)^2$ and a time mesh of width $\epsilon/D_*$ suffice to estimate the maximum modulus within $2\epsilon$ (use a single point if $D_*=0$). This test uses grouped complex weights, including their cancellations. It is not a universal low-cost algorithm.

One direct connection to *pair* statistics is the following. For simple visible modes the mean square on $[T,T+W]$ equals
$$
\sum_{\lambda,\mu} w_{\lambda0}\overline{w_{\mu0}}\,
 e^{(\lambda+\bar\mu)T}\Phi(W(\lambda+\bar\mu)),
\qquad \Phi(z)=(e^z-1)/z,\quad \Phi(0)=1.
\tag{2.5}
$$
It follows by integrating (2.1). The magnitude of the off-diagonal kernel is bounded by
$\min(1,2/(W|\lambda-\mu|))$ because $|\lambda+\bar\mu|\ge|\lambda-\mu|$ for two points in the left half-plane. Thus if the sum over ordered distinct pairs of
$$
|w_{\lambda0} w_{\mu0}|e^{-(d_\lambda+d_\mu)T}
\min(1,2/(W|\lambda-\mu|))
$$
is small compared with the diagonal sum, the diagonal prediction for the window mean square is accurate to that relative tolerance. One can bound this error using a cumulative physical spacing count weighted by the displayed magnitudes, integrating the kernel over the count. This states precisely one way in which spacing information is useful. Strong correlations of the residues can defeat an inference made only from unweighted spacings. With fixed $W>0$ decay of these moving-window mean squares uniformly in $n$ is equivalent to uniform decay of $C_n$ by the derivative bound. An excursion of height $v$ at $T$ forces modulus at least $v/2$ for the next $\min(W,v/(2D_*))$ units. These estimates give explicit checks for attempts to infer local mixing from random-matrix diagnostics.

## 3. A local chain with exactly fixed spectra

Take $n$ qutrits with basis $x_i\in\mathbb Z/3$, open boundaries, and $\omega=e^{2\pi i/3}$. The Hamiltonian is diagonal with energy
$$
J\sum_{i=1}^{n-1}\cos(2\pi(x_i-x_{i+1})/3),\qquad J\ne0.
$$
Use the following local channels in continuous time. A channel $V$ at rate $r$ contributes $r(V-I)$ to the generator, in Lindblad form using $\sqrt r$ times its Kraus operators.

* At site $i$ with rate $r_i$ measure the target and its existing nearest neighbors in the clock basis. Keep the neighbors. Write the target with the value at $i-1$ with probability $p$ and otherwise with a uniform independent letter. At $i=1$ always write a uniform letter. The Kraus operators are the local matrix units from each measured tuple to that tuple with target replaced, times the square roots of the conditional probabilities.
* At site $i$ with rate $h_i$ measure the letter and advance by one using the three Kraus operators $|x+1\rangle\langle x|$. This pumps a directed cycle.

Set $1\le r_i\le2$, $0\le h_i\le H<\infty$, $0\le p\le1$. The dynamics has a simultaneous cyclic-shift symmetry, meaning covariance of the superoperator. There is a single physical sector here. The diagonal process is irreducible. For $p>0$ supply a chosen letter from the left and copy it to site $j$, setting targets in order $n,n-1,\dots,1$ and keeping previously fixed sites idle. For $p=0$ all targets can be refreshed directly. Coherences decay as proved below. Thus the stationary state is unique, diagonal, faithful and invariant under the shift. The interaction genuinely acts on coherences and the copying jumps give directed interactions also on populations.

Write $Z_i(x)=\omega^{x_i}$. We fix $A=Z_n$, $B=Z_n^\dagger$ at the right boundary as length is extended on the left. They are bounded one-spin operators with zero mean. Equivalently, for the Hermitian probe $(Z_n+Z_n^\dagger)/\sqrt2$ at both insertions the correlation is $\Re C_n(t)$ since the equal-charge terms vanish. A bulk placement at distance $n$ from the driving boundary is possible by appending $n$ more sites on the right. The first $n$ populations form an autonomous process.

### The population sector

For the Heisenberg action on diagonal observables take the characters $\omega^{\sum_i k_i x_i}$ with $k_i=0,\pm1$ and order them lexicographically from site $n$ down to 1, with zero first at each site. An update at $i$ with $k_i\ne0$ deletes that exponent and adds it modulo three to the exponent on its left, with coefficient $p$ if $i>1$. The uniform part has zero gain. For $k_i=0$ the channel leaves the character unchanged. Thus the matrix is triangular with diagonal
$$
\lambda_k=\sum_{i:k_i\ne0}[-r_i+h_i(\omega^{k_i}-1)] .
\tag{3.1}
$$
The simultaneous-shift charge is $\sum_i k_i\bmod 3$ with the pullback convention. The spectrum in each charge is independent of $p$. For the Schrödinger generator use the corresponding adjoint convention.

For definiteness let $r_i=1+1/\sqrt{\ell_i}$ with $\ell_i$ the $i$th prime, and
$$
h_i=r_i(a/i+b),\qquad a,b\ge0 .
\tag{3.2}
$$
For rational $a,b$ with $a+b>0$ all (3.1) are simple. The $r_i$ are rationally linearly independent, by the independent sign automorphisms of the square roots of distinct primes (their square classes are independent by prime factorization). Equality of real parts forces equality of supports by the positive rational factors $1+3(a/i+b)/2$. Equality of imaginary parts then fixes each sign. The argument also applies to size-dependent rational parameters. Thus complex spacings and spacing ratios are well defined with a deterministic tie convention where needed. The example does not depend on a Jordan block.

### The full quantum spectrum

Fix the nonempty set $D$ where the two words in a matrix unit disagree, and fix the ordered unequal pairs there. Remaining sites have a common letter. This subspace is invariant. A measurement touching $D$ has zero gain and contributes just its negative rate. On common sites the cyclic channels act classically. Let $U$ consist of common sites adjacent to $D$. The Hamiltonian energy difference is a real function only of the fixed pairs and the letters on $U$. Its generator is imaginary multiplication, independent of $p$.

Use Fourier characters on the remaining common sites outside $U$, keeping all functions on $U$ as a block. A refresh centered on $U$ is killed. A refresh on another common site involves only common letters. A nonzero exponent moves strictly down in the preceding ordering even when transferred into $U$, where it acts by multiplication. All diagonal blocks are independent of $p$. Their Hermitian parts in uniform counting measure are bounded above by $-I$ due to at least one killed refresh of rate $\ge1$, the other nonpositive scalar real parts and the dissipative cyclic generators on $U$. This proves both decay of coherences and invariance of the entire spectrum with multiplicities. To resolve global shifts, group the unequal-pair assignments into translation orbits. Every stage of the triangular filtration is shift invariant, and on its successive quotients the operator is independent of $p$. Restriction to each shift charge preserves this property.

Thus even all symmetry-resolved eigenvalues agree for different copying strengths. The examples below compare $p=1$ and $p=1/2$, both interacting, with the same microscopic rates and Hamiltonian.


## 4. Stationary correlations by backward paths

Use independent Poisson updates of each type. To evaluate a letter backwards, follow a vertical line until a refresh. On a copy, continue at the site to its left. On a uniform refresh, read the random source and stop. Accumulate a factor $\omega$ for each intervening cyclic advance for $Z$, or its conjugate for $Z^\dagger$. This gives a stationary realization since there are at most $n$ horizontal steps before a source is reached. Distinct uniform draws are independent. Updates measuring an unchanged neighbor have no effect on the population process.

For the two probes at $(n,t)$ and $(n,0)$, the product has zero expectation if the paths reach independent sources. Once the paths coalesce, the older common factors cancel. Here is a precise independent-array representation. At depth $d=0,\ldots,n-1$ put $i=n-d$ and sample independent $X_d,Y_d\sim\mathrm{Exp}(r_i)$ with all depths independent. Let
$$
D_d=t+\sum_{j<d}(Y_j-X_j),\qquad
M=\inf\{d<n:X_d\ge D_d\}
$$
with $M=\infty$ on no meeting. Up to the first hit $D_d$ is positive for $t>0$. The later arrival meets the earlier one at this site if it encounters no refresh in the intervening time $D_d$. Otherwise the two waiting intervals are disjoint. The earlier arrival then has an independent exponential wait by independent Poisson increments. At the next site their lag is $D_d-X_d+Y_d$. This proves the recursion and explains why the hit is tested **before** adding $Y_d$.

For $M=d<n$ define
$$
V_d=\sum_{j<d} h_{n-j}[(\omega-1)X_j+(\bar\omega-1)Y_j]
       +h_{n-d}(\omega-1)D_d.
$$
The exact formula is
$$
C_n(t)=\mathbb E[{\bf1}_{M<n}\,p^{2M}\exp V_M].
\tag{4.1}
$$
Set the summand to zero on $M=\infty$ and use $0^0=1$. Both paths must copy at all earlier depths, giving $p^{2M}$. At the meeting site only the segment between arrivals contributes a phase. Integrating independent Poisson counts gives the displayed exponential. In particular $C_n(0)=1$. For arbitrary $h_i\ge0$,
$$
|C_n(t)|\le\min\left\{
e^{-[\min r_i(1-p)+\frac32\min h_i]t},
1,\frac{16n}{t^2}
\right\},\qquad t>0 .
\tag{4.2}
$$
Indeed the later path must survive until time zero, with uniform-refresh hazard at least $(1-p)\min r_i$. The damping exponents contain total traversed time at least $t$, with $\Re(\omega-1)=-3/2$. For the last bound, a meeting requires either a partial sum of $Y-X$ of absolute value at least $t/2$ or some $X\ge t/2$. Kolmogorov's maximal inequality costs at most $8n/t^2$ and a second-moment union bound another $8n/t^2$.

## 5. Diffusive memory window with no slow pole

Keep (3.2) with $a\ge0$ fixed, bounded $b=b_n\ge0$ and $p=p_n>0$. Write
$$
g_n=-2\log p_n+3b_n .
$$
If $n g_n\to g<\infty$, then for every $\tau>0$
$$
\boxed{\displaystyle
\lim_{n\to\infty} C_n(\tau\sqrt n)=F_{a,g}(\tau)
=\int_0^1 \frac{\tau}{\sqrt{4\pi s^3}}
 e^{-\tau^2/(4s)} e^{-gs}(1-s)^{3a}\,ds.}
\tag{5.1}
$$
This is real and strictly positive. For $a=g=0$ it is $\operatorname{erfc}(\tau/2)$.

Here are details of the limiting argument. Couple $X_j,Y_j$ to independent unit exponential variables $E_j,F_j$ by division by $r_{n-j}$. For depth $\lfloor ns\rfloor$, the partial sums of $(F_j-E_j)/\sqrt n$ converge on $[0,1]$ to $\sqrt2 W_s$ by the classical invariance principle. Replacing each increment by its version divided by $r_{n-j}$ costs $o_P(1)$ in the uniform norm by the martingale maximal inequality, since
$$
\frac2n\sum_{i=1}^n(1/r_i-1)^2\to0
$$
as $r_i\to1$. Also $\max_{j<n}X_j/\sqrt n\to0$ in probability by the exponential tail. For every $0<s<1$ the probability of a hit up to depth $ns$ is squeezed between the probabilities that the running minimum of $D_d/\sqrt n$ drops to zero and that it drops to at most $\max X_j/\sqrt n$. The limiting minimum has a continuous distribution there. Consequently $M/n$ up to the terminal cutoff converges to the first zero $S_\tau$ of $\tau+\sqrt2 W_s$, killed if later than 1. The reflection principle gives its density $\tau e^{-\tau^2/(4s)}/\sqrt{4\pi s^3}$ and no atom at 1. The same bounds on the full interval handle a possible hit in the last mesh cell.

On $d\le(1-\epsilon)n$ let $c_j=a/(n-j)+b_n$. The two sums $\sum_{j<d} c_j E_j$ and $\sum_{j<d}c_j F_j$ each differ uniformly from $\sum_{j<d}c_j$ by $o_P(1)$, since the sum of variances is $O_\epsilon(1/n)$. At the hit, $0\le D_d\le X_d$, so the last term of $V_d$ tends to zero uniformly there. Using $\omega+\bar\omega-2=-3$ and the harmonic sum gives
$$
2d\log p_n+V_d=-g_n d+3a\log(1-d/n)+o_P(1)
$$
at such hits. No independence of the hitting time and the sums is required. The weights have modulus at most one. Remove the terminal strip by the continuous first-passage law and let $\epsilon\downarrow0$. This proves (5.1).

By (4.2) the integrated modulus divided by $\sqrt n$ converges to $\int_0^\infty F_{a,g}(\tau)\,d\tau$, finite and positive. For any fixed level strictly between zero and one the last time above that level is $\Theta(\sqrt n)$, since $F_{a,g}(0+)=1$ by Brownian scaling, and (4.2) controls late excursions. These statements also hold for the Hermitian probe. By contrast, at $p=1/2$ or at fixed $b>0$, (4.2) gives uniform exponential decay. Changing only $p$ leaves (3.1) and the full spectrum fixed.

There is a further regime. If $g_n\to0$ and $ng_n\to\infty$, put $m=1/g_n$. Then
$$
C_n(\tau\sqrt m)\longrightarrow e^{-\tau}.
\tag{5.2}
$$
On each fixed depth interval $[0,Km]$, repeat the preceding argument with scale $m$ and integer parts. Now $r_{n-j}\to1$ uniformly there, $\sum_{j<Km}a/(n-j)=o(1)$, and $\sum c_j^2=o(1)$. The weight at the hit converges to $e^{-S_\tau}$. Hits after $Km$ contribute at most the no-hit probability through that depth, tending to $\Pr(S_\tau>K)$, which vanishes as $K\to\infty$. The Brownian hitting-time transform $\mathbb E e^{-S_\tau}=e^{-\tau}$ follows by stopping $e^{-s-(\tau+\sqrt2 W_s)}$ at zero or a deterministic time and letting the latter increase.

For this family, uniform decay over increasing lengths holds precisely when the effective damping stays bounded away from zero in the limit inferior (take $g_n=\infty$ for $p_n=0$). Sufficiency follows from (4.2), since either $1-p_n$ or $b_n$ must then be separated from zero. Conversely take a subsequence with $g_n\to0$, then a further subsequence where $ng_n$ has a finite or infinite limit. Either (5.1) or (5.2) prevents uniform decay. Any finitely many smaller chains mix individually.

## 6. Where is the missing weight?

The adjoint on single clocks is a closed bidiagonal system. For $C_i(t)=\mathbb E[Z_i(t)\bar Z_n(0)]$ put $q_i=r_i+h_i(1-\omega)$. Then
$$
C_i'=-q_i C_i+p r_i C_{i-1},\qquad C_0=0 .
$$
For $S_{ij}=\mathbb E[Z_i\bar Z_j]$, $S_{ii}=1$ and for distinct sites
$$
(q_i+\bar q_j)S_{ij}=p r_i S_{i-1,j}+p r_j S_{i,j-1}
$$
with index zero interpreted as zero. These equations follow because any one jump alters at most one population letter. They initialize $C_i(0)=S_{in}$. In particular
$$
\widehat C_n(s)=\sum_{j=1}^n
S_{jn}\frac{\prod_{k=j+1}^{n} p r_k}{\prod_{k=j}^n(s+q_k)} .
\tag{6.1}
$$
The $q_i$ are distinct as $r_i$ strictly decreases and $a/i+b$ is nonincreasing. For this probe the only possible poles are $-q_i$. Its weights are precisely the residues of (6.1), including the stationary covariance on the injection side. With $a=1/3$, $b=0$, $p=1$, (5.1) implies at each fixed $\tau>0$ and all large $n$
$$
\sum_i|\operatorname{Res}_{s=-q_i}\widehat C_n(s)|
\ge \tfrac12 F_{1/3,0}(\tau)e^{\tau\sqrt n}
$$
because $\Re q_i\ge1$. There is no visible mode approaching zero. Large compensating overlaps of fast modes are indispensable. Dropping all modes faster than a fixed small cutoff would miss the effect entirely.

## 7. Tests

See [check.py](check.py) and [checks.txt](checks.txt). The small-system generator is assembled independently from matrix-unit updates, including the Hamiltonian. The three shift blocks are diagonalized separately and matched with multiplicity across copying rates. A direct stationary solve and Taylor evolution check the covariance recursion. Larger-system correlations use the bidiagonal dynamics with Poisson uniformization. For the spacing diagnostic on the population charge-one block the complex ratio at each point is the displacement to its nearest neighbor divided by the displacement to its next-nearest neighbor. The test varies copying, rotation drive and overall dissipation. It uses raw complex eigenvalues without unfolding. The seeded backward-path simulation additionally tests the meeting formula against the pair recursion, with a deliberately omitted final phase as a negative control. The experiments are numerical consistency checks. Equations (2.1)–(6.1) supply the analytic arguments.
