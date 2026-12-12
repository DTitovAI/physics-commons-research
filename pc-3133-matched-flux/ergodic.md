# A time-ergodic version with exact resets and band-supported forcing

Denis Titov (DTitovAI) · PC‑3133 · 12 December 2026

The [steady examples](construction.md) leave open whether the conclusions can coexist along a single time history. Here is a second construction for the same two families. For every $N$ it yields a **stationary, time-ergodic law of smooth solutions and forces** on the plane. Its spatial law is homogeneous and isotropic. Each realization is prescribed by an independent sequence of marks and an initial clock phase. The force is time dependent with support $N\le|k|\le10N$ at every time. We recover all the asymptotic moment, flux and injection conclusions of §§1–4. This does not impose a uniform mixing time, bounded high forcing moments or locality of the transfer.

## 1. A finite episode with quiescent ends

The input to an episode is one of the real polynomials $B$ from (1)–(3) or the power-carrying branch, in a fixed translated and rotated coordinate system for that episode. Set $V_*=D^{-1}(B^2)'$ in this note, **including the amplitude**, and let $J=\partial_x^{-1}V_*$ be its zero-mean primitive. Use length $T_N=e^N$ and a smooth multiplier $b$ which is zero near the endpoints, rises to 1 during the first two time units and falls from 1 during the last two. Use a smooth $\chi$ supported inside these transition intervals, equal to 1 wherever $b'$ can be nonzero. For example place a smooth flat-ended step in $[1/2,3/2]$ and a reflected step in the last interval, with $\chi=1$ on each step and zero within a quarter unit of the ends of each transition interval. All time derivatives have bounds independent of $N$.

Use low velocity $(0,b^2 V_*)$ and three stream functions
$$
 \psi_j=\frac{\sqrt2}{jN} B_j(x,t)\cos(jN(y+\sigma_j x)),\qquad
 (\sigma_1,\sigma_2,\sigma_3)=(1,1,-1),
$$
$$
 B_1=bB,\qquad B_2=(\chi+b b'J)/\sqrt2,\qquad
 B_3=(\chi-b b'J)/\sqrt2.
$$
The total velocity is the low velocity plus $\sum_j\nabla^\perp\psi_j$. Between the transitions this is precisely the steady sample. It vanishes identically on neighborhoods of both ends.

The three high carriers have distinct nonzero absolute $y$ frequencies, so their cross products do not enter the $y$ average. Each supplies a mean $xy$ stress of $-\sigma_j B_j^2$. Therefore
$$
 \begin{split}
 \partial_x (B_1^2+B_2^2-B_3^2)
 &= b^2\partial_x(B^2)+2 b b' V_* \\
 &= (\partial_t+D)(b^2 V_*).
 \end{split}                                                  \tag{6}
$$
Here $\chi b'=b'$. The last term on the first line would be missing if one merely turned the steady solution on and off. It supplies the entire low time derivative through the nonlinear stress.

Prescribe
$$
 f=\mathbb P[\partial_t u+(u\cdot\nabla)u+(1-\nu\Delta)u].
$$
All fields on the right are explicit functions of the mark and the clock. As in the steady calculation, (6) removes the entire zero-$y$-frequency forcing after pressure projection. Nonzero $y$ frequencies have magnitude between $N$ and $6N$, and the absolute $x$ frequency is at most $6N+4m$ where $m=\deg B=o(N)$. Thus the force, including during transitions, and its curl lie inside the announced annulus for all sufficiently large $N$. The same is true after rigid motions. These fields solve Navier–Stokes pointwise at all times, including joins between episodes of different orientations. On the plane spatial averages of each instantaneous field may be taken over one rotated period cell.

## 2. Stationarity, isotropy and ergodicity

Concatenate episodes on the whole time axis using independent identically distributed marks. Each mark draws the branch, all core coefficients if needed, a uniform translation in the period cell and an independent uniform rotation of the velocity and its coordinates. Any desired reflection symmetry can be obtained by also reflecting the full example with probability one half. The force is transformed in the same way. Use an independent uniform phase of the clock on $[0,T_N)$. A time shift advances the phase and shifts the bilateral sequence by the integer number of crossed boundaries. These operations preserve the product law. Space translations and rotations preserve the mark distribution, including for observations at several times.

An event invariant under all time shifts is invariant in particular under the shift by $T_N$. At almost every fixed phase its section is then invariant modulo null sets under the bilateral independent shift, hence has probability 0 or 1 by ergodicity of that shift. For completeness, approximate the section in probability by an event depending on finitely many marks. Its sufficiently far translate is independent of it, so invariance gives $p=p^2$ in the approximation limit. The remaining indicator depending only on the phase is invariant under circle translations and hence constant almost everywhere. Passing from marks to the solution and force preserves this conclusion. The stationary measure is therefore time-ergodic. It need not be mixing. In particular the episode length is very large.

## 3. Power normalization and uniform error

For each fixed moment order, the ensemble means of powers of the velocity and any fixed number of its derivatives during the four transition time units are bounded by a polynomial in $N$, uniformly when the amplitude $H$ is bounded by a fixed power of $N$. This follows directly from at most $O(N)$ Fourier coefficients for $B$, finite Gaussian moments, the bounded resolvent, the lower cutoff 1 for the primitive, products of bounded degree and finitely many factors from derivatives. The same holds for the force by estimating the finite Fourier sums before and after projection. All these bounds are in the original units. Multiplication by $4e^{-N}$ makes any transition error smaller than every power of $N^{-1}$. For each fixed $p$ this is negligible relative to both terms of (4) throughout (2).

There is a positive $H$ with exact mean input 1. Indeed integrated power equals integrated loss because the endpoint velocities are zero. On the central plateau use the steady expression
$$
 (1-\rho)e_c+\rho(l_N H^4+h_N H^2).
$$
The true time mean differs from this by a superpolynomially small amount uniformly for $H$ between one half and twice the positive steady root. The steady expression at these endpoints tends to $1/16$ and 16, respectively. The true mean varies continuously there, so choose any root in that interval. It satisfies $\rho H^4\to1/l$ by the same equation. This establishes every claimed leading power and the signed coefficient from [the steady calculation](scope.md). On every cutoff $2\le K<N$ the time-stationary budget equates the mean incoming nonlinear transfer with loss below the cutoff. The plateau contributes $1+o(1)$ to this low loss and the full loss is 1. Thus the entire mean flux plateau persists, uniformly.

All moments here are taken under the stationary ensemble at each $N$. For fixed $N$ they can equally be obtained over infinite observation time by averaging independent complete episodes, since finite moments exist and incomplete endpoints have negligible weight. No approximation of such averages by an observation of duration uniform in $N$ is claimed.

## 4. Optional finite temporal dependence at each fixed scale separation

Even ergodicity with a nonmixing clock is unnecessary. Use instead a stationary marked Poisson process of rate $T_N^{-2}$ on the time line, independent of the spatial marks. Attach an independent list of $m_N=\lceil T_N^2\rceil$ episode marks to each Poisson point $s$. Within the gap to the next point $s'$ lay down complete consecutive episodes of length $T_N$ starting at $s$, stopping before crossing $s'$ or exceeding the list. Put zero velocity and forcing on the unused part of the gap. This prescription commutes with time translation and joins smoothly at rest. It defines the forcing in advance, with no adaptiveness requirement on a Poisson filtration.

The fields at $t$ depend only on the marked process within $[t-m_N T_N,t+T_N]$. An earlier point cannot cover $t$, and a later point cannot interrupt the trial episode containing $t$. Thus whole past and future fields at separation greater than $(m_N+1)T_N$ are independent. This range grows with $N$.

The probability of idle time is at most
$$
 \exp(-m_N/T_N) + 1-\exp(-1/T_N).
$$
Indeed absence of a preceding point within $m_NT_N$ or an arrival within the next $T_N$ covers every idle case. The occupied fraction is therefore $1-O(T_N^{-1})$. Conditional on occupancy the mark law is unchanged and the position in the episode is uniform because the selection uses only point times and retains whole intervals of identical length. For instance the mean occupation of any phase subset equals its length times the intensity of retained starts by translation invariance. The stationary averages in §3 acquire only the common occupied-fraction multiplier. The same continuous adjustment of $H$ normalizes them to exact unit input. This variant proves the same conclusions with finite temporal dependence at each fixed $N$, without a uniform mixing-time bound.

## Limits of interpretation

This upgrade removes reliance on disconnected invariant components of the time process. The large transfer still comes from rare, strongly nonlocal interactions in a specially chosen driving process that changes with $N$. The family is not a demonstration of the usual turbulent exponents under one fixed stochastic injection mechanism. The inverse range in (2) is a widening interior interval, and high-order prefactors are not uniform in $N$. The construction addresses what the stated spectral support, mean inverse flux, signed law and near similarity of the core alone imply.
