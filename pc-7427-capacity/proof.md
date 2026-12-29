# An operational reduction to finite linear programs for the unfiltered line

## 1. What is determined

For [PC-7427](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7427) fix the following physical channel for **both** directions. On the entire retarded-time axis run the Itô equation
$$
 dU=i(D U_{tt}-\gamma |U|^2U)\,dz+\sqrt v\, k*d\mathcal W_z,\qquad
 U(0)=f,\quad 0\le z\le1,\quad
 k(t)=\sin(\pi t)/(\pi t).
 \tag{1}
$$
Take fixed $D,\gamma,v,\sigma>0$. The complex circular white driver has unit covariance in distance and time. Only its noise is projected onto the band by $k$. There is zero spectral loss. The nonlinear flow propagates all generated frequencies. At duration $n$ the receiver observes
$$
 Y_j=\langle k(\cdot-j),U(1)\rangle+\sigma Z_j,\qquad 0\le j<n ,
 \tag{2}
$$
with independent standard circular complex detector noises independent of the field. The output law uses symmetric truncations and the solution in [the line construction](line.md), §§2–6. All $L^2(\mathbb R)$ launches supported in frequency on $[-\pi,\pi]$ qualify under $\mathbb E\|f\|_2^2\le nP$. Energy outside the record counts. One message drawn uniformly from a finite set and one observation vector are used per record. No feedback, observation of the driving noise or special peak constraint is available. Rates in this chapter use natural logs. A rate is achievable if codes for all sufficiently large integer durations have vanishing error and limit inferior of normalized log size at least that rate.

The case $D=\pi^{-2}$, $\gamma=1$ is the normalization used throughout [the line proof](line.md) and [the energy converse](converse.md). For arbitrary fixed positive coefficients put $x=t/\sqrt D$, $u=\sqrt{\gamma/2}\,U$. Then the drift is exactly (L2), the band in $x$ is fixed, the data operator bounds (L3) acquire fixed factors, and the mass in scaled units is $\gamma/(2\sqrt D)$ times the physical mass. All cutoff and derivative estimates there apply with changed constants. In (U3) the physical flux acquires a fixed factor $D$ and the physical noise mass drift is still $v$ per unit time. The projected estimates and all coding statements below use the original units.

**Theorem.** For every fixed finite $P>0$ the operational capacity of (1)–(2) satisfies
$$
 \boxed{\displaystyle C(P)=\lim_{k\to\infty}\ \liminf_{n\to\infty}
                \frac{\log L_n(1/k)}{n}.}                          \tag{3}
$$
Here $k$ in the limit is an integer at least two, unrelated to the sinc kernel. $L_n$ is a finite linear program constructed below from the physical parameters. All input coordinates, spatial truncations, propagation meshes, observation bins and probability tolerances are prescribed independently of any code or target rate. For computable parameters each program can have rational data. The optimization is over nonnegative arrays. It does not enumerate codes, their sizes or deterministic decoding partitions. It uses a fractional converse with a separate rounding proof producing ordinary codes.

More precisely write $M_n(e)$ for the largest size with **per-word** energy at most $nP$ and average error at most $e$, and put $r_n(e)=n^{-1}\log L_n(e)$. For sufficiently large $n$, uniformly in $0\le e<1-2/n$,
$$
 \frac{\log M_n(e)}n\ \le\ r_n(e+1/n)+\frac{\log A_n}n,\qquad
 \frac{\log M_n(e+2/n)}n\ \ge\ r_n(e)-\frac{\log(2n)}n,\qquad
 A_n=\max(1,n^{10}/\sigma^2).                                    \tag{4}
$$
In particular a feasible value $L$ gives an ordinary code of size at least $\max(1,\lfloor L/n\rfloor)$ at the stated increased error. Conversely every physical code of size $M$ produces a feasible value at least $M/A_n$ with the stated error slack. The loss in log size is $O(\log n)$ and the error allowance is additive. The argument below identifies mean power with per-word power in (3), and handles maximal error as well. At $P=0$ the capacity is zero.

Equation (3) is an asymptotic characterization. It gives no effective modulus for convergence to infinite-duration capacity, no claim that an ordinary limit at fixed nonzero error exists and no tight numerical evaluation of the optimum. For the alternate definition allowing reliable codes only on an unbounded subsequence, the corresponding characterization has $\limsup_n$ in place of $\liminf_n$. Equality of these two conventions is not assumed. The standalone numerical bounds for the normalized examples are in [the code calculation](coding.md) and [the energy converse](converse.md).

## 2. A single exceptional observation direction

Let $a_j=(-1)^j/\sqrt n$ and let $H_n$ give orthonormal coordinates of the orthogonal complement of $a$. A real Householder reflection sending $a$ to the last standard basis vector followed by deletion of that entry is one choice. Use $Y'=H_nY$, $Z_*=a^*Y$. The noise in $Z_*$ is independent of the noise in $Y'$. The reduction discards $Z_*$ temporarily, with a quantified cost in the converse.

Let $I_n=[-n^6,n+n^6]$. For any $\|f\|_2^2\le nP$, (U3) and the signed difference computation of §4 of [the energy converse](converse.md), now with **one** chunk of length $n$, imply
$$
 \left(\mathbb E_f\left\|H_n
       \big(\langle k(\cdot-j),\mathbf1_{I_n^c}U(1)\rangle\big)_{0\le j<n}
                       \right\|_2^2\right)^{1/2}
 \le C_P\sqrt n\, n\left(n^{-6}+\sqrt n\,n^{-9}\right)
 =O_P(n^{-9/2}).                                                 \tag{5}
$$
Indeed on each distant shell the subtraction of two signed rows gains a second power of distance. Removing the alternating direction implements subtraction of their signed mean. No decay or spectral density assumption on the stationary background at the band endpoints is made. By (U5),
$$
 \sup_{\|f\|^2\le nP}\mathbb E_f\|Y\|^2\le C_P n^5.               \tag{6}
$$
In particular the probability of $|Z_*|>n^5$ is $O_P(n^{-5})$. The use of this polynomial moment in the converse will cost only the single factor $A_n$.

## 3. The finite channel

The following large sizes simplify the estimates. They are far beyond practical computation. Take integer $n$ large and use
$$
 B=2^{n^2},\qquad N=2^{n^4},\qquad K=2^{n^5},\qquad
 h=2^{-n^6},\quad \Delta=2^{-n^6}.
$$
For finitely many small $n$ where the central patch fails to contain $I_n$ take an arbitrary one-input channel. Equivalently use a fixed computable rational lower bound on $\sqrt D$ to check the containment $n+n^6 < \sqrt D B/8$ conservatively. This convention does not affect any limit.

* The input alphabet consists of vectors $c$ indexed by integers $|j|\le K$, on the complex lattice $\Delta(\mathbb Z+i\mathbb Z)$ with $\sum |c_j|^2\le1$. The actual launch is $f_c(t)=\sqrt{nP}\sum c_j k(t-j)$. No additional energy is used in realizing these letters.
* On the auxiliary $x$-circle of circumference $B$, center zero, use the cutoff of §2 of [the line proof](line.md). Explicitly use a smooth step $s(r)$ from zero to one given by the normalized integral from $-1$ to $2r-1$ of $\exp(-1/(1-y^2))$ on $|y|<1$, continued by constants. Take $\chi_B=1-s(8|x|/B-1)$. Multiply both the initial data and the already colored driver by $\chi_B$. In the scaled equation the initial field is $\chi_B(x)\sqrt{\gamma/2}\, f_c(\sqrt D x)$. The driver columns are
$$
 Q_j(x)=\sqrt{\gamma v/2}\,\chi_B(x) k(\sqrt D x-j),\qquad j\in\mathbb Z .
$$
  The sinc translates are an orthonormal basis of the physical band, so independent circular Brownian motions in these columns give the prescribed noise on the patch before truncation.
* Let $P_N$ be orthogonal projection to the circle harmonics with indices $|m|\le N$ and $S(z)=\exp(i z\partial_x^2)$. Start with the projected launch and perform $h^{-1}$ steps. With $F(w)=|w|^2w$ use the exact projected trigonometric product,
$$
 w_{j+1}=S(h)\left(w_j-2ihP_N F(w_j)
                 +\sum_{|l|\le K}P_N Q_l \Delta W_{jl}\right).     \tag{7}
$$
  The increments are independent circular Gaussians of variance $h$. There is no identification of high frequency products with low frequency modes.
* Undo the change of units on the final circle field. Pair its restriction to $I_n$ with the $n$ physical sinc rows, apply $H_n$, and add independent complex detector noises of variance $\sigma^2$ in the $n-1$ coordinates. Partition the real and imaginary coordinates into cubes of side $n^{-5}$ in $[-n^5,n^5]^{2(n-1)}$, with one extra symbol for overflow. Boundaries may be assigned to either incident bin.
* Compute each finite row of bin probabilities to total variation error at most $n^{-4}$ by a rational probability vector. Denote the resulting table by $W_n(y|c)$. A terminating construction for each row is given in §5.

The procedure uses no nonlinear frequency cutoff in the physical channel. The truncations appear only in the auxiliary program.

## 4. Uniform comparison at the code size scale

We show that fixed preprocessing and postprocessing suffice. More precisely the maps are the following.

1. Map any launch of energy at most $nP$ to a letter $c$ by taking its sinc coordinates divided by $\sqrt{nP}$, truncating to $|j|\le K$ and rounding real and imaginary parts toward zero to the indicated lattice.
2. For the reverse direction use exactly $f_c$. In both directions keep the same physical noise laws.
3. From a nonoverflow finite symbol draw a uniform point in its cube, and on overflow draw any fixed probability law. Call this reconstruction $D_n$. Let $B_n$ be the physical binning operation on $Y'$.

With total variation defined as the supremum over events, uniformly over the whole energy ball, for all sufficiently large $n$ we have
$$
 \|\mathcal L_f(Y')-D_n W_n(\cdot|c)\|_{\rm TV}\le n^{-2},
 \qquad
 \|\mathcal L_{f_c}(B_nY')- W_n(\cdot|c)\|_{\rm TV}\le n^{-2}.
 \tag{8}
$$
The operator and row notation denotes randomization by the indicated kernel. The high-dimensional approximation is made *before* any choice of a favorite ensemble.

### 4.1. The patch, tails and high derivatives

Use a common full driver on the line and in the cutoff experiment with the unrounded launch. By (U2), since $\log B=n^2\log 2$ and $M\le nP$, their fields on $I_n$ differ in root mean square $L^2$ by at most $C_P(1+n^6)^{1/2}B^{-3}$. Constants denoted by $C_P$ can also depend on the fixed channel. The notation $O_P$ in the deterministic estimates denotes this dependence. Use (5) for the observation outside $I_n$.

Write $u$ for the *exact* cutoff solution in scaled variables. From (L5), (L7), with the uniformity in §2 of the energy converse, there is a fixed $C$ such that outside probability $O_P(B^{-10})$,
$$
   \sup_{z\le1}\|u(z)\|_\infty\le C n^{6/5},
   \qquad \sup_{z\le1}\|u(z)\|_{H^1}\le B^C .                    \tag{9}
$$
The two very different bounds in (9) have different purposes. Only the **first** enters the exponent of Gronwall. The second gives
$$
 \sup_z\|(1-P_N)u(z)\|_2\le B^{C+1}/N,\qquad
 \sup_z\|(1-P_N)u(z)\|_\infty\le C B^{C+1}/\sqrt N .
$$
The first follows by Parseval, the second by Fourier Cauchy–Schwarz summing the reciprocal squared frequencies in the tail and including the factor $B^{-1/2}$ of the basis.

For $|x|\le B/2$, $\sum_{|j|>K}|k(\sqrt D x-j)|^2\le C/K$ once $K\gg B$. Thus the initial $L^2$ error between $P_Nu(0)$ and $w_0$ is at most
$$
 C_P\sqrt n\,\big(\sqrt{B/K}+\sqrt{2K+1}\,\Delta\big).
$$
The rounding part uses orthonormality on the line. The discarded noise columns have squared Hilbert–Schmidt norm at most $CB/K$. The norm squared of all columns is at most $CB$. The use of the band **before** multiplying by the cutoff is essential to both comparisons.

### 4.2. The time recurrence

Let $z_j=jh$, $j(s)=\lfloor s/h\rfloor$ for $s<1$ and $\Omega=(2\pi N/B)^2$. Compare $S(-z_j) P_Nu(z_j)$ and $S(-z_j)w_j$ using Duhamel's identity. On the retained modes the variation of $S(-s)$ on one step has norm at most $\Omega h$. The cumulative stochastic error in this representation is a martingale sampled at grid points. Its expected squared maximum is bounded by
$$
             C B\left(\Omega^2 h^2+K^{-1}\right).                 \tag{10}
$$
Indeed use the Itô isometry and the maximal inequality for the omitted columns and for the frozen rotation of retained columns. Summing the *absolute values* of noise increments would fail here.

On the event (9), $\|F(u)\|_2\le B^{C'}$ for a fixed $C'$. Integrating the projected mild equation from $z_{j(s)}$ to $s$ gives
$$
 \int_0^1\|P_Nu(s)-P_Nu(z_{j(s)})\|_2\,ds
 \le C B^{C'}(1+\Omega)h+R_h,\quad
 \mathbb E R_h\le C\sqrt{Bh}.
$$
Here $R_h$ is the integral of the norms of the stochastic convolutions started separately on each step. The expectation estimate holds unconditionally by the isometry. By Markov and (10) we may require $R_h$ and the maximum stochastic error to be at most $N^{-2}$ at cost $o(n^{-10})$ in probability. In particular $N^4 B(\Omega^2h^2+K^{-1})$ and $N^2\sqrt{Bh}$ decay faster than any inverse power of $n$.

Let $e_j=\|P_Nu(z_j)-w_j\|_2$. As long as $e_j\le N^{-2/3}$ the Fourier inequality
$\|P_Nu(z_j)-w_j\|_\infty\le\sqrt{(2N+1)/B}\,e_j$
and the high frequency estimate give $\|w_j\|_\infty\le C'n^{6/5}$. For the integral of the cubic difference use its $L^2$ Lipschitz bound on this supremum ball, multiplying
$$
 \|(1-P_N)u(s)\|_2+
 \|P_Nu(s)-P_Nu(z_{j(s)})\|_2+ e_{j(s)}
$$
by $C'n^{12/5}$. Freezing the rotation on the cubic contributes at most $C B^{C'}\Omega h$ after summation over the whole interval. Up to and including a possible first crossing,
$$
 e_j\le N^{-1+o(1)} +C'n^{12/5} h\sum_{i<j} e_i .
$$
In fact the first term bounds the initial error, both stochastic errors, the tail and the time integral above, using $\log B=O(n^2)$ and $\log N=n^4\log 2$. The discrete Gronwall factor is at most $\exp(C'n^{12/5})=N^{o(1)}$. This excludes a crossing for large $n$ and gives a full terminal $L^2$ error at most $N^{-3/4}$ after adding back the tail. The comparison needs no bound on a numerical trajectory after a bad event.

### 4.3. Detection and binning

Rescaling, restriction to $I_n$, orthonormal sampling and $H_n$ together have bounded $L^2$ operator norm. On the exceptional events charge one in total variation. Elsewhere use the Gaussian shift bound $\mathrm{TV}\le \min(1,\|\delta\|_2/\sigma)$ for a complex mean shift $\delta$, by the Gaussian relative entropy and Pinsker. Averaging over the coupling and using (5) and the preceding estimates gives $O_P(n^{-9/2})+o(n^{-4})$ total variation error between the true projected observation and the noisy continuous observation of the scheme.

For the true projected observation the overflow probability is $O_P(n^{-5})$ by (6). Binning a smooth density and spreading it uniformly back over each cube costs in $L^1$ at most the side times the sum of the $L^1$ norms of its first partial derivatives on the nonoverflow region. This follows from the one-dimensional integral of differences within each bin, applied one coordinate at a time since the averaging operators contract $L^1$. For a mixture of translates of independent detector Gaussians each derivative has $L^1$ norm at most $C/\sigma$. Thus reconstruction of the true projected observation costs $O_P(n^{-4})$ in total variation, including the overflow. Bin the coupled laws, use contraction, add the rationalization error and apply the triangle inequality. This proves (8).

## 5. Finite rational tables

Here is one explicit termination argument. It places no useful bound on running time. The number of input rows is at most $(1+2/\Delta)^{2(2K+1)}$ and the number of columns at most $(2n^{10})^{2(n-1)}+1$. For each row, represent the increments in (7) by a finite vector of independent real standard Gaussians. Truncate it to a rational box of sufficiently large radius using the sum of variances and Markov with error less than $n^{-4}/8$. All Fourier coefficients, kernel pairings, rotations and scaled coefficients are computable at fixed parameters. For example the cutoff profile is given by an integral of a smooth function with computable derivative bounds, and the apparent sinc singularities are removable by its power series or Fourier integral.

On the compact increment box (7) is a finite polynomial recurrence in real coordinates with computable coefficients. A rational upper bound for its final mean map's Lipschitz constant is obtained by replacing coefficients and coordinates by upper bounds on their moduli and propagating the derivative bounds by the product rule. Subdivide the box so the variation in the detector mean within each cell, plus error in computing a center, is less than $\sigma n^{-4}/8$. The shift bound used above controls the total variation loss. Use products of real Gaussian interval probabilities for cell weights and conditional output probabilities at these centers. They are computable by bounded quadrature and Gaussian tails. Put the truncated weight into overflow. Compute the resulting row to total absolute error less than $n^{-4}/8$, for example by dividing the error budget by the finite number of operations with interval arithmetic. Clipping negative entries to zero and renormalizing the rational row at most doubles that last absolute error. This suffices. One may always take the first dyadic refinement satisfying each strict certified tolerance. The input set itself is decided by rational arithmetic even when $P$ is irrational. No equality comparison on unknown real probabilities is required.

## 6. The common optimization

For $0\le e<1$ maximize $L=\sum_c u_c$ subject to
$$
 \begin{aligned}
 &u_c\ge0,\quad 0\le R_{cy}\le u_c,\qquad
           \sum_c R_{cy}\le1\quad\text{for each }y,\\
 &\sum_{c,y} W_n(y|c)R_{cy}\ge(1-e)\sum_c u_c .
 \end{aligned}                                                     \tag{11}
$$
Let $L_n(e)$ be the optimum. It lies between one and the number of output symbols divided by $1-e$. The feasible set is compact. This is the inequality form of the test formulation of the non-signalling linear program of [Matthews](https://arxiv.org/abs/1109.5417), with size as objective. For $L\ge1$ one can fill any column slack up to one without violating any caps. For the connection with ordinary codes see also [Barman and Fawzi](https://arxiv.org/abs/1508.04095). We give the complete conversion needed here. No non-signalling resource is supplied to the physical terminals.

**Converse.** Fix any per-word physical code of size $M_0$ and error $e$. For a decoder with decision probabilities $d_i(y',z)$ for message $i$, form scores
$$
 T_i(y')=\min\left(1,\frac1{\pi\sigma^2}
                     \int_{|z|\le n^5} d_i(y',z)\,d^2z\right).
$$
For every input, even conditioned on $Y'$, the density of $Z_*$ is bounded by $1/(\pi\sigma^2)$, by independence of the omitted detector noise. Thus each score dominates the conditional correct probability with the omitted coordinate inside the indicated disk. Their sum is at most $A_n$ pointwise. By (6) the loss from the disk is $O_P(n^{-5})$. Average the scores over $D_n$ at each finite symbol $y$ to get $t_i(y)$. By (8), under the row for the rounded input of each message the expected score is at least that message's original success probability minus $O_P(n^{-5})+n^{-2}$. Group messages rounding to the same $c$. Set $u_c$ equal to the group size divided by $A_n$ and $R_{cy}$ equal to the sum of their scores $t_i(y)$ divided by $A_n$. These arrays satisfy (11) with error $e+1/n$ and value $M_0/A_n$. Randomized per-word encoders can be fixed by averaging, or grouped by splitting their weights over the corresponding rounded letters. This proves the first inequality of (4).

**Ordinary code.** For feasible arrays of value $L\ge n$, draw $K_0=\lfloor L/n\rfloor$ letters independently from $u_c/L$. For each chosen letter use test $R_{cy}/u_c$, skipping zero-weight letters. On a given output the decoder selects the first test that accepts, using internal randomness. In the random ensemble the true test fails with probability at most $e$. For any other draw, independent of the output under the chosen message, its acceptance probability conditional on the output is at most $1/L$. By a union bound the average error is at most $e+(K_0-1)/L$. Fix an ordinary deterministic code and decoder by averaging. Use the corresponding physical launches and bin the actual projected observations. Inequality (8) adds at most $n^{-2}$. With a single message when $L<n$, this proves the second inequality of (4). While drawings can repeat a letter, the final encoder is a map from messages with the stated average error. For vanishing error one may expurgate all messages of error above its square root. The remaining error is maximal, and repeated identical launch laws cannot both have success greater than one half.

## 7. Power convention and coincident limits

The limit over $k$ exists by monotonicity of (11). For per-word power, any reliable sequence eventually has error plus $1/n$ below any fixed $1/k$. The first half of (4) bounds its rate by the right-hand side of (3). Conversely, take a rate strictly below that side. For each fixed $k$ all sufficiently large $n$ have $r_n(1/k)$ above that rate by a fixed positive margin. Use increasing duration thresholds to let $k$ tend to infinity sufficiently slowly. The second half of (4) constructs codes at the desired rate with vanishing error. The case of zero capacity requires only the one-message code. The finiteness bound (U1) applies. The same arguments using infinitely many durations give the subsequence assertion.

To see why arbitrary **mean** energy permits no larger rate, take a sequence of average-error codes with expected energy at most $nP$. Fix $\delta>0$. For stochastic encoders, draw one launch per message. Markov's inequality gives probability at least $\delta/(1+\delta)$ for average energy at most $(1+\delta)nP$. Within this event choose a realization with average error at most $(1+\delta)/\delta$ times the original error, by averaging. The argument also permits fixing any input-independent shared random seed. At least $\delta/(1+2\delta)$ of the messages now have energy at most $(1+2\delta)nP$. Keep these. Average error still tends to zero. For the longer duration $m$ use $n=\lfloor m/(1+2\delta)\rfloor$, the identical waveforms and just the first $n$ receiver slots. This is exact because the physical equation, launch energy and the law of the first slots do not change with the record length. Each retained message has energy at most $mP$. The rate loss is at most the factor $1+2\delta$ asymptotically. Let $\delta$ decrease to zero. For a subsequence one uses $m=\lceil(1+2\delta)n\rceil$ instead. This step would require new justification for an experiment with a compulsory reset or periodic boundary at the end of each block.

## 8. Meaning of this result

The program gives a finite-block pair of inequalities with a small horizontal shift in error and vanishing vertical rate loss. For the specified channel it gives identical asymptotic achievable and converse expressions without a peak restriction. No typical-input hypothesis enters that equality. The explicit sizes in §3 make the resulting computation prohibitive. A finite prefix of the programs alone need not locate the infinite-duration answer to a prescribed tolerance. In particular (3) is weaker in computational effectivity than bounds with an explicit large-block stopping rule. The result leaves open such a rule, close numerical capacity values, and model changes including spectrally white noise on the full unbounded band, focusing dynamics or ideal detection.
