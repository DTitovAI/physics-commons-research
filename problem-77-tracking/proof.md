# A cube of tracer velocities and bounded tracking in the 1:1:1 ABC flow

Denis Titov · Independent researcher · AI-assisted manuscript for mathematical review

## 1. Results

Use the steady equal-amplitude ABC field on the three-torus in [Problem 77](https://openrsi.foundation/openrsi-physics/#task-frontier-abc-chaotic-transport). In radians it is
$$
 \dot x=(\sin x_3+\cos x_2,\ \sin x_1+\cos x_3,\ \sin x_2+\cos x_1).
$$
Write $X=x/(2\pi)$ for a lift in **turns**, and use the maximum norm throughout. Time is unchanged. There is a number $15.827<T<15.829$ for which the following hold.

* **Tracking.** For every $0\le r<1/T$ there is a finite $C(r)$ such that every path $z:\mathbb R\to\mathbb R^3$ of Lipschitz constant at most $r$ is tracked by a single lifted orbit, $\sup_t|X(t)-z(t)|_\infty\le C(r)$. No control term is applied.
* **Rotation.** Every vector of the closed cube $[-1/T,1/T]^3$ is the limiting velocity of a single forward trajectory. In particular the cube $[-0.06317,0.06317]^3$ lies strictly inside. This is an inclusion without an optimality claim.
* **Periods.** For each integer triple $k$ a periodic tracer has winding $k$ over a period of duration at most $T|k|_\infty+5500$. This period need not be primitive. The zero class also has a nonconstant representative.
* **Chaos without escape.** On some compact invariant subset of the lift in $\mathbb R^3$, the time-one entropy exceeds $0.0134$ in natural units. The bound holds on its projection to the torus too. See [the counting proof](entropy.md).

The previous [binary construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/292) gives a planar triangle, an unrestricted entropy bound and a first-return conjugacy. The new proof uses three marked passages with changes of orientation. It does not count these marks as first returns. The new entropy statement imposes confinement, and the earlier unrestricted bound is larger. No statistical assertion about volume-typical tracers follows. See also [exponential counts under route and winding constraints](abundance.md) and [persistence under autonomous perturbations](robustness.md).

## 2. A verified system of charts

A base chart $C$ is an affine embedding of a closed square $[-1,1]^2$ with coordinates $(p,q)$ into the lift. In turns the three terminal charts are exactly $LC, AC, BC$ with
$$
 L(X)=X+(1,1,1),\qquad
 A(X)=(X_2,X_1,-X_3)+(41,31,1)/4,\qquad
 B(X)=(-X_2,X_1,X_3)+(1,57,39)/4 .
$$
All three are time-preserving symmetries by substitution in the sine and cosine field. Words act by composition in printed order, so after $A$ the entire next $B$ passage is transformed by $A$ and ends at $ABC$ where the last $C$ denotes the chart. The linear parts are signed permutations. The full data and integer verifier are described in [certification](certification.md).

There are respectively 30, 274, 436 elementary flights. In each flight every point of the source square hits the **plane** of the target in a specified time window. Write the landing coordinates as $(f,g)$ and the duration as $\tau$. They are smooth on the square. Each index has one fixed sign $\epsilon$ with
$$
 \epsilon f_p-|f_q|-|f(0,0)|>1.01,\qquad
 |g_p|+|g_q|+|g(0,0)|<0.992,\qquad
 |\tau_p|+|\tau_q|<1/40000.                                      \tag{1}
$$
The total times of whole passages are respectively in $(15.827,15.829)$, $(142,143)$, $(226,227)$. For trajectories staying in all listed charts, the allowed initial $p$ ranges are contained in $(-.12,.12)$, $(.48,.50)$, $(.31,.34)$, respectively. The base plane is transverse throughout a radian cube of radius $0.1$ about its center. Its whole chart lies within $10^{-4}$ radians of that center.

## 3. Matching and time errors

For any bi-infinite sequence of letters use the transformed charts, with the identity at one mark. To go backwards, compose with inverse symmetries. Every such sequence has a unique realization **with these marks** in the squares. Indeed (1) gives opposite strict exit inequalities for $f$ at $p=\pm1$ by integrating along radial segments, and $|g|<1$ throughout. Given a desired next coordinate $p'$ and current $q$, solve $f(p,q)=p'$ uniquely for $p=P(p',q)$. The absolute row sum of the derivative of $P$ is $(1+|f_q|)/|f_p|<1$. The maximum of this ratio over the finite list of compact squares is strictly below one. On bounded sequences in the closed squares use the simultaneous updates
$$
 p_i\leftarrow P_i(p_{i+1},q_i),\qquad q_i\leftarrow g_{i-1}(p_{i-1},q_{i-1}).
$$
This is a contraction in the supremum metric. The fixed point gives genuine consecutive ODE arcs, extending to all times because durations are bounded away from zero. If the letters repeat periodically, the marked coordinates repeat by uniqueness. In particular the all-$L$ orbit takes time $T$ per loop.

Here is a bound on the effect of any change outside a common block of $m$ elementary flights. Compare coordinates in the two copies, and set $d_i=\max(|\Delta p_i|,|\Delta q_i|)$. Where the first difference dominates, (1) and integration on the segment give $|\Delta p_{i+1}|\ge1.01d_i$ and $|\Delta q_{i+1}|\le.992d_i$. Thus this alternative persists forward. If the second difference dominates strictly, all earlier differences have the same property and it contracts forward by at least the stated factor up to that index. Hence
$$
 d_i\le2\max(.995^i,.995^{m-i}),\qquad
 |\Delta\text{(total time)}|\le\frac{4}{40000(1-.995)}=0.02 .      \tag{2}
$$
This bound is independent of block length. In particular a run of $n$ letters $L$ takes $nT$ up to 0.02, even when preceded and followed by switches.

## 4. An eight-direction circuit

The word $W=ABBBABBB$ has identity linear part and translation $(0,-13,0)$. Just before its eight letters, the current linear parts send $(1,1,1)$ to the following vectors in order
$$
 +++,\ ++-,\ +--,\ ---,\ -+-,\ -++,\ --+,\ +-+ .
$$
The signs denote unit entries. Insert runs of $L$ at these eight places. With exactly $N$ loops in total, the added translation can be any $s\in[-N,N]^3$ with all components congruent to $N$ modulo two. Choose $(N+s_i)/2$ of the $N$ signs positive in coordinate $i$ independently, then sort the triples into their eight runs. The resulting time differs from $NT$ by at most $2\cdot143+6\cdot227+8\cdot0.02<1650$. In fact the excess is positive. [Exact arithmetic checks](audit.py) include these affine products.

For integer winding $k$, prepend a subset of the words $ABAB,BABA,BBBB$. Their respective translations are $(49,0,0),(0,49,0),(0,0,39)$ and all three have identity linear part. Choose them to make the three residual components even after also subtracting $(0,-13,0)$. Let $N$ be the maximum absolute residual, so $N$ is even and $N\le |k|_\infty+62$. The resulting word translates by $k$. Repeat it in both directions. The time is at most
$$
 T|k|_\infty +62\cdot15.829+1650+12\cdot227 <T|k|_\infty+5500 .
$$
The base transversality rules out an equilibrium.

## 5. Bounded tracking

Take $N$ so large that $rNT+136<N$. A block will consist of one circuit with $N$ inserted loops. Place an integer translate of the chart center within one turn of $z(0)$. For a constructed prefix let $Y$ be its exact terminal chart center and take $t_*$ to be its duration in any bi-infinite completion. Every eventual duration of this prefix differs by at most 0.02. Assume $|Y-z(t_*)|_\infty\le120$, true initially.

Round $z(t_*+NT)-Y$ to the nearest feasible translation $(0,-13,0)+s$ of the next block, coordinate by coordinate. The margin above prevents clipping. Rounding then costs at most one turn. In any completion the new end time differs from $t_*+NT$ by at most $1650.02$. The center error is at most $1+r\,1650.02<120$, proving the induction. The arbitrary completions matter only to the construction of the word. The infinite word itself has an actual realization by Section 3. At intermediate times the error is bounded, for example by
$$
 C(r)=122+(1/\pi+r)(15.829N+1650)
$$
using the component speed bound $1/\pi$ in turns. Start instead at time $-j$ with the corresponding integer translate. All the resulting positions at time zero lie in a fixed compact cube around $z(0)$. A convergent subsequence and continuous dependence on each compact time interval give the two-sided conclusion.

For an interior rotation vector use a straight target. For a boundary vector $v$, take successive circuits with $N=j$ for $j=1,2,\ldots$ and round $jTv$ to feasible sign sums without the circuit translation. This costs at most one in each coordinate. At the end of $J$ blocks the total displacement is $Tv\,J(J+1)/2+O(J)$ and total time is $T J(J+1)/2+O(J)$. The possible unfinished block is negligible by the speed bound. This proves the closed-cube assertion for actual trajectories.
