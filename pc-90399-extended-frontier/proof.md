# Three further tradeoffs and eight fixed-resolution improvements for slice-selective spin pulses

Denis Titov · Independent researcher

The [PC-90399 task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90399) asks for one admissible pulse beating at least one v1.1 reference by a specified amount. All eleven delivered files pass that criterion. The first eight JSON files below each improve the reference with the **same** target, duration $T$ and slice count $N$. Each row improves energy by more than 0.1. Values in the table are rounded. The certificates use the files themselves.

| Pulse | T | N | Reference E | New E | Reduction |
|---|---:|---:|---:|---:|---:|
| [rx90](rx90_T30_opt.json) | 30 | 128 | 17.316782 | 15.704738 | 9.31% |
| [rx90](rx90_T31_opt.json) | 31 | 128 | 15.887860 | 15.412252 | 2.99% |
| [rx90](rx90_T38_opt.json) | 38 | 160 | 15.178511 | 14.659187 | 3.42% |
| [rx90](rx90_T44_opt.json) | 44 | 160 | 13.282678 | 12.850053 | 3.26% |
| [rx180](rx180_T34_opt.json) | 34 | 160 | 16.135333 | 15.862882 | 1.69% |
| [rx180](rx180_T36_opt.json) | 36 | 160 | 15.755871 | 14.626734 | 7.17% |
| [rx180](rx180_T40_opt.json) | 40 | 160 | 15.638937 | 12.313739 | 21.26% |
| [rx180](rx180_T42_opt.json) | 42 | 160 | 12.619626 | 12.276872 | 2.72% |

## Three further points

After finding the eight matched improvements, I compared with [issue 3569](https://github.com/OpenRSI-Foundation/physics-commons/issues/3569). That submission already handles the v1.1 question. Its authors obtained shorter times than the first table. I then used three of the matched pulses to search for additional tradeoffs.

| Pulse | T | N | Compared v1.1 T | New E | Energy saved vs v1.1 |
|---|---:|---:|---:|---:|---:|
| [rx90](rx90_T29.375_opt.json) | 29.375 | 292 | 30 | 17.133016651 | 0.183765 |
| [rx180](rx180_T33.25_opt.json) | 33.25 | 352 | 34 | 15.981021469 | 0.154312 |
| [rx180](rx180_T42N512_opt.json) | 42 | 512 | 42 | 11.979488274 | 0.640138 |

Among the eight [published comparison pulses](https://github.com/hmyuuu/OP/tree/7b4e85fa7b02f749cbf7d56aa8266948f8b33d4b/problems/PC-090399-su2-slice-selective-pulses), minimum durations are 29.5 and 33.5. The two new short pulses are faster by 0.125 and 0.25 at higher energy. At the same duration budget $T\le42$ for rx180, the smallest previous energy in that set is exactly $54405834220154065/4503599627370496$ at $T=39.5$. The last row saves more than 0.10103 and takes 2.5 units longer. All three are nondominated within the union of these tables, the v1.1 rows and those eight comparison points for the corresponding target. The official improvement margins are applied to **v1.1**. None of the three is claimed to dominate a point of issue 3569 in both coordinates.

These are feasible improvements. Global optimality of any row is unknown. The initial waveforms, reference values and physical conventions are due to [Jiachen Tu, v1.1](https://github.com/JiachenTu/physics-commons-su2-slice-selective/tree/42238be85a8a09bf992f4ee2364ffdc8175ff077). I reoptimized the waveform samples. The inputs and changes are credited in the [source comparison](review.md).

## Search

The two control components are even about the center in all eight reference files. Retain this symmetry, fix the zero end slices and optimize the remaining $N-2$ real parameters. For each candidate, form quaternion factors

$$
 P_j=(\cos(a r_j),\ \sin(a r_j)\,\mathbf v_j/r_j),\qquad
 \mathbf v_j=(\lambda x_j,\lambda y_j,\Delta),\quad r_j=|\mathbf v_j|,\quad a=T/(2N)
$$

with the continuous value at zero. The propagator is $P_{N-1}\cdots P_0$. These are the Pauli conventions $U=q_0 I-i\,\mathbf q\cdot\boldsymbol\sigma$. A forward pass stores every prefix. A backward pass differentiates the objective at that parameter point with respect to each factor. For a prefix $B$ and outgoing gradient $D$, the gradient for the factor in $P_jB$ is $D\bar B$, and the incoming gradient is $\bar P_jD$. Sum the contributions from paired slices.

At fixed $T$, minimize the quadratic energy subject to amplitude and sampled fidelity constraints. Alternate sequential quadratic programming with insertion of newly detected low points across the passband and the outer band. The matched search targets a 0.00015 buffer on both fidelity requirements. The three additional runs interpolate the matched rx90 at 30 and rx180 at 40 and 42, respectively, to new slice centers. Each round now refines local minima continuously in both box coordinates before adding constraints. Nominal buffers for the three runs are 0.000011, 0.000027 and 0.0000045. A termination message or grid minimum is only a search diagnostic. The accepted witnesses are the fixed files above.

## Replaying the required test

The [original checker](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py) was run with both the pinned spec and the pinned frontier on each file. Its [eleven verdicts](check_output.txt) include the full set of improved reference points for each pulse. This is the test specified in the question. It uses floating point with a safety allowance. The next proof is a separate check using ball arithmetic.

## A continuum bound independent of the search and the reference checker

Treat the decimal numbers in each JSON file as rational. [check.py](check.py) checks the length, symmetry, zero ends, peak, squared slew, energy and matched reference improvement by rational arithmetic. For clarity, the program compares the energy with the reference summary. The original checker also uses that summary.

**Symmetry.** The reflection $(q_0,q_1,q_2,q_3)\mapsto(q_0,q_1,q_2,-q_3)$ is an anti-automorphism of quaternion multiplication. It sends every slice at $\Delta$ to that at $-\Delta$. Reversing the list leaves a palindrome unchanged, so both fidelities are even in detuning. For the positive half it suffices to bound the signed target projection in absolute value on the passband and the vector $(q_1,q_2)$ in Euclidean norm on the stopband. Unitarity gives $F_z^2=1-q_1^2-q_2^2$.

**Interpolation error.** For either parameter on the real axis freeze the other one. The operator norm of the derivative of the Hamiltonian is at most $1/2$ by the peak condition. Differentiating the ordered propagator $m$ times inserts $m$ such derivatives between unitary segments. There are $m!$ identical ordered integrals over a simplex of volume $T^m/m!$. Thus the norm is at most $(T/2)^m$. A real quaternion represented as a two-by-two spin matrix has operator norm equal to its Euclidean norm. Projection onto either output is contractive. These bounds also hold for each scalar projection onto a unit vector in the output space.

For degree $D=16$ use $D+1$ equally spaced nodes including endpoints on an interval of length $w$. In grid coordinates $s\in[j,j+1]$ the product of all node distances is at most $(j+1)!(D-j)!\le D!$. This also holds with one distance omitted, since each individual upper bound used in that product is at least one. Thus the Lagrange remainder is at most

$$
 R(w)=\frac{1}{D+1}\left(\frac{Tw}{2D}\right)^{D+1}.
$$

For a vector apply the scalar remainder in the direction of its error. The Lagrange basis polynomial at node $i$ has absolute value at most $\binom{D}{i}$, so the interpolation operator norm is at most $2^D$. On a rectangle of widths $w,e$, split the error of the tensor operator as $(I-I_\Delta)+I_\Delta(I-I_\lambda)$. The total error is at most $R(w)+2^D R(e)$.

**Enclosure.** Halve $[0,0.55]$, split $[1.30,3.20]$ into seven equal pieces and halve $[0.85,1.15]$ on both bands. The error per rectangle is below $10^{-7}$ even for $T=44$. At the tensor nodes the program propagates balls at 384-bit precision using Arb. The first slice at zero detuning is handled as the identity because its field is zero. All other divisions by a norm are checked. The inverse Bernstein evaluation matrix on equally spaced nodes is formed over the rationals, then applied with enclosing arithmetic in both dimensions. The tensor polynomial takes values in the convex hull of its coefficients.

Let $(P,S)=(0.99704,0.99504)$ for the first eight files and $(0.997002,0.995002)$ for the three additional ones. For a passband patch the coefficients must all exceed $P$ plus the error, or all be below its negative. For a stopband patch every vector coefficient must have norm below $\sqrt{1-S^2}$ minus the error. Inconclusive rectangles are subdivided by exact polynomial restriction with enclosing matrix products. The original rectangle's error allowance is retained. Failure to resolve a leaf raises an error. The [completed checks](checks.txt) therefore certify $F_{\rm gate}\ge P$ and $F_z\ge S$ for all eleven files over the full closed boxes.
