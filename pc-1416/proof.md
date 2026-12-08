# A one-site computational readout with a diffusive worst-case time under clock noise

Denis Titov · PC-1416 · Constructive result for a specified family

## Statement

For an arbitrary quantum circuit, construct a geometrically local two-dimensional open simulator. The nominal Hamiltonian is static. The measured operator is twice the occupation of **one output spin**. For the compiled path of $N$ positions, its expectation after time
$$
 O\!\left(N^2[1+\log(1/\epsilon)]\right)
$$
is within $\epsilon$ of the circuit acceptance probability. This holds uniformly over the clock imperfections specified below, even when their amplitudes stay fixed with increasing $N$ and their time dependence is unknown. At constant accuracy the exponent two is necessary for this padded readout in the worst case. The bound concerns evolution time per run.

Thus even a fixed-precision, single-site prediction in this family is BQP-hard under polynomial-time reductions. This is worst-case complexity conditional on the usual separation for a classical obstruction. The allowed imperfections have structure. In particular, constant-rate uncontrolled decoherence on the logical data is outside the result.

## 1. Static simulator, readout and errors

Compile to one- and two-spin gates $U_1,\ldots,U_M$ starting from a product state. The last gate copies the answer in the computational basis by CNOT to a fresh spin initialized to zero. That spin is untouched beforehand. Use $N=2M$ clock sites indexed by $0,\ldots,N-1$, with identity gates on edges after $M$. Position $j$ means $j$ gates have been applied. Write $p$ for the acceptance probability.

Put a spin with excitation projector $n_j$ at each clock site, with exactly one initial excitation at 0. With $\hbar=1$, use
$$
 H(s)=\sum_j v_j(s)n_j+
 \sum_{j=0}^{N-2}\left[J_j(s)\sigma^+_{j+1}\sigma^-_j\otimes U_{j+1}
 +\mathrm{h.c.}\right],\qquad
 L_j(s)=\sqrt{\gamma_j(s)}\,n_j .
$$
Use the standard Lindblad term $L\rho L^\dagger-\{L^\dagger L,\rho\}/2$. The nominal instance can use $J_j=1,v_j=0,\gamma_j=1$. Perturbations are measurable functions with
$$
 |v_j|\le V,\quad v_j\in\mathbb R,\quad |J_j|\le J,\qquad
 0<\gamma_-\le\gamma_j\le\gamma_+ .
$$
In fixed time units, require on every integer window $k$ and every edge
$$
 \left|\int_0^1 w(s)J_j(k+s)\,ds\right|\ge a>0,\qquad w(s)=6s(1-s).
 \tag{1}
$$
Positive real hoppings in $[a,J]$ suffice. All constants are independent of $N$. This allows bounded detunings, inhomogeneous and fluctuating dephasing, and hopping variations or interruptions subject to (1). No feedback on the unknown quantum state is used.

**Geometry.** First compile the circuit on a line of $m$ data spins, inserting nearest-neighbor swaps. For each of the resulting $G$ local gate steps use a fresh row of $m$ data sites directly below the preceding row. Sweep a clock path along the current row, alternating direction on successive rows. At the first site of the prescribed gate encountered by the sweep, apply it to the still untransferred input(s). Swap each visited site down to its fresh location after its gate slot. A gate touching two adjacent sites has already run when its second site is transferred. Unused slots and turns are identities. Put the final copy at the end on a separate adjacent output spin and continue the padding into unused space. Constant-size cells fit the clock slots and the data. Each term uses at most four spins in a bounded diameter and every site is in a bounded number of terms. The length and space are $O(m(G+1))$ with this compilation. There is no active gate scheduling during the run. This is a circuit-programmed model with local multisite interactions, not a claim of an existing hardware implementation.

**Reduction.** In the one-excitation sector define
$$
 W_j=U_j\cdots U_1,\quad W_0=I,\quad
 W=\sum_j |j\rangle\langle j|\otimes W_j .
$$
Conjugation by $W^\dagger$ removes all gates from the Hamiltonian and fixes the jumps. Hence the transformed state factors as a clock density matrix $\rho$ times the initial data state. In particular backward steps undo forward steps, and the bath has no channel resolving different logical branches at the same position. The expectation of $O=2|1\rangle\langle1|_{\rm out}$ is exactly
$$
 \langle O\rangle_s=2p\sum_{j=M}^{N-1}\rho_{jj}(s).
 \tag{2}
$$
No clock readout or postselection is required. A uniform population makes this equal to $p$. The full simulator need not have a unique stationary state.

## 2. A one-window inequality

The clock Hamiltonian $h(s)$ is tridiagonal, with $\|h\|\le B=V+2J$. Write $d$ for the vector of diagonal entries, $y$ for the off-diagonal matrix, and use Euclidean or Hilbert–Schmidt norms, respectively. Define $(\nabla d)_j=d_j-d_{j+1}$. On one window suppress the time shift by $k$, and put $I_k=\int_0^1\|y(s)\|_2^2\,ds$. Off-diagonal entries have damping rates $(\gamma_i+\gamma_j)/2$.

The equations and the commutator norm bound give, almost everywhere,
$$
 \|\dot d\|_2\le2B\|y\|_2,\qquad
 \dot y_{j+1,j}=-iJ_j(\nabla d)_j+r_j,\qquad
 \|r\|_2\le(2B+\gamma_+)\|y\|_2 .
$$
For any reference point $s_*$ within the window, multiply the second equation by $w$ and integrate by parts. The derivative contributes at most $\|w'\|_2\sqrt{I_k}$ and the remainder at most $(2B+\gamma_+)\|w\|_2\sqrt{I_k}$. Replacing $d(s)$ by $d(s_*)$ costs at most $4JB\sqrt{I_k}$ since $\|\nabla\|\le2$, $\int w=1$ and $\sup_s\|d(s)-d(s_*)\|_2\le2B\sqrt{I_k}$. Apply (1) componentwise to the remaining fixed vector. Thus throughout the window,
$$
 \|\nabla d(s_*)\|_2\le C\sqrt{I_k},\qquad
 C=\frac{\sqrt{12}+(2B+\gamma_+)\sqrt{6/5}+4JB}{a}.
 \tag{3}
$$
There are no time derivatives of the imperfections. For purity $u(s)=\operatorname{Tr}\rho(s)^2$ and $u_k=u(k)$, dissipation gives monotonicity and
$$
 u_k-u_{k+1}\ge2\gamma_- I_k .
 \tag{4}
$$

## 3. Uniform mixing without a size logarithm at fixed accuracy

A direct conversion of Hilbert–Schmidt decay to measurement error from a pure state can cost a factor $\log N$. First use positivity. For a probability vector $d$, put $x=\|d\|_2^2$. Some entry is at most $1/N$ and the largest is at least $x$. Telescoping the squares between them and using Cauchy–Schwarz gives
$$
 x^2-N^{-2}\le 2\sqrt{x}\,\|\nabla d\|_2.
$$
Consequently $x\ge2/N$ implies $\|\nabla d\|_2^2\ge x^3/16$.

Choose a point with $\|y\|_2^2\le I_k$. If $u_{k+1}>4/N$, then either $I_k\ge u_{k+1}/2$ or at this point $x\ge u_{k+1}/2$. Using (3) in the latter case and $u_{k+1}\le1$ in the former gives
$$
 I_k\ge u_{k+1}^3/K,\qquad K=\max(2,128C^2).
$$
If the purity at least halves, the drop is at least $u_k^3/2$. Otherwise use (4). While the endpoint remains above $4/N$ we obtain
$$
 u_k-u_{k+1}\ge\alpha u_k^3,\qquad \alpha=\min(1/2,\gamma_-/(4K)).
$$
Thus $u_{k+1}^{-2}\ge u_k^{-2}+2\alpha$. Monotonicity implies $u_{k_0}\le4/N$ for $k_0=\lceil N^2/(32\alpha)\rceil$.

Next put $e_k=u_k-1/N$. The path inequality $\|d-\mathbf1/N\|_2^2\le N^2\|\nabla d\|_2^2$ follows by summing differences along paths between all pairs. At the selected point use (3) and monotonicity to get
$$
 e_{k+1}\le(1+N^2 C^2) I_k,\qquad
 e_{k+1}\le\frac{e_k}{1+2\gamma_-/(1+N^2 C^2)} .
$$
Since $e_{k_0}\le3/N$, it suffices for $0<\epsilon<1$ to wait a further
$$
 k_1=\left\lceil \frac{\log(3/\epsilon^2)}{\log(1+2\gamma_-/(1+N^2 C^2))}\right\rceil
$$
windows. Indeed $|\langle O\rangle-p|\le\|d-\mathbf1/N\|_1\le\sqrt{N e}$ by (2) and the zero sum of the differences. The bound persists at all later times by monotonicity. The nominal and perturbed readouts at the same time therefore differ by at most $2\epsilon$. These constants are sufficient bounds and can be very conservative.

## 4. Matching obstruction on an allowed path

Take the constant real hopping $J_0>0$, zero potential and constant dephasing $\gamma>0$. Let $X|j\rangle=j|j\rangle$ and $V_c=i[h,X]$. The dissipator fixes the diagonal and damps $\{X,V_c\}$ at rate $\gamma$. In the open path,
$$
 i[h,V_c]=2J_0^2(|0\rangle\langle0|-|N-1\rangle\langle N-1|),\qquad
 \|V_c\|\le2J_0 .
$$
These identities follow by multiplying the one-step shift and its adjoint. Therefore, with $D=\langle\{X,V_c\}\rangle$,
$$
 \frac{d}{ds}\langle X^2\rangle=D,\qquad
 \dot D=2\langle V_c^2\rangle+\langle\{X,i[h,V_c]\}\rangle-\gamma D
 \le8J_0^2-\gamma D .
$$
Both moments start at zero. Thus $\langle X^2\rangle\le8J_0^2 s/\gamma$. An instance with $p=1$ and error at most $1/4$ needs at least $3/8$ of the mass at $X\ge N/2$. It needs $s\ge3\gamma N^2/(256 J_0^2)$. This matches the order in $N$ for this readout at fixed accuracy. It is not a lower bound on other ways of running the circuit.

## 5. Precision, resources and scope of the barrier

Independent runs returning 0 or 2 require at most $\lceil2\log(2/\delta)/\eta^2\rceil$ shots for sampling error $\eta$ at failure probability $\delta$, by Hoeffding's inequality. The same concentration works about the average of run-specific means for independent schedules. Take the evolution time above for each run. In the ideal gate family any polynomial-time randomized classical predictor to error $1/12$ with success probability at least $2/3$ at this polynomial time would decide arbitrary BQP circuits by thresholding at $1/2$, with e.g. $\epsilon=1/32$ and the usual $2/3$ versus $1/3$ promise. Fixed rational clock parameters already suffice, so the reduction does not conceal precision or oracle advice in a waveform. For the uniform nominal instance the quantum description and time are polynomial. Worst-case hardness does not assert hardness for every individual circuit.

One may also allow static unitary replacements $\widetilde U_j$ on the same supports with the readout untouched before the last copy and neutral padding. Reapply the history transformation with these unitaries. The additional acceptance bias is at most $\sum_{j=1}^M\|\widetilde U_j-U_j\|$ by telescoping, pure-state trace distance and convexity. This cost counts compiled gates once, independent of the walk's backtracking time. A general additional Lindblad-generator error has the weaker bound $\int_0^s\|\Delta\mathcal L(r)\|_\diamond\,dr$ on this signal by variation of constants, trace-norm contraction and $\|O-I\|=1$. Here the norm is on the full system. Neither estimate tolerates arbitrary constant-strength logical errors at all sites as $M$ grows.

The scope is a programmable noisy clock with coherent data and structured gate couplings. Position noise cannot distinguish computational branches at a fixed position. This is crucial in light of the branch decoherence discussed in [4]. If the central edge is missing, (1) fails and the output stays zero even for an accepting circuit. Generic noisy analog devices and a fixed translation-invariant material are outside this construction.

## 6. Reproducibility and context

[verify.py](verify.py) checks backtracking exactly on rational gates. For small clocks it integrates the density matrix directly with integer arithmetic. The two schedules use either unit hoppings and rates with no potential, or hoppings alternating between $1/2$ and 1, rates alternating between 1 and 2 and potentials alternating between $-1$ and 1, interchanged every unit of time. They satisfy (1) with $a=1/2$. These finite trials at $s=N^2$ illustrate the dynamics and do not replace the uniform-time proof.

For their step size $1/16$, the real-coordinate entrywise 1-norm of the scaled generator matrix is at most $1/2$. The column bound equals the row bound by absolute symmetry. The checked input norm is at most $2N$. Truncating the exponential at order 18 therefore costs at most $4N(1/2)^{19}/19!$ per step. Each rounded Taylor term adds at most $N^2/10^{26}$ in entrywise norm before propagation, and later multipliers have norm at most $1/2$, giving the additional bound $36N^2/10^{26}$. Entrywise error bounds trace norm. Exact step maps contract Hermitian trace-norm errors, and the rounded steps preserve Hermiticity. Sum the local bounds and multiply by two for the signal. The script also checks final decimal rounding. Only the displayed evaluation of the conservative analytic time constants uses ordinary floating arithmetic.

Preskill [1] motivates the question. Trivedi et al. [2] and Kashyap et al. [3] address stability and advantage, including prior local-observable hardness for geometrically local Lindbladians. Noise-assisted clock transport [4] and hypocoercive relaxation [5] are existing ideas. The result here combines a window condition for unknown, time-dependent clock coefficients, a purity argument giving a quadratic fixed-error time without a size logarithm, and a matching obstruction for the same one-spin readout. References are in the [README](README.md#sources).
