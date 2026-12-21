# A one-site computation signal in a biased quantum exclusion chain

**PC-1416.** The problem asks for a specified model, observable, perturbations, accuracy and costs. We give a construction for an open spin chain with a fixed bulk generator. It works at deterministic observation times. The program is a product of basis states. Only one fixed single-site projector is measured. The signal estimates a quantum circuit probability even when displacement rates fluctuate by order one and coherent hopping is present. This is a worst-case complexity statement for a family of prepared states. The noise class protects the internal collision law. Sections 5 and 6 bound additional errors, with sharp scales for two classes of gate miscalibration.

## 1. Local dynamics and claim

Each cell has Hilbert space
$$
 \mathcal H=\mathcal H_R\oplus\mathcal H_L,\qquad
 \mathcal H_R=\mathbb C^2\otimes\mathbb C^2,\qquad
 \mathcal H_L=\mathbb C^2\otimes\mathbb C^2\otimes\mathbb C^4.
$$
The letters indicate the favored direction of motion. A neighboring pair $RL$ can become $LR$. The partial isometry $S$ is zero off $RL$. On $RL$ it applies a fixed unitary on the two particles' registers, then moves each particle with its resulting registers to the other site. Its range is all of $LR$. Use the same $S$ at each bond of an open chain. The explicit unitary is in Section 2.

With $\mathcal D[B]\rho=B\rho B^\dagger-\{B^\dagger B,\rho\}/2$, take the local master equation
$$
 \dot\rho=-i[H,\rho]+\sum_{i=1}^{N-1}
 (a_i\mathcal D[S_i]+b_i\mathcal D[S_i^\dagger])\rho
 +\sum_j\mathcal D[D_j]\rho,\qquad
 H=H_{\rm diag}+\sum_i(z_iS_i+\bar z_iS_i^\dagger).
 \tag{1}
$$
$H_{\rm diag}$ is a sum of real functions of the local species and $D_j$ are functions of local species, scalar on internal registers. All local terms have bounded strength, range and number per site, with piecewise continuous coefficients allowed. Assume, uniformly in position and time,
$$
 a_i\ge a,\quad 0\le b_i\le b,\quad |z_i|\le h,
 \qquad a> b+2h .
$$
The nominal experiment can have time-independent translation-invariant interactions in the bulk, including nonzero coherent hopping and backward jumps. Only the inequalities have to be maintained under the transport perturbations. There is no monitoring of the bath.

Choose $r>1$ with $a\ge rb+2\sqrt r\,h$. Define
$$
 A=(a+rb)/2,\qquad g=A(1-1/\sqrt r)^2>0.
$$
For example $a=5,b=1/2,h=3/4$ allows $r=4$, $A=7/2$ and $g=7/8$. All of these are independent of the computation size.

**Theorem.** Given a nearest-neighbor circuit of $T\ge1$ sequential gates on $w\ge1$ qubits from $H,T_{\pi/4}=\operatorname{diag}(1,e^{i\pi/4}),CZ$, with basis input and acceptance bit on the last wire, choose an integer $k\ge1$. Set
$$
 n=w+T+k-1,\quad m=nT,\quad N=n+m,\quad j_*=m+k .
$$
There is a product preparation such that for the projector $P$ onto species $R$ with data bit 1 at $j_*$, the circuit acceptance probability $p_C$ satisfies
$$
 \left|\operatorname{Tr}(P\rho_t)-p_C\right|
 \le \frac{1+r^{(N+k-1)/2}\exp(-gt)}{(r-1)r^{k-1}} .
 \tag{2}
$$
In particular choose
$$
 k=1+\max\{0,\lceil\log_r(2/[(r-1)\epsilon])\rceil\},\qquad
 t\ge (N+k-1)\log(r)/(2g)
 \tag{3}
$$
for error at most $\epsilon$. Larger $k$ also works with the corresponding $N,t$. Thus the analog evolution takes $O(N)$ time for fixed transport margins. The number of cells is $O((T+1)(w+T+1+\log(1/\epsilon)))$. Time here is measured in units fixed by (1). No comparison of the exponents of two different size parameters is intended.

## 2. A fixed scatterer and a product program

Start with $R^n L^m$. Number the $R$ particles $1,\ldots,n$ **from right to left** and the $L$ particles $1,\ldots,m$ from left to right. Like species never cross. Each $R$ has a data qubit and a delay bit. Each $L$ has a carrier qubit, a moving bit and a label chosen from off, H, T, CZ. All unused qubits and delays start at zero.

At a forward crossing perform these operations on the registers before interchanging the particles.

1. If the label is enabled, use the incoming moving bit as a control. When it is 1, perform the labeled gate, with H or T acting on the $R$ data qubit and CZ on the carrier and data.
2. For every enabled label swap the carrier with the data, including when the control was zero.
3. For every label, including off, swap the moving bit with the delay. Leave the label intact.

Each instruction extends unitarily to arbitrary registers. The backward move is the adjoint of the entire operation, including the spatial interchange.

Consider the reference sorting order in which each $L_j$ passes through the whole $R$ block before $L_{j+1}$ starts. Call the crossing with $R_i$ cell $(i,j)$ of this array. If the initial moving bits are $u_j$, the bit reaching $(i,j)$ equals $u_{j-i+1}$ with $u_s=0$ for $s\le0$. Indeed each row swaps the arriving bit with the preceding column's bit. This identity uses the delay swap in disabled columns too.

Use enabled columns $j=tn$ for gate numbers $t=1,\ldots,T$ only. Let $a_t$ be the addressed wire in $1,\ldots,w$ for a single-qubit gate, or the larger wire of an adjacent CZ. In column $j$ use the corresponding label. Set the input moving bit at $j-(a_t+t-1)+1$ to 1, leaving other bits zero. The windows $[j-n+1,j]$ are disjoint, so exactly row $a_t+t-1$ is addressed in that column.

At entry to the $t$-th enabled column, logical wires $1,\ldots,w$ occupy rows $t,\ldots,t+w-1$. The carrier starts blank. At the addressed row it holds the previous row's incoming data, so CZ acts on the required adjacent pair. Immediately after the swap the earlier wire is in that row and the later wire continues in the carrier. The next swap places it in the next row. All other data also shift one row. The last addressed row is at most $w+T-1<n$, so no logical qubit exits on a carrier. This proves the invariant by induction, including for entangled data. The final output is in $R_{w+T}=R_{n-k+1}$. Nearest-neighbor routing, a final swap to the designated wire and basis-state inputs suffice for standard universal circuit families.

## 3. Why coherent backtracking does not scramble the output

In the sector with these species counts each word $s$ determines a unique shuffle of the two ordered particle lists. Identify its internal space with a common tensor product in particle-label order. Let $I(s)$ consist of pairs $(i,j)$ for which $L_j$ has moved to the left of $R_i$. It is a down-set in the product order. Each such crossing requires all smaller indices in its row and column. Conversely, whenever a minimal absent pair is added its particles are adjacent, since each intervening particle would constitute a missing predecessor.

Apply the crossings of $I(s)$ in any linear extension to define a unitary $U_s$ on the common space. Incomparable pairs act on disjoint registers, so commuting neighboring incomparable steps relates all these products. For an allowed forward swap $s\to s'$ the internal crossing times $U_s$ is $U_{s'}$. The inverse identity holds for the reverse. Under the direct sum of the $U_s$ and the shuffle identifications, (1) therefore acts only on the word, tensor the identity on the stored registers. In this frame the initial joint state is a product and stays a product. No assumption of classical trajectories is needed.

The one-site measurement is block diagonal in the word. If the suffix beginning at $j_*$ contains only $R$ particles, its first particle is $R_{n-k+1}$ and has passed every $L$. Extend the crossing order of this word to the sorted order. No additional gate acts on that particle, so its reduced data expectation already equals $p_C$, even if other particles remain entangled with it. On every other word the expectation lies in $[0,1]$. Consequently the error is bounded by the probability of an $L$ anywhere in that suffix.

## 4. A ballistic estimate in the presence of coherent current

Let $X_i$ count $R$ particles in the first $i$ positions and $f_i=\langle r^{X_i}\rangle$. Thus $f_0=1$, $f_N=r^n$. The scalar inequality
$$
 f_i'\ \le\ A(f_{i-1}-f_i)+(A/r)(f_{i+1}-f_i)
 \tag{4}
$$
holds at every interior cut. Only its crossing bond can change $X_i$. For fixed exterior letters the $RR,LL$ terms vanish on both sides. In the $RL,LR$ block write $x=X_{i-1}$. Divide the operator on the right minus the adjoint generator applied to $r^{X_i}$ by $(r-1)r^x$. In the word frame the diagonal entries are $a_i-A$ and $A/r-b_i$. The off-diagonal entries are conjugates of magnitude $|z_i|$, from the Hamiltonian commutator. This matrix is positive semidefinite because
$$
 (a-A)(A/r-b)=(a-rb)^2/(4r)\ge h^2 .
$$
This proves (4), also for states with off-diagonal word coherences. At fixed $r$ this choice maximizes the worst-case determinant for comparison coefficients $A,A/r$, by completing the square. It is an optimum for this comparison test only.

The positive function
$$
 F_i(t)=1+r^{i-m}+r^{(n+i)/2}e^{-gt}
$$
solves equality in (4) in the interior. The first two terms are stationary, the third decays at rate $g$. It dominates the boundary data and $f_i(0)=r^{\min(i,n)}$. The finite-dimensional comparison principle gives $f_i\le F_i$ (the interior matrix has nonnegative off-diagonal entries, hence a positive exponential).

At cut $i=m+k-1$, $X_i\ge k-1$, with strict inequality exactly when the suffix contains some $L$. Every such configuration raises $r^{X_i}$ above its floor by at least $(r-1)r^{k-1}$. Subtract the floor before using the bound on $f_i$. This gives (2), including $k=1$. Estimating only a global inversion count can charge order $nm$ time. The prefix estimate controls the particular cut we read.

## 5. Operational comparison and perturbation budget

The nominal and any allowed run satisfying (3) differ by at most $2\epsilon$ in mean. Averaging $M\ge\log(2/\delta)/(2\eta^2)$ independent binary readouts adds at most $\eta$ sampling error with probability at least $1-\delta$, also for independent runs with different allowed coefficients. Preparation and specifying the input each cost $O(N)$ elementary operations. The sum of interactions integrated over time is $O(Nt)$. One can round the deterministic observation time upwards.

The time order is attained in a worst case for this readout. Use only forward stochastic moves of rate $a$. Fix $w=1$, constant padding, and $T-1$ phase gates followed by H on the zero input. Then $p_C=1/2$. To see any $R$ at $j_*$ the rightmost $R$ has to travel at least $D=m+k-n=\Theta(N)$. Its step count is dominated by a Poisson variable of mean $at$ since its only possible forward move has rate at most $a$. For $t\le D/(2a)$ the probability is at most $(\sqrt e/2)^D$ by exponential Markov at parameter $\log 2$. The mean readout is at most this probability. This lower bound concerns the specified physical readout protocol, not alternative ways of evaluating the example circuit.

There are two further useful allowances.

* Conjugate the entire dynamics by a fixed product of local unitaries preserving the preparation and readout. This changes the physical scattering matrices without changing the expectation. Arbitrarily large static diagonal phase conventions on individual basis states work. It is important that a common local frame works for all incident bonds.
* Initial trace distance $\xi$, effect error in operator norm $\zeta$, and additional generator errors $\Delta_\ell(u)$ with both evolutions physical increase the bias by at most
$$
 \xi+\zeta+\tfrac12\int_0^t\sum_\ell\|\Delta_\ell(u)\|_\diamond\,du .
$$
Use variation of constants with the perturbed propagator, trace-norm contraction on Hermitian inputs, and the variational formula for trace distance. Thus arbitrary extra local Lindbladian errors of order $\epsilon/(Nt)$ per term are sufficient. Only the transport, species dephasing and consistent frame errors above have been allowed at nonvanishing strength. An unrestricted error on the logic could, for example, change a selected H into the identity.

Finally, deciding acceptance $\ge2/3$ versus $\le1/3$ reduces to estimating the one-site mean to additive $1/12$ with success probability $2/3$, using $\epsilon\le1/24$ in (3). The sum of errors is below $1/6$. Even the homogeneous nominal family suffices. A classical randomized polynomial-time estimator would imply $\mathrm{BPP}=\mathrm{BQP}$. The hardware estimate concerns the specified dynamics at matching precision. There is no claim about a typical input, independent depolarization at a fixed rate on every internal qubit, or arbitrary undriven closed Hamiltonians.

## 6. Static errors on active gates and two sharp accuracy scales

The integrated norm estimate in Section 5 is wasteful for errors in the **gates themselves** when the backtracking is calibrated. Allow a perturbed unitary in instruction 1 of Section 2 for each enabled label and each spatial bond. As before the control must be on. The perturbation acts on data alone for H and T and on the carrier and data for CZ. It is fixed throughout a run. All modes of forward motion use the same perturbed scatterer and all backward moves use its exact inverse. The other instructions, including delay and carrier swaps, are unchanged. No change in the readout schedule is required.

At the crossing $(i,j)$ the spatial bond is necessarily $n-i+j$, since $R_i$ has already made exactly $j-1$ net forward steps. Therefore each cell still has a path-independent unitary. The down-set proof applies verbatim. The classical control bits remain definite. Only the $T$ addressed gates contribute to the final computation. In particular the bond of its $t$-th gate is
$$
 \ell_t=(t+1)n-t+1-a_t .
$$
Consecutive such indices increase by at least $n-w>0$. This gives spatially distinct error samples even if an edge is revisited many times during the dynamics.

Write the gate used as $e^{-iG_t}V_t$ for Hermitian $G_t$ and intended $V_t$. The following are **additional** biases on top of (2).

* If $\|G_t\|\le\delta_t$, telescoping unitaries gives an extra bias at most $\sum_t\delta_t$. Use $\|e^{-iG_t}-I\|\le\delta_t$ and that the trace distance between pure states is bounded by their vector distance.
* If the generators on distinct bonds are independent, centered as matrices, and freshly sampled for each experimental run, the absolute bias of the averaged mean is at most $\sum_t E\|G_t\|^2$. Indeed conjugation by $e^{-iG_t}$ equals the identity plus the commutator $-i[G_t,\cdot]$ and a remainder of diamond norm at most $2\|G_t\|^2$. This follows by integrating the second derivative along the unitary path, whose norm is bounded by $4\|G_t\|^2$. Average the linear term to zero, compose the independent averaged channels and use half the telescoped diamond bound. Equation (2) holds for each realization before averaging. A single device with unknown fixed calibration cannot automatically use this second guarantee.

Both orders are necessary in the worst case for small extra bias. Take one wire with H, then $l$ phase gates, then H. Leave H perfect. Give each phase gate an extra angle $\theta$ on state 1. The acceptance after sorting is $(1-\cos(l\pi/4+l\theta))/2$. For $l=2\bmod 8$ the bias is $|\sin(l\theta)|/2$, linear in $l|\theta|$ near zero. Instead take $l=0\bmod 8$ and independent equiprobable signs of $\theta$ at the addressed bonds. The mean bias is $(1-(\cos\theta)^l)/2$, of order $l\theta^2$ for small $l\theta^2$. The residual transport error can be made arbitrarily small by padding and choice of time. Thus the uniform per-gate scales $\epsilon/T$ and $\sqrt{\epsilon/T}$ are sharp up to constants under the respective conventions. This sharper result depends on static consistent inverses and protected control bits. Arbitrary time-dependent faults during idle swaps do not have this property.
