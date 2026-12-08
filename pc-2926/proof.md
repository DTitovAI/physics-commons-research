# A common-frame network certificate for every finite quantum channel

Denis Titov (DTitovAI), Independent researcher · 8 December 2026  
[PC-2926](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2926) · [Sources, scope and reproduction](README.md)

## 1. What is certified

Use independent bipartite sources, the same outside measurement boxes in every context, calibration by entanglement swapping, an identity route, and local output repeaters as in the network approach of [Sarkar, Fig. 2](https://arxiv.org/pdf/2508.20185#page=4). The extension uses switchable pairings for calibration, three Pauli settings at **both** sets of outer stations, two extra binary settings at one station, and complete corrected correlations. There is no joint exterior measurement. We assume the stated wires and source independence, not Hilbert space dimensions, EPR states, a Bell POVM, or an isometric operation.

**Theorem.** Every CPTP map $\Phi$ on $k\ge1$ qubits has a finite probability test in this extension. With perfect scores, every quantum realization admits a product of source encoders $\mathcal J$ and a product of output decoders $\mathcal D$, the same for the operation and the bypass, such that
$$
 \mathcal D\mathcal J={\rm id},\qquad
 \mathcal D\mathcal V\mathcal J=\Phi\quad\text{or}\quad\bar\Phi,
 \qquad \bar\Phi(\rho)=\overline{\Phi(\bar\rho)}. \tag{1}
$$
Here $\mathcal V$ is the physical map after discarding its environment. The encoders are the logical inputs in the tested sources with their actual fixed auxiliary marginals. The decoders can be implemented by fixed local isometries followed by tracing auxiliary systems. They are defined on the entire output port, including support never used by the bypass. There is no information path from an encoder to a decoder other than the device on an operation run. Equation (1) holds on all inputs including those entangled with an inaccessible reference. Section 7 covers unequal and nonbinary dimensions. For unitary channels Section 8 proves sharp linear scaling of Choi infidelity under full statistical errors.

Here is an explicit stability guarantee. Use the full diamond norm without a factor of one half. Let $\delta$ bound each calibration deficit in Section 2, $e=\sqrt{2\delta}$ and $\eta$ be the corrected tomography error in (4). For $e<1/9$ the very same construction gives
$$
 \begin{aligned}
 \|\mathcal D\mathcal J-{\rm id}\|_\diamond&\le 100ke,\\
 \min_{\Psi\in\{\Phi,\bar\Phi\}}
 \|\mathcal D\mathcal V\mathcal J-\Psi\|_\diamond
 &\le \eta+(1+120e)^k(1+30e)^k-1 .
 \end{aligned} \tag{2}
$$
Both bounds may be capped at two. For larger $e$ use the trivial bound two. The calibration contribution is $O(k\sqrt\delta)$ when $k\sqrt\delta$ is small. This does not bound the number of samples needed for $\eta$, which may be expensive. For these scores even with $\eta=0$ the square-root order in $\delta$ is necessary already at $k=1$ (Section 6).

## 2. Wires and scores

Input source $i$ distributes a state to leaf $A_i$ and port $C_i$. A further independent source $j$ distributes a state to leaf $B_j$ and port $D_j$. The joint resource is a tensor product over all $2k$ sources. Local private ancillas are allowed. The device acts jointly from the $C$ ports to $k$ output ports. For simplicity give each output port the physical space of the corresponding input including any unused sectors, by direct sum and zero padding as needed. On a bypass run the inputs go there unchanged. A fixed untrusted local repeater at site $i$ measures the arriving output and $D_i$ together, returning two signs $b_{xi},b_{zi}$. There is no other side information reaching the repeater about the route. The repeaters do not communicate, share ancillary states or use a common memory. Local channels include any fixed local ancillas in the corresponding operation.

We use the usual fixed conditional quantum probability model. The outer stations have no other shared systems or communication and get only their own settings. Source and device preparations are independent of the choices. In particular the same binary POVM for a particular outer label is used across routes and partners. The argument is at the level of conditional probabilities, without an i.i.d. inference claim for devices with memory.

Each leaf has settings $X,Y,Z$. These letters denote unknown binary observables until extracted. For calibration pair $A_i,B_j$, an untrusted measurement at the center on the corresponding inner ports returns two signs $b_x,b_z$. The edges used are
$$
 (A_1,B_j),\quad(A_i,B_1),\quad(A_i,B_i),
$$
with repeats removed. The last group uses the actual bypass and repeaters. The others can use switched wiring and arbitrary hub measurements. No logical operation is tested in these extra contexts. Use unconditioned signed expectations, with **all** outcomes retained. Require each of
$$
 \langle b_x X_i X'_j\rangle,\qquad
 \langle b_z Z_i Z'_j\rangle,\qquad
 -\langle b_x b_z Y_i Y'_j\rangle
$$
to be at least $1-\delta$. Primes indicate the $B$ side. At $A_1$ add binary settings $D_+,D_-$ for the single anchor pair $(A_1,B_1)$ and require
$$
 \langle(D_++D_-)b_x X'_1+(D_+-D_-)b_z Z'_1\rangle
 \ \ge\ 2\sqrt2-\delta . \tag{3}
$$
Sums here mean sums of separate observed expectations. For achievability use Bell pairs, $X,Y,Z$ Pauli observables, $D_\pm=(X\pm Z)/\sqrt2$ and Bell measurements with $b_x,b_z$ the $XX,ZZ$ eigenvalues. All calibration deficits are then zero.

For the operation route measure all product Pauli words $P$ on the $A$ leaves and $Q$ on the $B$ leaves. Identity means marginalization. Denote by $c_{PQ}$ the expected product of the selected leaf signs multiplied by $\prod_j\chi_{Q_j}(b_j)$, with
$$
 (\chi_I,\chi_X,\chi_Y,\chi_Z)=(1,b_x,b_x b_z,b_z).
$$
These are the conjugation signs of the **real** correction $U_b=X^{(1-b_z)/2}Z^{(1-b_x)/2}$, now using ideal Pauli matrices. Construct the Hermiticity-preserving linear map $T$ by its normalized Choi matrix and compute
$$
 J(T)=2^{-2k}\sum_{P,Q}c_{PQ}\,P\otimes Q,\qquad
 \eta=\|T-\Phi\|_\diamond . \tag{4}
$$
Our convention is $J(T)=({\rm id}\otimes T)(|\Phi_d\rangle\langle\Phi_d|)$ with $d=2^k$ and $|\Phi_d\rangle=d^{-1/2}\sum_a|aa\rangle$. Thus no extra input transpose is applied to $c_{PQ}$. At exact scores compare each coefficient to the target. Otherwise the norm in (4) has a [finite SDP](https://arxiv.org/abs/1207.5726), or one can upper bound it by $d$ times the Euclidean norm of the coefficient differences using Pauli orthogonality, the trace/Frobenius inequality and (8) below. The ideal protocol gives (4) with $T=\Phi$ by ordinary teleportation. No Bell outcome has to occur with a promised minimum probability.

## 3. Calibration on independent links

Purify each source with an untouched environment, and use the product vector $\psi$ of these purifications. A binary contraction $A$ can be replaced for the proof by the reflection with diagonal blocks $A,-A$ and off-diagonal blocks $\sqrt{I-A^2}$ on a common ancillary qubit initially in $|0\rangle$. Dilate each hub POVM to a projective measurement with commuting reflections $b_x,b_z$. These steps preserve every observed expectation, since only one leaf setting is used per run. They do not grant the device access to a purification.

For any leaf $i$ write $X_i,Z_i,Y_i$ without primes. Each signed calibration condition gives a vector error at most $e$ by squaring the distance of two unit vectors. For example, at an edge $ij$,
$$
 \|(X_i-b_x X_j)\psi\|,\ \|(Z_i-b_z Z_j)\psi\|,\ 
 \|(Y_i+b_xb_zY_j)\psi\|\le e .
$$
Each $X_i$ also has a **single-port** mirror reflection $\widehat X_i$ on its own physical source partner with $\|(X_i-\widehat X_i)\psi\|\le e$. Indeed compress $b_xX_j$ against the product of all unrelated sources and ancillas. This gives a Hermitian contraction on the one port with correlation at least $1-\delta$. A maximizing reflection is the sign of the partial trace of the source density times $X_i$ over the outer system, choosing $+1$ on the kernel. It acts on the physical port alone. The same holds for $Z_i$. This is one place where independence matters.

### Anticommutation and handedness

On the anchor let $F=b_x X'_1$, $G=b_z Z'_1$, $R=(D_++D_-)/\sqrt2$, $S=(D_+-D_-)/\sqrt2$. Expanding squares in (3) gives
$$
 \|(R-F)\psi\|^2+\|(S-G)\psi\|^2\le\sqrt2\delta\le e^2.
$$
Since $\{R,S\}=0$, $R,S$ commute with $F,G$ across the cut, and $\|R\|,\|S\|\le\sqrt2$, replacing $FG\psi$ by $SR\psi$ and $GF\psi$ by $RS\psi$ costs at most $(1+\sqrt2)\sqrt2 e<4e$ in total. Thus $\|\{X'_1,Z'_1\}\psi\|\le4e$. Transferring both orders across an edge costs at most $4e$ more, since the hub signs commute and square to identity. The double star therefore gives $\|\{X_i,Z_i\}\psi\|\le12e$ at every leaf, and one more transfer to the single-port mirrors gives $16e$ there.

For the local source vector $\psi_i$ put
$$
 u_i=X_i Z_i\psi_i,\qquad v_i=Y_i\psi_i,\qquad a_i=\langle u_i,v_i\rangle .
$$
Moving first $Z_i$, then $X_i$ from the left to the right of the expectation $\langle Z_i X_i Y_i\rangle$ via their single-port mirrors costs at most $4e$ in all. Consequently $|2\operatorname{Re} a_i|\le4e+12e$. On each edge
$$
 \|u_i\otimes u_j+v_i\otimes v_j\|\le3e .
$$
Indeed replace $Z_iZ_j$ on $\psi$ by $b_z$, then $X_iX_j$ by $b_x$, and use the third correlation. Independence factors the inner product. Hence
$$
 \operatorname{Im} a_i\,\operatorname{Im} a_j\ge 1-(9/2+64)e^2 .
$$
For $e<1/9$ the signs agree on the connected graph and each modulus of the imaginary part is at least the displayed right side. Thus for **one** $\sigma\in\{1,-1\}$,
$$
 \|(Y_i-i\sigma X_iZ_i)\psi_i\|\le 12e \quad\text{at every leaf}. \tag{5}
$$
The small deficit in a product of these complex overlaps is essential. Estimating the overlaps only to first order before taking a second square root would lose the stated exponent.

### Extraction of one source

Write $P_\pm=(I\pm Z)/2$ and use the local isometry
$$
 W\xi=|0\rangle P_+\xi+|1\rangle XP_-\xi .
$$
Use the hatted version on the port. For an ideal Pauli matrix write $\sigma_X,\sigma_Y,\sigma_Z$. The $Z$ intertwining is exact, and expanding the two components gives
$$
 \|(WX-\sigma_X W)\psi_i\|=2^{-1/2}\|\{X,Z\}\psi_i\|.
$$
For $Y$ use (5), $\sigma_Y=i\sigma_X\sigma_Z$ and the fact that $\{X,Z\}$ commutes with $Z$. For leaf settings compared with $\sigma_X,\sigma\sigma_Y,\sigma_Z$ the errors are therefore bounded by $9e,21e,0$ respectively. This estimate for a Naimark dilation concerns the extracted correlations. It does not assert operator-norm control of the undilated observable.

After the two isometries, the mismatches of the ideal $X$ operators on the pair and of the ideal $Z$ operators are at most $[1+(12+16)/\sqrt2]e<21e$ and $e$. The two commuting Bell stabilizers therefore have total failure probability at most $(21^2+1)e^2/4$. Normalizing the Bell projection gives distance at most $\sqrt{(21^2+1)/2}\,e<15e$ in vector norm to a Bell pair times a unit auxiliary vector. If the projection vanishes, use any such vector, with distance $\sqrt2$. Thus the trace norm error of the two pure densities is at most $30e$.

## 4. From the tested probabilities to a channel

Let $W_i$ be the outside isometry of Section 3, including the initial binary-dilation ancilla. Its genuine qubit extraction is $\Lambda_i(\rho)=\operatorname{tr}_{\rm aux} W_i\rho W_i^\dagger$. Let $\widehat W_i$ be the corresponding isometry on the central port. A CPTP left inverse is
$$
 L_i(R)=\widehat W_i^\dagger R\widehat W_i+
 \operatorname{tr}[(I-\widehat W_i\widehat W_i^\dagger)R]\,\rho_* ,
$$
where $\rho_*$ is a fixed state on the port. If $\xi_i$ is the port auxiliary marginal of the Bell projection, take $\mathcal J_i(\rho)=L_i(\rho\otimes\xi_i)$. Contractivity of trace distance applied to the last bound in Section 3 gives, for the input link density $\rho_{A_i C_i}$,
$$
 \|(\Lambda_{A_i}\otimes{\rm id})(\rho_{A_i C_i})-J(\mathcal J_i)\|_1\le30e .\tag{6}
$$
At zero error the entire logical qubit times the support of $\xi_i$ is in the range of $\widehat W_i$, by the marginal of the extracted Bell pair. There is no fallback on those inputs.

Define $\mathcal D_i$ using the actual independent resource $\rho_{D_i B_i}$, the actual output repeater POVM on the port and $D_i$, $\Lambda_{B_i}$ on the other half, and the correction $U_b$ conditional on the signs. Sum over every outcome. This defines a trace-preserving completely positive operation on the device output alone. Equivalently use a local dilation with a fresh copy of the resource, keeping all dilation registers in the discarded output. This is an extraction map in the proof. It requires no extra communication during the test. The definition never assumes that the Bell measurement remains ideal on an enlarged support. All its ingredients are fixed across the two routes.

For the bypass, the extracted outer pair after correction has $XX$ and $ZZ$ stabilizer mismatch vector norms at most $19e$ and $e$. These follow from the two bypass signed tests and replacing the two leaf operators at cost $9e$ each for $X$ and zero for $Z$. For example keep coherent outcome registers of a projective dilation and move the corrected Pauli through the controlled correction, producing exactly the measured sign. The resulting pair is within $\sqrt{19^2+1}\,e<20e$ in trace norm of a Bell density by the same two-projector bound. Applying (6) before decoding costs a further $30e$. Thus $J(\mathcal D_i\mathcal J_i)$ is within $50e$ of an ideal Bell density. Equation (8) and a tensor telescoping sum give the bypass part of (2).

### Linear readout on each wire

To avoid an exponential calibration multiplier from global Choi inversion, compare the measured data with the true extraction **one port at a time**. Define the formal readout $\Lambda^\#_i$ by the four expectation functionals $I,X_i,\sigma Y_i,Z_i$ on the physical leaf, interpreted as the four Pauli coefficients of a qubit matrix. Compress the dilated observables onto the prepared ancillary state. This readout need not be positive. Its difference from $\Lambda_i$ has the form
$$
  (\Lambda_i^\#-\Lambda_i)(\rho)=\tfrac12\sum_{a=X,Y,Z}\sigma_a\,\operatorname{tr}(\Delta_a\rho),\qquad
  \sum_a \sqrt{\operatorname{tr}(\rho_i\Delta_a^2)}\le30e .\tag{7}
$$
Here $\rho_i$ is the actual outside marginal. The bound follows by applying $W_i^\dagger$ to the intertwining errors and compressing ancillas, which cannot increase the vector errors. For any positive joint operator $\omega$ the norm $\|\operatorname{tr}_i[(\Delta_a\otimes I)\omega]\|_1$ is at most $\operatorname{tr}[(|\Delta_a|\otimes I)\omega]$ by the positive and negative parts. Summed over arbitrary positive conditional branches whose total marginal is $\rho_i$, the latter is bounded by the corresponding root mean square in (7).

For any map with input dimension $b$,
$$
 \|\mathcal R\|_\diamond\le b\|J(\mathcal R)\|_1. \tag{8}
$$
A normalized vector on reference and input is obtained from $|\Phi_b\rangle$ by a reference matrix of operator norm at most $\sqrt b$. Apply this on both sides of a rank-one input with unit left and right vectors, then use singular value decomposition. For a Hermiticity-preserving map the supremum can be taken on states with a reference. Put a test operator and its adjoint in the off-diagonal blocks of a Hermitian operator with a two-dimensional flag, then use its Jordan decomposition.

Define the formal encoder $\mathcal J_i^\#$ by applying the readout $\Lambda_{A_i}^\#$ in the first term of (6) and interpreting the resulting matrix as a normalized Choi matrix. Equations (6)–(8) give
$$
 \|\mathcal J_i^\#-\mathcal J_i\|_\diamond\le 2(30e+30e)=120e.
$$
Define the formal decoder $\mathcal D_i^\#$ by substituting $\Lambda_{B_i}^\#$ for $\Lambda_{B_i}$. For **any** physical port input with a reference, the repeater outcomes before correction give positive branches whose sum on $B_i$ is its original marginal by independence and completeness of the POVM. Apply (7) branchwise and use trace-norm invariance of corrections. This proves
$$
 \|\mathcal D_i^\#-\mathcal D_i\|_\diamond\le30e.
$$
No transpose is used as a physical channel. The formal Choi factors use a single convention for all leaves. By the product of the source states and linearity on the measured systems, the corrected table, after multiplying every entry containing $h$ occurrences of $Y$ by $\sigma^h$, is exactly the Pauli table of
$$
  J\left[(\bigotimes_i\mathcal D_i^\#)\mathcal V
                     (\bigotimes_i\mathcal J_i^\#)\right].
$$
One can verify this by applying the readouts on the outside of the original source tensor product, then contracting the inside ports with $\mathcal V$ and the repeaters. The corrections commute with this choice of sign. The map inside $J$ is thus $T$ or $\bar T$, using (4). Complex conjugating a map preserves its diamond norm by conjugating inputs, reference and outputs together.

Expand each formal local map as the genuine channel plus its error. Complete trace norms are submultiplicative under composition and tensor products, by allowing the other registers as reference, and a CPTP map has norm one. Summing all terms except the all-genuine term costs at most $(1+120e)^k(1+30e)^k-1$. This proves (2), hence (1). In particular the argument tests the action on the calibrated input, including its reference correlations.

## 5. Fixed auxiliary input versus arbitrary hidden preparation

There is a precise distinction if the claim is strengthened to ask for the same action for **every** preparation of the unused input register on its tested support.

At exact scores, fix the encodings of the source and the output isometries above. Let $\xi$ be the joint input auxiliary marginal. Varying its preparation to $\tau$ within its support gives a channel $N_\tau$, affine in $\tau$. For an extreme CPTP target, $N_\xi$ is extreme too, including after conjugation. Each $\tau$ supported on a finite spectral truncation of $\xi$ satisfies $p\tau\le\xi$ for some $0<p<1$. Decomposing $\xi$ and using extremality gives $N_\tau=N_\xi$. Trace-norm approximation extends this to the whole support. By linearity the resulting map ignores the junk even for correlated inputs on that tensor product, since product matrices span a dense subspace. This argument concerns the logical spaces in (1) before any optional padding.

For a nonextreme target write $\Phi=p\Phi_0+(1-p)\Phi_1$ with distinct channels and $0<p<1$. One source may carry an extra correlated binary flag of those weights at its two ends. All leaf observables and calibration measurements ignore it. The operation uses the inner flag to select the channel and discards it, supplying a fixed flag on the output if required by the bypass space. All observed probabilities are exactly the same as for the averaged channel, even for the individual repeater outcomes. On the tested qubit frame, individual flag preparations implement different channels. This is a counterexample to inferring flag-independent dynamics in that frame. It does not obstruct (1), which uses exactly the auxiliary input supplied by the source. The test does not reconstruct a discarded environment or a particular Kraus decomposition.

## 6. Sharpness of the calibration exponent for these scores

Let $k=1$, $0<\theta<\pi/4$, $c=\cos\theta$, $s=\sin\theta$ and $N=(X+Z)/\sqrt2$ with ideal Pauli matrices. The target measures $N$ and prepares the corresponding $Y$ eigenstate,
$$
 \Phi(\rho)=(I+\operatorname{tr}(N\rho)Y)/2
$$
on density matrices. Use perfect Bell sources, repeaters, output measurements and $D_\pm$, but on the input leaf take $\widetilde X=cX+sZ,\ \widetilde Z=sX+cZ,\ \widetilde Y=Y$. Replace the physical device by the same channel with the output Bloch vector shortened by $r=1/(c+s)$. Then $\delta=1-c$ suffices for the calibration tests, and (3) is exact because its two extra settings have not changed.

In the corrected table the only nontrivial correlations are the two input settings $\widetilde X,\widetilde Z$ against output $Y$. Each is $r(c+s)/\sqrt2=1/\sqrt2$, exactly the target. Thus $\eta=0$. The missing cross-axis calibration entries are **not** constrained by our scores. No preprocessing and postprocessing without a bypass memory can raise the trace-norm diameter of the physical output beyond $2r$. The two opposing eigenstates of $N$ have target outputs at distance two, also for the conjugate target. The triangle inequality therefore gives diamond error at least $1-r$ under any such extraction. Identity processing attains this for the target since the measure-and-prepare difference has norm $1-r$ (bound the signed two conditional reference states by the sum of their traces). Since $(1-r)/\sqrt\delta\to\sqrt2$, the exponent in (2) cannot be improved using just these scores. A protocol testing additional calibration correlations need not share this lower bound.

## 7. Dimensions and limitations

Embed the two logical spaces in computational subspaces of a common $2^k$ using real isometries $V_{\rm in},V_{\rm out}$. For either embedding use the embedding channel $E$ and a fixed real CPTP left inverse $L$ which sends the complementary sector to a fixed basis state. Test the padded target $E_{\rm out}\Phi L_{\rm in}$ and compose the certified input and output with $E_{\rm in}$ and $L_{\rm out}$ respectively. This preserves the operation error bound by contractivity and respects conjugation. The identity calibration is on the common qubit carrier. A smaller target can be realized with these adapters as part of its implementation. No dimension bound on a compatible realization is imposed.

The result concerns the effective channel with the stated wiring and independent sources. It requires common leaf settings, fixed repeaters with no extra route flag and independence from the operation. It does not certify absence of a hidden side wire if the assumed network is violated. The exact result is universal in the allowed target channel, not in the topology of the test. The finite probability table can grow exponentially with the number of qubits. See [earlier work and checks](README.md).

## 8. Linear Choi infidelity for the unitary subclass

For a unitary target there is a better rate for a different loss function. Write $d=2^k$, $m=2k$, and suppose the total variation distance of each setting's full outcome distribution from ideal is at most $\epsilon$. Set
$$
 e=4\sqrt\epsilon,\qquad
 w=d^{-2}\sum_R |\langle u|R|u\rangle|\le d ,
$$
where $R$ runs through the $m$-qubit Pauli words and $u$ is the normalized pure Choi vector of the target or its conjugate. The absolute sum is the same for both. The inequality is Cauchy–Schwarz using purity and Pauli orthogonality. The value of $e$ suffices since (3) sums four signed means, each with error at most $2\epsilon$. For $e<1/9$ define
$$
 A=2w\epsilon+\left[\tfrac{522}{8}m+
       441w\binom m2\right]e^2,\qquad B=15me .
$$
For one common orientation the squared Choi fidelity $F=\langle u|J(\mathcal D\mathcal V\mathcal J)|u\rangle$ obeys
$$
 1-F\ \le\ \min\left\{1,\
 \left[\frac{B+\sqrt{B^2+4A}}2+15\sqrt k\,e\right]^2\right\}. \tag{9}
$$
Use the trivial bound one outside that range. In particular this is $O_k(\epsilon)$ for every unitary, including gates with arbitrary relative phases. No positive lower bound on a Choi coefficient is required. The estimate concerns the extended wiring in Section 2. It is not a formal verification of any separate benchmark.

**Proof.** Keep a purification $\Psi$ of the actual operation run after all outside isometries and the outcome-controlled corrections, retaining measurement records in the discarded registers. Write $\Pi=|u\rangle\langle u|\otimes I_{\rm aux}$ for the ideal projector on the extracted qubits, in the orientation of (5), and set $L=\|(I-\Pi)\Psi\|^2$. This run uses the real input sources. We pass to the encoder channels at the end.

For a nonidentity single-site Pauli $P_{ia}$ at site $i$ and axis $a$, let $M_{ia}$ be the measured reflection in the extracted space. Concretely, use the full isometry on the dilated leaf, transport its reflection by that isometry and extend by a reflection on the orthogonal complement. Multiply the $Y$ setting by $\sigma$. At an output leaf also conjugate by the controlled correction and multiply by the recorded sign $\chi_a$. This procedure yields the oriented corrected moments on $\Psi$. Define $\Delta_{ia}=M_{ia}-P_{ia}$. The controlled construction and Section 3 imply
$$
 r_{ia}=\|\Delta_{ia}\Psi\|,\qquad
 (r_{iX},r_{iY},r_{iZ})\le (9e,21e,0)
$$
componentwise. Indeed undoing the correction replaces both terms by the same sign times their precorrection versions, and the leaf marginal before correction is unchanged. Different sites commute, including the mixed products of measured and ideal operators. Identity settings have zero error.

Expand the Pauli polynomial of $\Pi$, with $P$ replaced by $M$, and denote its expectation by $S$. Each oriented coefficient in the observed table differs from ideal by at most $2\epsilon$. Thus $S\ge1-2w\epsilon$. To compare $S$ to $1-L$, expand by the number of replacements.

* For one replacement at site $i$ and axis $a$ the contribution is $\langle\Psi|\Delta_{ia} H_{ia}|\Psi\rangle$, where $H_{ia}=\frac12\operatorname{Tr}_i(P_{ia}|u\rangle\langle u|)$ acts on the other qubits. Every one-qubit marginal of a unitary Choi vector is maximally mixed. In its Schmidt basis at this cut $H_{ia}$ acts as the transpose of the Pauli divided by four on the partner two-space, and is zero off that space. Hence $\|H_{ia}\|=1/4$ and $(H_{ia}-P_{ia}/4)\Pi=0$. Since both single-site operators are reflections, $\operatorname{Re}\langle\Delta_{ia}P_{ia}\rangle=-r_{ia}^2/2$. The absolute contribution is bounded by $r_{ia}^2/8+r_{ia}\sqrt L/2$. Summing gives at most $(522/8)me^2+B\sqrt L$.
* For each Pauli word, group the remaining terms by the first two replacements $i<j$ in site order. Use ideal factors before $j$ except for $\Delta_i$, take $\Delta_j$ at $j$, and leave every later factor measured. This is an exact expansion, with no higher-order remainder. Moving the first difference to the bra and the second to the ket bounds each expectation by $r_{ia}r_{jb}$ since all other factors have norm at most one and commute with both differences. Summing absolute weights gives $441 w\binom m2 e^2$.

It follows that $L\le A+B\sqrt L$. For the final replacement of input sources, use the product of the Bell projections in Section 3 with nonnegative overlaps. The vector distance between products is at most $15\sqrt k\,e$ since $1-\prod c_i\le\sum(1-c_i)$ for overlaps $c_i\in[0,1]$. To realize both products on a common space insert $\widehat W_i$ followed by a dilation of $L_i$ on every input port, taking the inverse on the range with a fixed environment label and an orthogonal label for the fallback. The true product then gives the run above, and the projected product gives exactly the Choi input of the encoders after discarding the auxiliary systems. All subsequent isometries are shared. The triangle inequality on the complement of $\Pi$ gives $\sqrt{1-F}\le\sqrt L+15\sqrt k\,e$. Solving the quadratic proves (9).

**Sharp order.** In an otherwise ideal test, replace the unitary by a mixture of that unitary with probability $1-\epsilon$ and a constant-output channel with probability $\epsilon$. Every conditional setting distribution changes in total variation by at most $\epsilon$. For any local encoding and decoding with no shared side wire, the constant branch still contributes a product of the maximally mixed reference and a fixed output. Its overlap with either unitary Choi vector is $1/d^2$. Thus $1-F\ge\epsilon(1-d^{-2})$ even optimizing extraction. This establishes the linear exponent at fixed $k$, without claiming optimal constants or dimension dependence. The square-root lower bound in Section 6 concerns a nonunitary target and a different metric and data constraint.
