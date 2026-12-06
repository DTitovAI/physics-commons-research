# Completing the three-qubit memory proof

This section continues [the stream lemma](README.md). It proves the two-stream claim and its graph consequence.

## Removing a local check

Pad to three qubits per side. If the retained branch has output Schmidt rank one, the output is a stabilizer pole. Otherwise its input subspace on six qubits has five independent signed stabilizer checks. When a check lies entirely on one register, measure it first. The resulting pair on that side lies in $K_2$ by the stream lemma. Absorb the Clifford in a decomposition of $K_2$ into the remaining operation. We are left with a $K_3$ register and at most two independent single-qubit inputs. This case can be evaluated as a single stream. Indeed a pure five-to-one branch has at least four independent input checks. Restricting them to the last fresh qubit leaves a kernel of dimension at least two. Perform one such check on the first four qubits, decode to three, then append the last qubit and finish. Smaller cases can be padded by poles. This also deals with a $B_3$ term containing a pole on either side, since that pole can be absorbed before choosing the checks.

It remains to merge a pair of states from the following list, up to individual three-qubit Cliffords. State 0 is the positive triple corner. States 1–5 are $A,B,C,D,E$. It suffices to check the 21 unordered pairs and the input subspaces without any local check.

## The Bell basis covers every remaining subspace

On Pauli labels the five-dimensional stabilizer projects injectively to both six-dimensional symplectic spaces. Its projections are hyperplanes. Their induced isomorphism preserves the alternating form because the joint stabilizers commute. It extends to a symplectic map of the full spaces. Indeed, for one vector outside the first hyperplane, prescribe on the second hyperplane its pairings with all images. The nondegenerate ambient form realizes that functional. The vector thus chosen is outside the second hyperplane since its pairing with the one-dimensional radical is nonzero. This gives the extension.

Every extended map lifts to a Clifford up to Pauli signs. The graph of the extended map is a full commuting space. Its simultaneous eigenbasis consists of maximally entangled stabilizers, since no nonzero graph label vanishes on one side. Up to a relative Clifford it is the Bell basis
$$
|L\rangle=(P_L\otimes I)|\Phi\rangle,\qquad |\Phi\rangle=8^{-1/2}\sum_{j=0}^7 |j,j\rangle .
$$
Every character of the five-dimensional subgroup extends in exactly two ways. Thus a signed subspace to test is the span of two distinct Bell labels. A Clifford encoding may choose another logical frame. A joint Bell stabilizer distinguishing the two labels acts as logical $Z$. A Pauli on the first side translating one label to the other anticommutes with that stabilizer, commutes with their common checks, and acts as logical $X$ or $Y$ up to sign. The phase of this interchange is a fourth root of unity, so the two transverse magnitudes are the absolute real and imaginary parts of the off-diagonal element, each multiplied by two. A different Clifford lift with the same symplectic labels merely permutes Bell labels and multiplies the basis vectors by fourth roots of unity. The exhaustive pair test is invariant under these choices.

## Calculation and exact comparison

Use unnormalized Pauli arrays $u,v$. For symplectic frame $F$, put $b_i=\epsilon_i(-1)^{|x_i\land z_i|}v_{F i}$, where $\epsilon_i$ is the lift sign and the other sign is the transpose. For each label $L$ and nonzero difference $K$ compute
$$
D_L=\sum_i(-1)^{[L,i]}u_i b_i,\qquad
H_{L,K}=\sum_i(-1)^{[L,i]} i_{\rm c}^{\,f(i,K)}u_i b_{i\oplus K},\quad i_{\rm c}^2=-1 .
$$
The bracket denotes the symplectic form. These are the diagonal and, up to a fourth root of unity, the $L,L\oplus K$ matrix element, with a common positive factor omitted. This follows by moving the second Pauli through $|\Phi\rangle$ by transposition and using $P_{L\oplus K}\propto P_L P_K$. [bridge_main.inc](bridge_main.inc) evaluates the character sums by a Walsh transform.

Let $D=D_L+D_{L\oplus K}$, $x=2|\Re H|$, $y=2|\Im H|$, $z=|D_L-D_{L\oplus K}|$ and $m=\min(x,y,z)$. For every retained case the exact tests are
$$
D>0,\qquad a(x+y+z)\le3D,\qquad x+y+z+(a-3)m\le D .
$$
The last inequality implies membership in $K_1$. Subtract $am/D$ times the corner with matching signs, then express the remaining coordinates as nonnegative multiples of the corresponding poles. Their total weight together with the corner is at most one. Fill any slack by the maximally mixed state.

[bridge.cpp](bridge.cpp) generates all 1,451,520 binary symplectic frames by assigning the images of the six basis generators, preserving all pairings and independence. For each state it finds permutations that preserve its Pauli vector under a legitimate Clifford lift up to a Pauli character. The numbers of such permutations are 162, 24, 24, 24, 6 and 2. A frame is skipped only if composition on its two sides by these actual state symmetries produces a lexicographically smaller frame. Iterating strict descents terminates. This leaves 680,684 representative frames across the 21 pairs. Each one requires $\binom{64}{2}=2016$ label pairs. [The recorded run](reference-bridge.log) checks **1,372,258,944** pairs, with no violation, no zero denominator and no equality on the face test in this nonlocal part. There can be equality in the local part.

All signs use integers in $\mathbb Z[\sqrt7]$. The largest absolute input coefficients are 364 and 64. A single product is bounded componentwise by $(161168,46592)$. Each transformed entry sums at most 64 such products. The subsequent sums, differences and multiplications by $\sqrt7$ fit signed 32-bit components and squared comparisons use signed 64-bit integers. For example each component after summing the three absolute coordinates is at most 384 times the respective product bound. The reproduction script enables a signed overflow trap. Floating point is used to print illustrative ratios only.

## Graph ordering

Consider a pure Choi graph including the output. Choose an order with every prefix cut of binary rank $\le3$. For a cut with cross adjacency $M$ of rank $d$, the cross phase in the graph amplitude factors as $(-1)^{(U^\top x)\cdot(V^\top y)}$ for $M=UV^\top$. It has Schmidt rank $2^d$. The internal phases are local with respect to the cut. For background see [Hein et al.](https://arxiv.org/abs/quant-ph/0602096).

Process input vertices from the left up to the output, and independently from the right up to the output. At each cut, isolate the already processed side's Schmidt support. That support is a stabilizer code, and a Clifford encoder $J_j$ embeds $d_j$ qubits into the first $j$ sites. It lies inside the previous support tensored with the new site, by taking partial traces. Thus $(J_{j-1}^\dagger\otimes I)J_j$ is a stabilizer isometry, and its adjoint contracts the previous register and the new input to $d_j\le3$ qubits. For a Choi-state contraction one can conjugate the encoders throughout, since the inputs on a Choi tensor enter transposed. Complex conjugation preserves Clifford maps and the input set. At the center the remaining tensor is a stabilizer map from the two compressed registers to one qubit. The two-stream claim applies. For a graph state the rank of its cross-phase matrix is $2^d$ because the $2^d$ distinct row characters are mutually orthogonal. Since local Clifford changes preserve each Schmidt rank, this cut argument holds for every locally equivalent representation. This also explains why a graph with no such ordering is still only a candidate.

## Reproduction and scope

Use `PYTHON=python3 sh reproduce.sh` in this folder with C++17 and Python 3.10 or later. The core closure checker uses only the standard library. NumPy runs the additional separation and complex-matrix tests. Set `JOBS` between 1 and 8, default 2. [independent.py](independent.py) constructs explicit density matrices, projects all 756 old-register checks, computes 756 fresh-qubit steps using an explicit controlled gate, and directly evaluates all 2,016 pairs in one extremal frame per unordered pair of states. These 42,336 comparisons check the formulas on the recorded extremal frames, with possible changes in the choice of tied frames. The universal merger claim relies on the exhaustive integer run.

No enumeration of all 12–29 input codes is implied. In particular a step that keeps four qubits, two fresh inputs arriving jointly beyond the stated cut bound, or extra entangled resources can fall outside the theorem. The problem-specific checker accepts explicit protocols. It cannot certify this exclusion theorem.
