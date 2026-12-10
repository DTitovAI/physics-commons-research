# A quadratic amortized CNOT bound for exact state preparation

Denis Titov · Independent researcher · 11 December 2026

Let $C_\psi(r)$ count CNOT gates for preparing $r$ exact copies of a *specified* pure $m$-qubit state from zero, allowing arbitrary exact one-qubit gates, all-to-all connectivity and any finite clean workspace. Phases of the specified amplitudes can be included exactly. There is an absolute constant $K>0$ such that for all $m\ge1$, every normalized $\psi$ and every integer $r\ge1$,

$$
 C_\psi(r)\le K(m+1)^2(r+2^m).
$$

In particular the limit per copy exists and is at most $K(m+1)^2$. A uniform quadratic cost per copy already suffices for $r\ge2^m$, up to a factor of two in $K$. There are states for which the limit is $m-1$. Its worst-case order between linear and quadratic remains undetermined. Classical precomputation of the circuit is allowed. The exponential batch scale and unspecified absolute constant matter for finite devices.

The affirmative polynomial answer already has two public proofs. Jaime Nistal gives the bound $284(m+1)^4$, including equality of the limiting costs with and without extra qubits. Jing-Hong Han gives a fifth-degree registered proof and mentions a written fourth-degree construction. Han's official checker passed, and the curator subsequently cited Nistal's prior result. The contribution here is the quadratic exponent. We combine an existing short-integer counting circuit with a preparation using a constant number of diagonal operations of width $O(m)$. [PC-307](https://openrsi.foundation/openrsi-physics/#commons/p/PC-307) · [Nistal's record](https://delphi.science/r/palomar/PALOMAR-2026-12-03-000021) · [Han's submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/145) · [Kretschmer, TQC 2023](https://arxiv.org/abs/2212.14399)

## 1. An arbitrary diagonal operation in a batch

For an $s$-bit word, fix $D|x\rangle=e^{i\theta_x}|x\rangle$. For $B\ge 2^{10s}$, Lemma 2 of Koucký and Král gives a bounded-fan-in Boolean circuit of size $O(Bs^2)$ that outputs the binary number $h_x$ of occurrences of **every** word $x$ among $B$ input words. The constant is absolute. Reversibly compute this circuit in fresh wires, retaining all intermediate values. Each AND/OR/NOT gate needs a bounded number of CNOTs and exact one-qubit gates using a fresh target. For example, an AND into zero needs one Toffoli, which has an exact six-CNOT synthesis. Unbounded read fan-out only requires that the same computed bit be available as a control for later gates. Copying it explicitly into each fan-in occurrence also has linear cost in the size of a bounded-fan-in circuit. [Koucký and Král, Lemma 2](https://iuuk.mff.cuni.cz/~koucky/papers/short_sort.pdf) · [Shende, Bullock and Markov](https://arxiv.org/abs/quant-ph/0406176)

On bit $j$ of count $h_x$ apply the single-qubit gate $\operatorname{diag}(1,e^{i2^j\theta_x})$. Reverse the Boolean computation. The net phase is

$$
 e^{i\sum_x h_x\theta_x}=\prod_{i=1}^B e^{i\theta_{x_i}}.
$$

This gives $D^{\otimes B}$ on *every* input, also when entangled with external registers. All counting scratch returns to zero. Computing and uncomputing cost $O(Bs^2)$ CNOTs. Count-bit phase gates are free in this cost model. The histogram identity also appears in Han's submission. Related work on batched QROM studies other resource regimes. [Huggins, Khattar and Wiebe](https://arxiv.org/abs/2506.00132)

Consequently the same cost applies to $B$ copies of each of the following operations on $O(s)$ wires, with $B\ge2^{10s'}$ for the largest actual diagonal width $s'$.

- The reversible lookup $(x,y)\mapsto(x,y\mathbin{\oplus} f(x))$ for any fixed table. Hadamards on all bits of $y$ conjugate this operation to the diagonal sign $(-1)^{y\cdot f(x)}$ on the joint word.
- Any fixed basis permutation $P$. Compute $P(x)$ into an equal-sized zero register, swap registers, and XOR $P^{-1}$ from the first into the second. This restores the second register and implements $P$ on arbitrary input.
- A real plane rotation on a flag through angle $\theta_x$, controlled by the other wires. Every matrix $\left(\begin{smallmatrix}\cos\theta&-\sin\theta\\\sin\theta&\cos\theta\end{smallmatrix}\right)$ has the same eigenbasis. Conjugation by one fixed one-qubit gate reduces the operation to a diagonal phase table, including zero angles and endpoints.

## 2. A constant number of table operations suffices

Write $N=2^m$, $p_x=|\psi_x|^2$, $T=4N$. Assign to each label $x$ the smallest power of two $w_x\ge\max(1,Np_x)$, and put $k_x=\log_2 w_x$. Then $1\le w_x\le N$ and $\sum_xw_x\le3N<T$. In fact the labels with $Np_x\le1$ cost at most $N$ in total, and the others cost at most $2\sum_xNp_x=2N$. No lower bound on the nonzero target probabilities is needed.

Start an $m+2$-bit seed $t$ in the uniform superposition over $0\le t<T$. Split the first $\sum w_x$ addresses into consecutive intervals of lengths $w_x$ in label order. On clean workspace perform the following injection by a basis permutation. Within label $x$'s interval send $t$ to $(v,x,z)=(1,x,t-\mathrm{start}_x)$. For the unused addresses use $(0,0,t)$. Here $z$ has $m+2$ bits and $v$ is a validity bit. The seed can initially occupy the $z$ register. The injection on the $T$ initialized basis states extends to a permutation of all $2m+3$ bits by any bijection on the complementary sets. This permutation therefore uses the constant number of lookups from section 1, even for an irregular distribution.

On valid labels, the conditional $z$ state has its low $k_x$ bits in $|+\rangle$ and the other bits zero. Reversibly look up the bit mask for these positions using $(v,x)$, choosing the zero mask if $v=0$. Apply Hadamards to the selected bits, controlled by the individual mask bits, and erase the mask by reversing the lookup. These $O(m)$ controlled Hadamards cost $O(m)$ CNOTs per copy. The workspace $z$ is now exactly zero for every valid label. This erasure is essential for preserving interference between different labels.

With a fresh flag $q=0$ apply a controlled real rotation whose sine is $\sqrt{Np_x/w_x}$ for valid labels and zero for invalid labels. Call the complete unitary up to here $A$. In the sector $q=1$ its output from zero is exactly

$$
 \Pi A|0\rangle
   =\sum_x\sqrt{w_x/T}\sqrt{Np_x/w_x}\,|1,x,0,1\rangle
   =\tfrac12\sum_x\sqrt{p_x}\,|1,x,0,1\rangle,
 \qquad \Pi=|1\rangle\langle1|_q .
$$

The good sector thus has squared norm $1/4$ for every input table. Put $u=A|0\rangle$. One exact amplitude amplification step gives

$$
 (2|u\rangle\langle u|-I)(I-2\Pi)u=2\Pi u.
$$

Indeed $\langle u,(I-2\Pi)u\rangle=1/2$. Implement the first reflection as $A(2|0\rangle\langle0|-I)A^\dagger$ on its logical registers. All temporary scratch of the lookups is clean at each logical interface. A phase on the all-zero word uses $O(m)$ CNOTs with a reversible AND ladder. A global sign, should it be required for exact vector equality, is available as a one-qubit scalar unitary. The second reflection is just a sign on the flag. Reset the two known bits $v=q=1$ by $X$. Finally apply $e^{i\arg\psi_x}$ to label $x$, with an arbitrary phase at zeros. This leaves $\psi$ and zero workspace, with no measurement or postselection. Coherent quantum rejection sampling and amplitude amplification are established procedures. The dyadic padding above ensures a fixed success probability and a uniformly bounded number of table operations. [Ozols, Roetteler and Roland](https://arxiv.org/abs/1103.2774)

## 3. Gate count and matching qualifications

The number of sequential table calls is an absolute constant, including $A^\dagger$ and the second $A$. A permutation on $2m+3$ bits needs XOR lookups of width at most $4m+6$; the mask, flag and final phase need no greater width. Let $s=4m+6$ and choose $B=2^{10s}$. Execute the **tensor product of the individual** zero and success reflections across the batch. This factors exactly as $B$ copies of the preceding preparation. The initial success probability to amplify for each register is $1/4$; the construction never amplifies a joint success event of probability $4^{-B}$. The batch uses at most $K B(m+1)^2$ CNOTs for an absolute $K$.

For any number $r$ of desired copies, run each diagonal call on $M=\max(r,B)$ words. If $r<B$, pad **each diagonal call alone** with $B-r$ extra zero words. Since a diagonal applied to a zero word returns that same word with its known phase, the padding remains clean. Cancel the common scalar by a one-qubit scalar unitary. Apply all the other logical gates and the individual reflections only to the real $r$ registers. No unwanted copies are produced. This first implementation gives the quadratic asymptotic bound and a finite bound $K_0(m+1)^2\max(r,2^{40m+60})$. Section 4 improves the finite batch scale. Subadditivity gives existence of the limiting cost, equal to its infimum over positive copy counts. For $m=0$, a one-qubit scalar phase on a clean temporary qubit covers a specified global phase with zero CNOTs.

The same *upper* bound on the limit holds even without extra qubits for $m\ge1$, by Nistal's workspace recycling argument. Reserve a fixed number of future zero output registers large enough for one batch's scratch. Prepare earlier output registers in blocks, recycling that scratch. Prepare the reserved registers and any remainder individually at the end, with exact single-copy circuits on their own $m$ wires. The overhead for fixed $m$ is independent of $r$. [Prior no-extra-qubit argument](https://open-quantum-problems.vercel.app/p/A33)

For a lower check take $\psi=\mathrm{GHZ}_m$, $m\ge2$. Draw an undirected edge between the wires of each CNOT, including all ancilla wires. The final vector factors across different connected components. Each GHZ copy has positive bipartite entanglement across every nontrivial split of its $m$ wires, so all its wires belong to a single component. There are at most $r$ components containing output wires, with $rm$ output vertices altogether. Those components require at least $rm-r$ edges in total, counting any ancillas can only increase this minimum. One Hadamard and $m-1$ CNOTs achieve it per copy. Hence $C_{\mathrm{GHZ}_m}(r)=r(m-1)$.

## 4. Reducing the batch to four times the state-vector length

Here is an alternative implementation with $B=4\cdot 2^m$ that proves the opening finite-copy theorem. A **key** is the address used to query a fixed table; its payload may be longer than the key. With at most $B$ queries, a table of at most $B$ entries, keys and payloads of $O(m+1)$ bits, both a batch of reversible XOR lookups and a batch of arbitrary exact diagonal phases cost $O(B(m+1)^2)$ CNOTs.

For XOR lookups, create a marker for each key with its known value. Add the query records and pad to $2B$ records with unused records. Use an oblivious sorting network, comparing by inactive flag, key, then marker-before-query type. Unused records go last. An AKS network has $O(B\log B)$ comparators. Compute each comparison bit reversibly using $O(m+1)$ gates, retain it and swap all record fields controlled by this bit. This implements sorting coherently even on ties or superposed keys. A scan of the sorted list propagates the latest marker's value. Keep each step of the scan in fresh scratch: selecting a new $w$-bit value or its predecessor costs $O(w+1)$ elementary Boolean gates. Copy the value at every active query into a fresh answer lane. Reverse the saved swaps on **that lane alone** to put answers in their query slots. XOR them into the original targets. Reverse the whole temporary computation, leaving all keys, markers and scratch clean. Referencing an input as a control on several successive gates preserves coherence. [Ajtai, Komlós and Szemerédi](https://doi.org/10.1145/800061.808726) · [Boolean circuit comparison costs, section 4](https://iuuk.mff.cuni.cz/~koucky/papers/short_sort.pdf)

For diagonal phases, sort markers *after* queries of the same key. Scan with an integer of $\lceil\log_2(B+1)\rceil$ bits, starting at zero. Increment on an active query; at a marker copy the count into its answer lane and reset the running value. Retain the intermediate scan wires to make reset reversible. After reversing swaps on this lane, the count for each key occupies its original known marker position. Apply the binary count phases from section 1, and uncompute. The scan costs $O(B\log B)$ gates; sorting and unsorting cost $O(B(m+1)\log B)$. Since $\log_2 B=m+2$, the claimed cost follows. Inactive slots have no effect. Only fixed one-qubit phases depend on the continuous parameters.

It remains to ensure that the logical circuit uses tables with at most $B$ keys. Implement the injection of section 2 directly. From the $m+2$ seed bits look up $(v,x,z)$ into fresh zeros. To clear the original seed, look up the starting address for $(v,x)$, using zero when $v=0$. Add this base to $z$ modulo $4N$ in temporary wires, XOR the result into the seed, and uncompute the sum and base. The input seed is now zero for every encoded address, including unused addresses mapped to $(0,0,t)$. This is an ordinary reversible circuit also on the rest of the Hilbert space, so its inverse is available in amplification. Binary addition needs $O(m+1)$ gates per word using a carry computed per bit and then uncomputed. The mask lookup has key $(v,x)$, the rotation in its eigenbasis has key $(v,x,q)$, and the phase for the target has key $x$. Every key has at most $m+2$ bits and every payload is $O(m+1)$ bits. This version never looks up an arbitrary permutation on the doubled logical word.

Use blocks of up to $B$ active copies. Each block uses a constant number of these table passes, plus $O(B(m+1))$ other CNOTs. For any $r\ge1$ this costs at most $K_1(m+1)^2B\lceil r/B\rceil\le K_1(m+1)^2(r+4\cdot2^m)$. Taking $K=4K_1$ proves the advertised uniform bound. Replacing AKS by an elementary bitonic network in the same construction gives a cubic per-copy upper bound at the same batch scale and a direct small-instance test of the routing logic.

## 5. Coherent preparation conditional on a quantum address

Fix an arbitrary family of normalized $m$-qubit states $\psi_b$ indexed by $a$-bit strings $b$. The isometry $|b\rangle|0^m\rangle\mapsto |b\rangle|\psi_b\rangle$ also has amortized CNOT cost $O((a+m+1)^2)$ per use, with clean scratch. This holds on superpositions, including addresses entangled across the batch or with an external system.

Build the intervals and the injection separately for each $b$, keeping $b$ unchanged. Add $b$ to the lookup controls for the seed, base, mask, flag angle and output phase. Each address block has success probability exactly $1/4$. In the amplification step reflect about zero on the *work* registers, tensored with the identity on the address. Every operation preserves the address and effects the same amplification identity on its own block. The final scratch is zero and no address-dependent global phase is introduced; the phase on each output label is its prescribed target phase. Linearity extends the conclusion to entangled address inputs. The finite implementation now has keys of at most $a+m+2$ bits and $O(a+m+1)$-bit records, yielding $O((a+m+1)^2(r+2^{a+m}))$ CNOTs. The isometry retains the control register.

## 6. Why a large batch is necessary for generic states

A parameter count bounds the range of copy counts where the uniform upper estimate can yield a quadratic cost per copy. For almost every $m$-qubit pure state, $m\ge2$, simultaneously for every $r\ge1$,

$$
C_\psi(r)\ \ge\ \max\left\{r(m-1),\ \left\lceil(2^{m+1}-2)/12\right\rceil\right\}.
$$

Almost every pure state is entangled across every nontrivial cut, since the product states across each of the finitely many cuts have smaller dimension. The connectivity argument in section 3 therefore proves the first term. For the second, fix a circuit topology with $k$ CNOTs. At most $2k$ wires participate. Every output wire must participate for a state entangled across every cut. An isolated ancillary wire has no effect on the reduced output. Combine consecutive single-qubit gates on each participating wire between CNOTs, and ignore global phases. The total number of single-qubit slots is at most $2k+2k=4k$, since there is one initial slot per wire plus one slot per CNOT incidence. At most $12k$ real parameters remain. The reduced state on the first copy is a smooth function of these parameters. Its image has Hausdorff dimension at most $12k$. Intersecting it with the manifold of pure states cannot increase that dimension. If $12k<2^{m+1}-2$, the image covers a set of pure states of measure zero. The union over gate topologies, ancillary wire counts, $k$ and $r$ is countable. This proves the bound. The argument uses the standard circuit parameter count. [Kretschmer](https://arxiv.org/abs/2212.14399)

Consequently a bound of $D(m+1)^2$ gates per copy, with fixed $D$, requires $r\ge(2^{m+1}-2)/(12D(m+1)^2)$ for generic target states. Section 4 supplies a sufficient batch size $r=2^m$ up to the absolute cost constant. The necessary and sufficient exponential scales agree up to a polynomial factor. The optimal limiting per-copy exponent remains open.
