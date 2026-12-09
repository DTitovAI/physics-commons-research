# Exact preparation with bounded one- and two-qubit Pauli coefficients

Denis Titov · Independent researcher · 9 December 2026

## Model and statements

Set $\hbar=1$. On the $N$ output qubits we may choose piecewise-constant real coefficients of magnitude at most one for every one-site Pauli matrix and every product of two Pauli matrices on distinct sites. Product inputs and the coefficients may depend on $N$. There are no additional systems, measurements, zero-duration pulses or discarded spins. Time is the sum of physical pulse durations. Write $G_N=(|0^N\rangle+|1^N\rangle)/\sqrt2$ and $W_N=N^{-1/2}\sum_j |j\rangle$, where $|j\rangle$ has its single excitation at site $j$.

**Theorem 1.** There is an exact preparation of $G_N$ in $O((\log N)/\sqrt N)$ time. All initially auxiliary roles are filled by qubits of the final cat. The same circuit encodes an unknown seed in the repetition subspace, up to a known phase correctable in time at most $\pi/N$.

**Theorem 2.** If each Hamiltonian preserves the single-excitation subspace, the minimum time for $W_N$ from a pure product input is squeezed, for $N\ge3$, between
\[
 t_0=\frac{\arccos(1/\sqrt N)}{2\sqrt{2(N-1)}}\quad\text{and}\quad
 t_0+\frac{\pi}{8(N-2)} .
\]
In particular its leading constant in units of $N^{-1/2}$ is $\pi/(4\sqrt2)$. The construction for the upper bound also applies when all controls are allowed. The lower bound in Theorem 2 uses the invariant sector.

## 1. An exact conditional copy with a reused pool of spins

Use $X,Y,Z$ with $Z|0\rangle=|0\rangle$. Write $|y\rangle=(|0\rangle+i|1\rangle)/\sqrt2$. Suppose $k$ controls already span the logical basis $|0^k\rangle,|1^k\rangle$. We want the logical bit to flip each of $k$ fresh target qubits. Use $k$ reference spins in $|y\rangle$ and $r$ separate bus spins in $|y\rangle$ for each target. These roles are disjoint. Assume $k\sin(\pi/(2r))\le1$.

First compute two Pauli directions $P,Q$ for the bus. Put
\[
 \eta=\sin(\pi/(2r)),\qquad a=\arcsin\sqrt{k\eta},\qquad b=\arcsin\sqrt{\eta/k}.
\]
Consider $U=e^{-iaX}e^{-ibY}e^{iaX}e^{ibY}$. Conjugating $Y$ by the first $X$ rotation gives a unit axis whose $Y$ component is $\cos 2a$. Consequently $\det U=1$ and
\[
 \tfrac12{\rm tr}\,U=\cos^2b+\sin^2b\cos 2a
 =1-2\sin^2a\sin^2b=\cos(\pi/r).
\]
Its two eigenphases are $\pm\pi/r$. Pick a unitary $V$ sending either normalized eigenvector to $|y\rangle$ and use $P=VXV^\dagger$, $Q=VYV^\dagger$. This is a choice of the physical interaction axes. Applying a separate $V$ pulse is unnecessary. Both axes have real Pauli components of magnitude at most one. A scalar commutator allows any eigenbasis.

Let $C$ be the $k$ controls, $R$ the $k$ references and $B_j$ the disjoint set of $r$ bus spins for target $j$. Define two admissible Hamiltonians
\[
 A=\frac12\left(\sum_{u\in R}Y_u-\sum_{c\in C}Z_c\right)
                 \sum_j\sum_{v\in B_j}P_v,\qquad
 B=\frac12\sum_j (I-X_j)\sum_{v\in B_j}Q_v.
\]
In $A$, each pair occurs once with coefficient at most $1/2$ in absolute value. In $B$, each bus spin occurs in just one target group, so even its one-site coefficient is at most $1/2$. The references supply the offset $k$ on their known joint state using permitted two-site terms.

In chronological order apply $-B,-A,+B,+A$ for times $b,a/k,b,a/k$. The reference spins remain in the $+1$ eigenspace of $Y$. In either logical $Z$ branch the first factor of $A$ is zero or $k$. In the two $X_j$ branches the target factor of $B$ is zero or one. If either control is off, the four rotations cancel on that bus spin. If both are on, their product is $VUV^\dagger$, which returns the spin to $|y\rangle$ with phase $\exp(\pm i\pi/r)$. Using the same axes for the $r$ spins gives total phase $-1$ on that branch. Thus each target undergoes $X_j$ precisely on logical $|1^k\rangle$. This checks all target $X$ eigenvalue strings simultaneously and is valid on coherent superpositions of the logical bit. Every reference and bus spin factors out in its initial state. The time of this operation is $2(a/k+b)$.

## 2. From one qubit to the full register

For $N\ge64$ choose $K$ as the largest power of two at most $\sqrt N/4$. Reserve $K$ sites for a seed and its successive copies, a second set of $K$ references, and a pool of $M=N-2K$ bus spins. The $K-1$ future copies start in $|0\rangle$. All $N-K$ reference and bus spins start in $|y\rangle$.

For $k=1,2,4,\ldots,K/2$ perform the conditional copy above using $k$ references, $k$ new targets and $r=\lfloor M/k\rfloor$ bus spins per target. Any unused bus spins are idle. This doubles the logical block each time. We have $M\ge N/2$, $r\ge N/(4k)$ and $k\le\sqrt N/8$. Hence $k\eta\le 2\pi k^2/N\le\pi/32<1$. Since $\arcsin x\le\pi x/2$ on $[0,1]$, each doubling costs
\[
 2(a/k+b)\le 2\pi\sqrt{\eta/k}\le 2\pi\sqrt{2\pi/N}.
\]

For the last operation use $H=\sum_{c\in C,t\notin C} Z_cX_t$ with the $K$ final controls and unit coefficients. In time $\pi/(4K)$ a target undergoes $e^{-i\pi X/4}|y\rangle=|0\rangle$ on branch zero and $e^{i\pi X/4}|y\rangle=i|1\rangle$ on branch one. Thus all $N$ physical qubits are in the output. Start the seed in $(|0\rangle+i^{-(N-K)}|1\rangle)/\sqrt2$ to obtain precisely $G_N$. For an unknown input, a final uniform $Z$ field adjusts the branch phase in time less than $\pi/N$ because the logical energy difference is $2N$. The chosen product input already compensates this phase for state preparation. With $m=\log_2 K$, the exact schedule takes
\[
 \sum_{j=0}^{m-1} 2(a_{2^j}/2^j+b_{2^j})+\pi/(4K)
 \le 2\pi\sqrt{2\pi/N}\log_2 K+2\pi/\sqrt N .
\]
The empty sum and the one-control final operation cover $K=1$. One may use the one-control operation directly for $2\le N<64$.

For a finite comparison, take $N=4096$, $K=16$, $M=4064$. Here $r=M/k$ at every doubling, so $\eta\le\pi k/(2M)$. The integral for $\arcsin x$ gives $\arcsin x\le x/\sqrt{1-x^2}$ for $0\le x<1$. The square of each doubling time is therefore at most $16[\pi/(2M)]/[1-64\pi/(2M)]<(2/25)^2$, using $\pi<22/7$. The complete time is below $4(2/25)+(22/7)/64<0.37<\pi/8$. Direct evaluation gives approximately $0.36387438$. The catalogue's single-control construction takes $\pi/4$ in the same units.

## 3. Sharp leading time for a sector-preserving W protocol

If the single-excitation space is invariant for Hermitian $H(t)$, unitarity preserves that space and its orthogonal complement in either time direction. A pure product input yielding $W_N$ must lie in the sector. Its total excitation variance is the sum of the on-site Bernoulli variances, so each factor must be a number eigenstate and precisely one site $c$ is occupied.

In the one-excitation basis, for a leaf $j$ and with site $c$ written first, the hopping matrix element is
\[
 H_{jc}=J^{xx}+J^{yy}+i(J^{xy}-J^{yx}).
\]
All other terms have zero matrix element between these two basis states. Thus $|H_{jc}|\le2\sqrt2$. If $p(t)$ is the central-site probability, Cauchy–Schwarz applied to its probability current gives
\[
 |\dot p|\le 4\sqrt{2(N-1)}\sqrt{p(1-p)}.
\]
Integrating the angular variable $\arccos\sqrt p$ from $p=1$ to $1/N$ gives the lower bound. For measurable controls, the probabilities are absolutely continuous. One can first clip $p$ to $[\epsilon,1-\epsilon]$, integrate the bounded angular speed and take the limit as $\epsilon$ tends to zero.

For the matching upper bound pulse the star
\[
 H_\star=\sum_{j\ne c}(X_cX_j+Y_cY_j+X_cY_j-Y_cX_j).
\]
The raising-pair and lowering-pair terms cancel. Write $|u\rangle$ for the normalized uniform superposition on the leaves. The subspace spanned by $|c\rangle,|u\rangle$ evolves as a two-level system with $\langle u|H_\star|c\rangle=(2+2i)\sqrt{N-1}$. At $t_0$ its center amplitude is $1/\sqrt N$ and each leaf amplitude is $e^{-i\pi/4}/\sqrt N$. Apply $-\sum_{j\ne c}Z_c Z_j$ for $\pi/[8(N-2)]$. The center energy is $N-1$ and each leaf energy $3-N$, yielding the required positive relative phase $\pi/4$ on the leaves. The result is exactly $W_N$ up to a global phase. Taking the large-$N$ limit proves the stated constant.

## 4. Scope and prior work

The public problem requests the optimal time scaling of **both** fixed target states without extra qubits. Its starting constructions give constant time for exact GHZ and order $N^{-1/2}$ for exact W. Chen, Lucas and Yin discuss these examples and correlation-growth lower bounds. Yin's exact single-CZ spin-bus protocol (Sec. 4.2 and SM Thm. 6.4) and earlier spin-ensemble geometric phase gates are essential antecedents. Fenner and Wosti give an exact constant-depth spin-exchange fanout with encoded logical qubits. Our construction combines a four-pulse branch condition with a repeated logical control of size $k$, an explicitly bounded reference field, and a changing allocation of the same output spins. The cost estimate accounts for each of these operations. The faster approximate GHZ constructions of Yin and of Shou and coauthors have an allowed nonzero error. The sector optimum for W leaves open protocols traveling outside that sector.

The gap between the stated exact GHZ upper bound and the catalogue's $\Omega(\log N/N)$ lower bound remains open. We seek mathematical review of a partial result. Our numerical and symbolic verification programs accompany the derivation. The numerical tests use a small schedule where state-vector simulation is feasible; the proof covers every size.

- [Physics Commons PC-3082](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3082)
- [Chen, Lucas and Yin, *Speed limits and locality in many-body quantum dynamics*, Sec. 9.1](https://arxiv.org/html/2303.07386)
- [Yin, *Fast quantum computation with all-to-all Hamiltonians*, exact single gate and approximate circuit constructions](https://arxiv.org/html/2509.25345)
- [Shou et al., *Fast GHZ encoding with $1-o(1)$ fidelity*](https://arxiv.org/abs/2608.26241)
- [Proctor, Dooley and Kendon, spin-coherent geometric phase gates](https://arxiv.org/abs/1402.6674)
- [Fenner and Wosti, *Quantum Fanout and GHZ states using spin-exchange interactions*](https://arxiv.org/abs/2502.10602)
