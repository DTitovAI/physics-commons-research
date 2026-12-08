# When packing qubits into photons helps, and a cost of separating the active bits

Denis Titov (DTitovAI), Independent researcher · 8 December 2026  
[PC-5651](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5651) · [Context, sources and tests](README.md)

## 1. Operation, hardware and scores

Consider $m\ge1$ parallel, disjoint blocks. Each has $2q$ logical qubits, $q\ge2$. The operation in each block is CZ on two designated bits, tensor identity on all remaining bits. Equivalently it multiplies a basis state by $-1$ exactly if both designated bits are one. The other bits, called spectators below, may contain arbitrary quantum information. The comparison is for the **whole logical operation**, not a test on a fixed spectator state.

Fix the input and output ports in each implementation at the outset.

* **Rails.** One dual-rail photon per bit. Only the two active photons interfere.
* **Packed, together.** Two path-encoded photons with $d=2^q$ modes in each of two disjoint banks. The first photon carries both active bits. The second is idle.
* **Packed, split.** Same dimensions, but each photon carries one active bit. All $d$ modes in a bank are used. We allow arbitrary local mode unitaries and analyze the cost of the required inter-bank operation.

These are native input encodings. We assume the inputs can be prepared directly in them with the faults stated below. Packing arbitrary already supplied dual-rail photons is not a free operation in this comparison. The first two layouts use $4q$ and $2d$ signal modes per block respectively before dump modes. The gate family tests layout and preservation of the remaining qubits even at depth one. It does not model an arbitrary circuit by multiplying the fidelities of its gates.

Write $T$ for the target unitary on a block of dimension $N=d^2$, and $K_j$ for the Kraus operators of its accepted map on the logical space. Use normalized maximally entangled signal-reference input, and report
$$
 p=\frac{\sum_j\|K_j\|_F^2}{N},\qquad
 F=\frac{\sum_j|\operatorname{Tr}(T^\dagger K_j)|^2}{N^2p}\quad(p>0). \tag{1}
$$
These are success probability and conditional process fidelity, obtained by the norm and the target overlap of the accepted Choi state. $pF$ is a joint score only. This convention weights inputs as in the Choi test, without renormalizing each input separately. It is not a worst-case metric. A coincidence gate here uses the one-photon-per-bank output sector, which can be selected at terminal readout. We do not treat this as a nondestructive herald for a later gate. For a destructively detected output (1) refers to the selected state just before data detection, accessible by tomography.

The noise model is explicit so the comparison can be evaluated with different device parameters. For dimension $D=2,d$ take:

* Per-photon probability $s_D$ of correct loading and remaining in the valid paths through readout, including detection efficiency. This can be a product of preparation, transmission, no-leakage and readout factors. These are independent, state-independent erasures, with missing photons, leakage and wrong occupation rejected. No dark counts, extra photons or return from leakage.
* Independent path dephasing on the logical input of each surviving carrier, $\mathcal D_D(X)=\alpha_D X+(1-\alpha_D)\operatorname{diag}(X)$, $0\le\alpha_D\le1$. This includes preparation and phase decoherence. For the diagonal accepted operations here, such stages on either end combine by multiplication of the $\alpha$ parameters. In the packed case this damps any two different paths once per stage, even when they differ in many logical bits.
* A two-photon overlap $v$ for the rail gate, and a phase calibration error $\theta$ for the packed local gate. Common and independent phase errors across blocks are distinguished below. No implicit noise-free converters, and no empirical values are inferred from the literature.

## 2. An obstruction in the split layout

Consider one passive optical network with vacuum ports, two signal photons and $k$ extra photons supplied as a product of single-photon creation operators, with all auxiliary and signal input ports disjoint. Extra photons in the same mode are allowed with the usual normalization. Postselect on one photon in each data bank and any accepted number patterns elsewhere. Mode permutations, phases, attenuation by vacuum ports and final local passive corrections are allowed. The argument is for a fixed passive network and terminal selection. It does not require a fixed success probability for different logical inputs. It excludes interacting emitters and other sources of nonlinearity.

**Theorem.** With $r=d/2$, the conditional fidelity satisfies
$$
 F\ \le\ 1-\frac{(d-2)(r-k)_+}{d^2},\qquad x_+=\max(x,0). \tag{2}
$$
Thus any nonzero-probability exact implementation needs at least $d/2$ extra product photons. More generally one can replace $k$ in the bound by the dimension of a one-particle mode space supporting the entire auxiliary state. That dimension can exceed the particle number for entangled auxiliary inputs. In particular (2) is not a photon count bound on arbitrary pre-entangled resources.

**Proof.** Write the target as
$$
 T=P_0\otimes I+P_1\otimes Z,
$$
where the control projectors have rank $r$ and the target sign $Z=Z^\dagger$ is a traceless unitary. Fix a fully resolved accepted outcome off the data banks and its logical map $K$. Work first with indistinguishable photons. Let $U$ be the span in the first output bank of the propagated auxiliary one-particle modes, projected into that bank. Then $s=\dim U\le k$. For a unit vector $\ell\in U^\perp$, contract that bank with $\langle\ell|$. The resulting row of the map has the form
$$
 K_\ell(x\otimes y)=a_\ell(x)D y+b_\ell(y)C x . \tag{3}
$$
Indeed commute the annihilation operator in mode $\ell$ through the output creation operators. Its commutators with all auxiliary creators vanish. Removing the first signal creator leaves a linear function of $y$ after all the other projections. Removing the second leaves one of $x$. This is an identity of amplitudes on the full logical space. Bosonic normalization factors can be included in $C,D$. The same reasoning works for a superposition in the fixed supporting mode space by linearity.

Choose a $(d-1)$-dimensional subspace $Y$ inside $\ker b_\ell$, arbitrary of that dimension if $b_\ell=0$. After restriction to $y\in Y$, (3) has rank at most one under the flattening with the first input index on one side and the second input and second output on the other. In the same flattening the ideal row has two terms,
$$
 (\ell^\dagger P_0)\otimes I|_Y+(\ell^\dagger P_1)\otimes Z|_Y .
$$
The first factors are orthogonal with squared lengths $w_i=\|P_i\ell\|^2$. The two second factors have Hilbert–Schmidt Gram matrix with diagonal $d-1$ and off-diagonal $\operatorname{Tr}(\Pi_Y Z)$ of modulus at most one, since $Z$ has trace zero and $\Pi_Y$ has codimension one. The Gram matrix dominates $(d-2)I$. In the normalized first factors the squared singular values are the eigenvalues of that Gram matrix sandwiched by $\operatorname{diag}(\sqrt{w_0},\sqrt{w_1})$ (up to conjugation). The smaller is at least $(d-2)\min(w_0,w_1)$, also valid if a factor vanishes. A rank-one approximation loses at least this much squared Frobenius norm by singular value decomposition. Restricting a row to $Y$ cannot increase its error. Therefore for every complex scalar $z$,
$$
 \|T_\ell-z K_\ell\|_F^2\ge (d-2)\min(w_0,w_1).
$$
If $k\ge r$ the claimed estimate is trivial. Otherwise diagonalize the compression of $P_0$ to $U^\perp$ and mix that orthonormal eigenbasis by a flat Fourier unitary of order $d-s$. In the resulting basis each $w_i$ is constant over the basis, since $P_1=I-P_0$. The sum of the minima is
$$
 \min_{i=0,1} \operatorname{Tr}(\Pi_{U^\perp} P_i)\ge r-s\ge r-k .
$$
Sum the orthogonal row errors, using the possibly different $Y$ for each row. This gives $\|T-zK\|_F^2\ge(d-2)(r-k)$. The minimum over $z$ for a nonzero branch is $d^2-|\operatorname{Tr}T^\dagger K|^2/\|K\|_F^2$. Dividing by $d^2$ gives (2) for that branch. Equation (1) averages the branch fidelities with positive weights proportional to their squared norms, proving the result.

One may refine unobserved internal labels of photons into a fixed product basis on the two outgoing banks and resolve the other modes. For each such row computation, the projection of every propagated auxiliary wavefunction into the first bank **at the selected label** gives one vector, so its span still has dimension at most $k$ for product sources. This covers product wave packets independent of the encoded bits, including mixed preparations by convexity. Input and output path dephasing is a mixture of local phases and can be absorbed into the passive network branch by branch. Flagged erasures cannot improve (2). No assertion is made for other logical noise models or for an adaptive computation with a separately prepared resource of uncounted mode support.

For $d=4$ the upper bounds are $3/4$ at $k=0$ and $7/8$ at $k=1$. For $d=8$ at $k=0$ the bound is $5/8$. Decreasing the success probability does not remove them. No tightness of these particular fidelity ceilings is assumed. At $d=2$ the obstruction vanishes, consistent with the ordinary coincidence gate.

## 3. A matching order of auxiliary cost

Here is a constructive check that the order in $d$ of the exact gate resource bound is attainable, with small success probability. Use the [KLM nonlinear sign primitive](https://arxiv.org/abs/quant-ph/0006088), for which the following transfer matrix on the signal mode and a single photon port suffices:
$$
 \begin{pmatrix}t&u\\u&1/2\end{pmatrix},
 \qquad t=1-\sqrt2,\quad u=2^{-1/4}.
$$
Its eigenvalues are $1,1/2-\sqrt2$. A rotation to the eigenbasis, a coupler of amplitude $1/2-\sqrt2$ to vacuum on the second eigenmode and the inverse rotation implement the contraction. Select one photon in the auxiliary output and none in the vacuum output. On $n=0,1,2$ signal photons the amplitudes are $t^n/2+n t^{n-1}u^2$, omitting the second term at zero. Either the auxiliary photon returns or one of the $n$ signal photons replaces it. These values are $(1,1,-1)/2$. A balanced coupler on two selected rails, this primitive on each output, and the inverse coupler give a sign on double occupation of the input pair with common amplitude $1/4$. Indeed $|1,1\rangle$ bunches into the two terms with a doubly occupied rail. Vacuum and one-photon states get no sign. This is a heralded controlled sign with success $1/16$ on the relevant subspace. The common amplitude also applies when a photon is on a spectator rail.

Supply one extra dual-rail flag photon in $|+\rangle$. Apply such controlled signs from the $r$ paths with control bit one to the flag's one rail, then a Hadamard on the flag. This writes the control bit into the flag, because exactly one path in the control bank is occupied. Apply the $r$ controlled signs from the other bank's active paths to the same flag rail. Finally project the flag onto $|+\rangle$, accepting that one outcome. For input bits $a_0,b_0$ the final flag contraction gives $(-1)^{a_0 b_0}/\sqrt2$. Other bits are untouched. There are $2r=d$ controlled signs. All auxiliary outputs other than the flag are left untouched after use. Their detections can be delayed until the end, so there is a single passive network and no feedforward or intermediate projection on the data.

Thus, for the **minimum extra product-photon number for exact positive-probability implementation** in this model,
$$
 d/2\ \le k_{\min}\le 2d+1,\qquad
 p_{\rm construction}=16^{-d}/2
$$
in the ideal case. This is linear in the path dimension and exponential in the number of bits packed per photon. It does not optimize success. If each auxiliary photon survives with probability $s_{\rm aux}$, the helpers are otherwise ideal and data have only the erasures and dephasing specified in Section 1, then
$$
 p_S=s_d^2 s_{\rm aux}^{2d+1}16^{-d}/2,\qquad
 f_S=[\alpha_d+(1-\alpha_d)/d]^2 .
$$
All photons are counted on success, so an erasure cannot be accepted in this model. The ideal conditional map is a scalar times the target, and the Choi fidelity of dephasing on one $d$-mode bank is $\alpha_d+(1-\alpha_d)/d$. This is one specific split implementation. The obstruction (2) also applies to unknown networks with fewer helpers.

## 4. Rail and packed-local compilations

**Rail gate.** Write $a\in[0,1]$, $b=1-a$. Use a coupler with real transfer matrix having diagonal $\sqrt a$ and off-diagonals $\sqrt b,-\sqrt b$ on the two one rails. Couple each zero rail to a dump mode with retained amplitude $\sqrt a$. In the accepted sector the direct amplitude is $a$ on every basis state. Only $11$ also contributes an exchange amplitude $-b$. For internal wave packets $u_1,u_2$ the overlap between direct and exchanged tags is $v=|\langle u_1|u_2\rangle|^2$. Tracing the tags, with $P=|11\rangle\langle11|$, gives
$$
 X\longmapsto a^2 X + b^2 PXP -vab(PX+XP).
$$
Precede this by the independent dephasing of Section 1. Put
$$
 p_0=(4a^2-2vab+b^2)/4,\qquad
 p_R=s_2^{2q}p_0,\qquad
 f_R=\frac{4a^2-2vab(1-2\alpha_2-\alpha_2^2)+b^2}{16p_0}
       \left(\frac{1+\alpha_2}{2}\right)^{2q-2}. \tag{4}
$$
To derive this use the target signs $h=(1,1,1,-1)$ and sum the Choi matrix entries weighted by $h_i h_j$ on the active pair. Dephasing weights the entries by $\alpha_2^{\operatorname{dist}(i,j)}$ for Hamming distance. The signed sum of the dephasing weights is $4$ since the off-diagonal pairs at each distance cancel. The signed sum along the $11$ row is $1-2\alpha_2-\alpha_2^2$. The diagonal gives $4p_0$, and each spectator photon contributes the one-bit dephasing fidelity. For $a=1/3$, $v=\alpha_2=1$, the conditional gate is exact with optical success $1/9$, the [coincidence-basis gate](https://arxiv.org/abs/quant-ph/0112088). For imperfect interference success may depend on the input. Equation (4) uses exactly the success test of (1).

**Together.** Phase shift the $d/4$ paths on the first bank with both designated bits one by $\pi+\theta$. No two-photon interference is required. Relative to the ideal, the normalized trace on that bank is $(3+e^{i\theta})/4$ and a completely dephased bank has fidelity $1/d$. Thus
$$
 p_C=s_d^2,\qquad
 f_C(\theta)=\left[\alpha_d\frac{10+6\cos\theta}{16}
                    +\frac{1-\alpha_d}{d}\right]
             \left[\alpha_d+\frac{1-\alpha_d}{d}\right]. \tag{5}
$$
The idle carrier still has to be prepared, preserved and detected. The split circuit with ideal helpers has the same conditional fidelity as (5) at zero phase error, but a different success probability.

## 5. Exact comparison for the entire circuit

For independent erasures and rail noise, and a single phase offset drawn once for all packed-local blocks in a shot, the scores are
$$
 p_R^{\,m},\quad F_R=f_R^m,\qquad
 p_C^{\,m},\quad F_C=\mathbb E[f_C(\theta)^m],\qquad
 p_S^{\,m},\quad F_S=f_S^m .
$$
Here $p_R,p_C,p_S$ are the single-block quantities above. The tensor products are over disjoint blocks, conditional on the offset, and the success rates do not depend on it. This gives a necessary and sufficient comparison for the three compilations at any positive success rates. For example packed-local beats rails in conditional fidelity exactly when the moment on the right exceeds $f_R^m$. If success must not decrease, require in addition $s_d^2\ge s_2^{2q}p_0$. With independently redrawn phase offsets replace the moment by $(\mathbb E f_C)^m$. A split device using separate passive networks per block and $k$ extra product photons per block cannot beat rails if (2) is at most $f_R$, even in a classical mixture of product implementations with those photon budgets. A global interferometer connecting blocks is outside that last comparison.

**Sharp test from one-block data.** Set $l=f_C(\pi)$, $u=f_C(0)$ and suppose the mean conditional fidelity $\mu=\mathbb E f_C$ is known. Then for a common offset
$$
 \mu^m\ \le F_C\le\ \frac{u-\mu}{u-l} l^m+\frac{\mu-l}{u-l} u^m. \tag{6}
$$
When $u=l$ both bounds mean $u^m$. Convexity gives the lower bound and the secant-line upper bound. Both bounds can occur even for **the same averaged one-block channel**. For $u>l$, put $c_0=2(\mu-l)/(u-l)-1$. For the lower endpoint use equally likely offsets $\pm\arccos c_0$. For the upper endpoint use $0,\pi$ with probabilities $(1+c_0)/2,(1-c_0)/2$. Both laws have $\mathbb E e^{i\theta}=c_0$. That first moment and its conjugate determine the entire one-block map, since a basis coherence gets either $1$, $e^{i\theta}$ or its conjugate in the error channel. Mixtures of the laws attain the intermediate values. Sharpness here concerns these real first moments, not an arbitrary specified complex phase moment.

For example, take $q=2$, $a=1/3$, $v=0.98$, $\alpha_2=0.996$, $\alpha_4=0.997$, $s_2=0.91$, $s_4=0.82$ and $\mu=0.96$. These are hypothetical parameters. The single-block success probabilities are $0.07771828913\ldots$ and $0.6724$ respectively. The rail fidelity is $0.9628858124\ldots$ and the packed-local interval for a fixed offset is $[0.2494375,0.9955050625]$. Already at $m=2$,
$$
 0.9216\ <\ 0.9271490877\ldots\ <\ 0.9468285659\ldots .
$$
The middle number is the rail conditional fidelity. The outer numbers come from indistinguishable single-block channels. The larger success probability in the packed layout persists on both sides of the fidelity reversal. Meanwhile even a perfect passive split block with no extra photons has conditional fidelity at most $0.75$ here. A comparison of carrier counts or the fidelity of an isolated active pair would miss these distinctions.

[Scope relative to prior work and reproducibility](README.md)
