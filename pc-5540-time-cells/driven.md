# A driven encoder with all prefix lengths

Use the notation of [upper.md](upper.md). For $0<t\le1$ and every integer $m\ge1$ we construct one allowed driven chain with
$$
 s_{D^k}\ \ge\ e^{-C m^2}t^{2k+1},\qquad 0\le k<m,\quad D=d^R .
 \tag{D}
$$
The starting point is the launch conjugated by an encoder in [Mackay et al., Theorem 7 and Lemmas 44–45](https://arxiv.org/pdf/2609.27497), also discussed in [#1156](https://github.com/OpenRSI-Foundation/physics-commons/issues/1156). The changes needed for the tight short-time transition are to use **all** states of each settled cell, obtain all prefix bounds on a single output and keep the extra-launch errors small relative to each power of time.

## 1. Gates

All sites start in state zero. On each half, index individual sites away from the cut starting at 0 and ending at $(m-1)R$. Use state 1 as a moving marker. Let $P=D^{m-1}$ and enumerate the $P$ words $w$ with $m-1$ letters from the alphabet of $R$-site basis strings. For each word do the following.

* Define $E_w$ on one side by $m-1$ successive rotations of angle $h=t/(4mP)$. The $j$th rotates on the interval from $(j-1)R$ to $jR$ between the two orthogonal basis vectors
$$
 |1,0^R\rangle,\qquad |w_j,1\rangle.
$$
It takes the first to cosine times itself plus sine times the second. Its generator is Hermitian of norm one. It fixes the all-zero word. An encoded step leaves a free $R$-site letter behind, even when that letter is all zeros.
* Apply the two copies of $E_w^{-1}$ in parallel. Apply a central rotation of angle $a=\epsilon_m t$ between states $00$ and $11$ of the two sites at the cut, taking $00$ towards $11$. Then apply the two copies of $E_w$ in parallel.

Use $\epsilon_m=e^{-B m^2}$ for a large constant $B$ depending only on $D$. The duration is at most $2(m-1)h P + P a\le t$. Each site sees strength at most one, and all intervals have diameter at most $R$. Pad with idle time. This uses piecewise-constant controls.

## 2. All distances on one output

On each half project to the space with marker at $kR$, arbitrary first $kR$ sites, and zeros beyond. The dimension is $D^k$. Consider first the term linear in the central angles. All other conjugated identities cancel and the backwards encoders fix the vacuum. For each word the marker advances $k$ times and then stops. If it stops before the end, the next rotation contributes $\cos h$ and all later intervals are blank. The $k$-step prefix is therefore the only contribution of that word to this projection. Since the two prefixes agree, the compressed coefficient matrix to this order is
$$
 a D^{m-1-k}(\sin h)^{2k}(\cos h)^{2\mathbf 1_{k<m-1}} I_{D^k}.
$$
The zero-launch term vanishes on projection. Using $\sin h\ge h/2$ and $\cos h\ge 1/2$, the displayed scalar is at least $\epsilon_m e^{-C_0m^2}t^{2k+1}$, with $C_0$ independent of $B$.

Expand every gate in powers of its angle, including the inverses. Any surviving term must use a nonidentity power on at least $k$ encoder intervals on each half. Indeed, if one of the first $k$ intervals on a side were unused, everything further out starts blank and no gate there can initiate propagation. Thus terms of total central degree at least two have projected norm at most
$$
 e^{4P(m-1)h/t+P\epsilon_m} (P\epsilon_m)^2 t^{2k+2}.
$$
To see this, pull out the necessary powers of $t\le1$, then sum the absolute exponential series at normalized time one, retaining the second-order factor at the centre. This argument does not assume signs for the multi-launch terms. With $B$ large the error is less than half the linear coefficient at every $k$. Matrix operator norm is bounded by the vector error, and two-sided projection does not increase singular values. This proves (D). The construction includes $d=2,R=1$.
