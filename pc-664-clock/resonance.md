# An exact obstruction for all tape observables

Denis Titov · Supplement to [Theorem 1](proof.md)

Use the four counts of §2 and now resolve $N=w$ and $K=k$ separately, both sums of fixed on-site densities. No Fourier label or time is resolved. This statement concerns only tape observables. The current in §7 of the main proof can still distinguish full states.

**Theorem 2.** Fix a sequence of these charge values, $0<k<L$. For every exact unit eigenvector, uniformly on bounded intervals of the tape, the reduced state differs from $\tau_{w/n}^{\otimes m}$ by $O_m(1/L)$ whenever $Z\ne0$. This holds for **all** exact energy eigenvectors at all energies if no $k$ distinct $L$th roots of unity sum to zero. In particular this is true at prime lengths. Conversely, at any sequence of lengths admitting such a zero sum there are two exact eigenvectors of energy $w$, one with the uniform tape limit and another with a fixed one-site reading tending to zero instead of $1/2$. Their common eigenspace has dimension at least $u\ge2^n$. Thus absence of a zero sum eventually is necessary and sufficient for the uniform all-energy tape estimate along a sequence. This criterion is not a criterion for unrestricted strong ETH.

**Proof.** At nonzero $Z$ take the clock trace in (10). The zero condition in (7) depends only on the chosen subset of roots. At a prime $L$ the minimal polynomial of a primitive root is $1+x+\cdots+x^{L-1}$, so no nonempty proper subset works. For a concrete sequence with a zero take $L$ even, $k=L/2$ and the even indices for $L\ge4$.

Suppose $J$ gives a zero. Write the $u$ twists as $\lambda_a=\exp(i\varphi_a)$ for $\varphi_a=\varphi_0+2\pi a/u$, $0\le a<u$, using these lifts for the momenta in (7). For each $a$ use the same mode indices $J$. The normalized wave in the basis $(\eta,t)$ has the form
$$
 u^{-1/2} D_J(\eta) z^{P(t)}
 \exp[-i\varphi_a(r_\eta(t)+X(\eta)/L)],
\qquad X(\eta)=\sum_{x=1}^L x\eta_{x\bmod L}.
\tag{13}
$$
Here $D_J$ is the zero-twist Slater determinant including the fixed parity shift. The formula follows by pulling the common factor from each position in the determinant. All waves have $E=w$ exactly. They are orthonormal by (6). In any one of them the one-site projector onto the two letters $D_{01},D_{11}$ has expectation $1/2+O(1/L)$ by (8).

Form the normalized superposition with coefficients $u^{-1/2}\exp(i\varphi_a s)$, where $s$ is an integer chosen below. Conditional on a given $\eta$ with nonzero weight, the probabilities on its $u$ times are
$$
 \left|u^{-1}\sum_{a=0}^{u-1}\exp[-2\pi i a(r_\eta(t)+X(\eta)/L-s)/u]\right|^2 .
\tag{14}
$$
They sum to one by Fourier orthogonality. If the circular distance $b$ of the argument $r_\eta(t)+X(\eta)/L-s$ to zero modulo $u$ is positive, (14) is at most $1/(4b^2)$ by the geometric sum and $\sin(\pi b/u)\ge 2b/u$. The conditional probability outside distance $L$ is $O(1/L)$ uniformly in $\eta$ since the ranks cover the residues once.

Start at the first outer word and choose the entry with inner integer $y_0=L^2$. This is before overflow for all sufficiently large $L$. Take $s$ to be the nonpositive-step count in (4) there, $(n+5)y_0-s(y_0)$, where $s(y_0)$ on the right denotes digit sum. At entries $y_0-10$ and $y_0+10$ that count differs from the central count in the corresponding direction by at least $10(n+4)$, since each complete nonoverflow tick costs $n+4+\ell$ nonpositive steps. The pointer at these entries is at position 1 with S at 0. Hence $0\le F_\eta(d_t)\le1$ there and $0\le X(\eta)/L\le L$. Ranks are monotone between the entries, and $s$ is far from both ends of the complete rank period (polynomial in $L$ versus exponential period). Consequently the entire probability except $O(1/L)$ is between these entries. Only low inner digits change there. All those inner integers are below $2^{\lfloor n/2\rfloor}$ for sufficiently large $L$, and the carries cannot reach the high half. In particular the site at position $L-2$ relative to S can only carry data with inner bit zero or a nondata symbol. The above projector therefore has expectation $O(1/L)$. Translate the wave to put the test at a fixed physical site, which preserves energy and charges. This proves the converse.

For the example of even lengths take $w$ nearest $n/2$. The energy density tends to $1/2$, strictly inside its fixed-$w,k$ band. For a sequence defined at all lengths take $k=\lfloor L/2\rfloor$ and use at odd lengths the arcs of §7 at $c=0$. A common window of bounded total width is exponentially large at every length. The bad even subsequence alone precludes the uniform shell conclusion for the tape. The obstruction uses only superpositions at one exact energy, in contrast to superpositions spread across a narrow band.
