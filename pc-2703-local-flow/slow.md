# Lower tests at slower decay and sharpness of the pair exponent

These additional tests use two-body Hamiltonians only. They address two distinct conventions, sublinear bounded-depth circuits in state norm and summably local automorphisms. They do not locate the exact decay threshold between $D$ and $2D$.

## 1. Two distant groups with a relative form estimate

Let $A,B$ have $k$ qubits each, all inter-group distances between $r$ and $C_D r$. Write $S_A^+=\sum_{i\in A}|1\rangle_i\langle 0|$ and $S_A^-=(S_A^+)^\dagger$, similarly on $B$. With $N=N_A+N_B$ the total occupation, set
$$
 H(s)=N+s\lambda W,\qquad W=(S_A^+S_B^++S_A^-S_B^-)/k,\quad
                         0<\lambda\le1/16.
$$
The norm of a single pair term at $s=1$ and of its derivative is $\lambda/k$. The full operator $W$ need not be bounded independently of $k$. For every normalized vector,
$$
            |\langle W\rangle|\le \langle N\rangle+1 .                 \tag{L}
$$
Indeed $\|S_A^-\psi\|^2\le k\langle N_A\rangle$ by Cauchy–Schwarz, and the raising version is at most $k(\langle N_A\rangle+1)$ by the collective commutator. Apply $2ab\le a^2+b^2$ to $|\langle S_A^-\psi,S_B^+\psi\rangle|$. The second eigenvalue of $H(s)$ is at least $1-2\lambda$ by (L) and min–max, since the second eigenvalue of $N$ is one. The vacuum gives energy zero, proving a uniform gap and uniqueness all along the path.

At $s=1$ let $a$ be the vacuum amplitude and $E$ the ground energy. Then $|a|^2\ge1-\lambda/(1-\lambda)$ by (L). With $u=W|0\rangle$ the normalized uniform one-pair vector, the trial vector $|0\rangle-\lambda u/2$ gives
$$
                 E\le-\lambda^2/(2(1+\lambda^2/4))\le-\lambda^2/3 .
$$
Here $\langle u|W|u\rangle=0$. The vacuum equation implies $|\langle u|\Omega\rangle|=|Ea|/\lambda\ge\lambda |a|/3$. The conserved difference $N_A-N_B$ is zero on the ground state by continuity. Its Schmidt matrix splits by the common occupation, with vacuum probability greater than $1/2$. Its largest Schmidt probability is thus at most $1-c\lambda^2$.

For $\alpha\le D$ put two cubes of side $r=\lfloor L/4\rfloor$ at distance at least $r$, $k=r^D$, with fixed $\lambda$. The power envelope holds and spectators have unit occupation fields. No bounded-depth circuit of gate diameter $o(L)$ can transport the initial product state to vanishing error, by disjoint backward cones and the preceding Schmidt bound. For $D<\alpha\le2D$ take the tiled construction of [circuits.md](circuits.md) with $\lambda=\lambda_0 r^{D-\alpha}$. Each pair has strength $\lambda_0 r^{-\alpha}$ and the same probability obstruction per cell applies. Thus the **lower** gate exponent $D/(2\alpha-D)$ persists in this intermediate range. No matching sufficiency here is asserted.

## 2. A locality obstruction even without a circuit decomposition

Suppose a transporting automorphism in the direction of observable pullback has a nonnegative influence bound $C_{ix}$ on the commutator norm of a pulled-back unit onsite observable from $i$ with an arbitrary unitary at site $x$. Suppose row and column sums are bounded uniformly and their tails at distances $>b$ vanish uniformly as $b\to\infty$. This includes every bound $C(1+d)^{-\beta}$ with $\beta>D$. The diagonal is included.

In the product input state let $E_x$ replace the operator on site $x$ by its one-site expectation times identity. These maps are commuting contractions, orthogonal projections in the product-state seminorm $\|O\|_2^2=\langle O^\dagger O\rangle$. Order the sites and telescope products of the $E_x$. The differences for distinct sites are orthogonal, and the final product takes the expectation. For a pulled-back local operator $O_i$, $\|O_i-E_x O_i\|\le2 C_{ix}$ by first averaging over onsite unitaries at $x$ and using contractivity. Thus any two pulled-back unit onsite fields have absolute connected correlation at most $4\sum_x C_{ix}C_{jx}$, by Cauchy–Schwarz on each difference.

Take the normalized sums of Pauli $X$ on $A$ and on $B$, each divided by $\sqrt k$. Their absolute covariance is bounded by
$$
               \frac4k\sum_{i\in A,j\in B,x} C_{ix} C_{jx}=o(1)
$$
for the two macroscopic cubes: at least one of $d(i,x),d(j,x)$ is $\ge r/2$. Sum that tail and bound the other site's sum by the uniform column sum. In the actual ground state both means vanish, the exchange terms vanish by the conserved difference, and the covariance is exactly $\langle W\rangle\le E/\lambda\le-\lambda/3$. This contradicts transport for $\alpha\le D$ at fixed $\lambda$. This argument concerns **exact** ground-state transport under the stated uniform influences. A local weak limit of these finite-volume states need not retain this macroscopic statistic.

## 3. Sharp pointwise decay

Already $k=1$ and $\lambda=\lambda_0 r^{-\alpha}$ give a covariance of magnitude at least $\lambda_0 r^{-\alpha}/3$ between two sites. For $\alpha>2D$ any putative uniform faster power $\beta>\alpha$ in the transporting Lieb–Robinson estimate yields $O(r^{-\beta})$ by the product-state estimate and convolution, a contradiction. The same excludes replacing $\alpha$ by such a $\beta$ in (1) for a uniform theorem. This concerns the pair **exponent**, separately from the threshold for existence.
