# Strong diagonal thermalization in a fixed finite-range spin chain with four resolved charges

Denis Titov

## 1. Claim and scope

We give an existence construction for the **charge-resolved, concrete-Hamiltonian branch** of [PC-664](https://openrsi.foundation/openrsi-physics/#commons/p/PC-664). The price is a special dilute sector of an engineered spin model. Its entropy density is positive, its energy density varies over the whole interior of the spectrum, and its thermal states vary with energy. We compare with a trace at the specified charge values, pooling all momenta. There is no restriction on momentum or on the width beyond nonemptiness and the limiting energy density.

**Theorem.** There is a fixed, deterministic, translation-invariant spin interaction on periodic chains of every sufficiently large length $L$, with single-site dimension 35 and support on at most five consecutive sites. Its intensive spectral edges are 0 and 1. Fix the three particle numbers and the bond charge of Section 2, all at one, and let $S_L$ be the entire joint eigenspace projector. For any $0<e<1$, let $P_L$ project onto $[L(e-\delta_L),L(e+\delta_L)]$, $R_L=P_L S_L$, $D_L=\operatorname{Tr}R_L$. For an interval $B$ of any fixed length $m$, and every unit energy eigenvector $\psi$ in $\operatorname{ran}R_L$,

$$
\left\|\operatorname{Tr}_{B^c}|\psi\rangle\langle\psi|-\rho_e^{\otimes m}\right\|_1
\le C_m (L^{-1}+\delta_L),
\qquad
\rho_e=\sum_{i,j=0}^1 \frac{(1-e)^{1-i} e^i}{2}|D_{ij}\rangle\langle D_{ij}|.
\tag{1}
$$

Here $D_{ij}$ are four physical letters and $e^i$ in the weight denotes the $i$th power of the energy density. The same inequality holds for $R_L/D_L$ when $D_L>0$. Thus the supremum in the question is bounded by $2C_m\|A\|(L^{-1}+\delta_L)$. Fixed disconnected supports can be enclosed in an interval of fixed length. The constants are independent of the placement, energy, eigenvector and window. Every interior density admits exponentially large windows in the stated sense, even at width $O(1)$ in **total** energy. The two intensive edges within this sector converge to 0 and 1 as well.

The eigenspectrum is simple on this whole sector. In particular, no choice of a basis in a degenerate subspace is being made. One can additionally resolve any lattice momentum, with either the momentum-specific trace or the pooled trace whenever defined. Section 7 gives the canonical ensemble and an interacting version with entangled local limits. [Narrow bands](bands.md) gives a limitation within the very same sector, including nonthermal subspaces of exponential rank and exponentially small energy uncertainty.

The three particles are two delimiters and a computation head. The bond charge counts incompatible nearest-neighbour pairs. Each is a sum of fixed local densities. This is a one-head, low-defect sector even in the thermodynamic limit. In particular it is atypical under the unrestricted spin trace. No conclusion for all other charge values, for general Hamiltonians, for finite-time relaxation, or for the particular tilted-field Ising chain of the Lean target is asserted. Section 8 explains these distinctions.

## 2. The local spin rule

The following finite tables specify the entire model. An independent implementation can use them without computing any spectrum. A literal implementation appears in [model.py](model.py). Tokens separated by spaces are separate sites. In these tables `L` is a tape symbol, unrelated to the length. The alphabet consists of

- two delimiters `S E`,
- sixteen head letters `F G C R U V a b k0 k1 h0 h1 r m f g`,
- the four data letters `D00 D01 D10 D11`, and
- `P0 P1 J0 J1 A B A1 B1 Z0 Z1 I L M`.

Let $N_S,N_E,N_H$ count the delimiters separately and the heads collectively. Define $W$ by summing the diagonal indicator of an incompatible ordered pair around the ring. A pair is compatible precisely when its second letter is in the right column for its first letter. Here and only in this table `D`, `P` and `J` mean the groups of all data, P and J letters respectively.

```text
left                 allowed next
S                    D F G P C R U V A B a k0 h0 I L r m f
E                    (empty)
D                    D F G E
F G C R              D E
P                    P C R U V
U V a b f g Z1 J     J E
A                    A B a k0 h0 E
B                    B b k1 h1 E
k0                   A B E
k1                   B E
h0 r M A1            A1 B1 Z0 E
h1 B1                B1 Z0 E
Z0                   Z1
I                    I L r m f
L                    L r m g
m                    M
```

Each of these four integer charges has norm of order $L$ and they commute. **The only resolution is**
$$N_S=N_E=N_H=W=1.$$
No bond position is specified. In particular, a unique `E` has a bad outgoing bond and a unique `S` has a bad incoming bond. Therefore the one bad bond is `E S`, at any location. All remaining letters form a path in the table from `S` to `E`. That path has one head and $n=L-3$ other letters. This observation will let us exhaust the sector.

Let $N$ count the letters `D10 D11 P1 J1 B B1 Z1 I M`. This weight is **not** resolved. Write $s(u)$ for the binary digit sum of a nonnegative integer and set
$$
\theta=\sum_{j\ge0}(s(j)\bmod 2)2^{-j-1},\qquad z=\exp(2\pi i\theta).
$$
This is one fixed computable coupling. No length-dependent gate or coefficient occurs.

For each rule $u\to v$ below, sum over translates and over the left and right outside letters $\ell,r'$ of its support. Include the matrix unit
$$
z^p|\ell\,v\,r'\rangle\langle\ell\,u\,r'|
$$
exactly when the **number** of bad edges within the displayed string, including the two outside contacts, is unchanged. Here $p=0$ unless indicated. Sum these terms to give $T$. Use the guard in both directions, including at the periodic seam. In the table $i,j$ range independently over bits, `Di1` means $D_{i1}$, `hi` is `h0` or `h1`, and similarly for the other indexed letters. Alternatives on one row give separate rules. There are 52 before adjoining the outside letters.

```text
F Dij   -> Dij F       p=j       Dij G    -> G Dij
C Di1   -> Pi C        p=i       C Di0    -> R Di1
Pi R    -> R Di0                 Pi U     -> U Ji
V Ji    -> Pi V                  F E      -> G E
S G     -> S C                   S R      -> S F
C E     -> U E                   S U      -> S a
S f     -> S V                   V E      -> R E

a J0    -> A a                   a J1     -> B b
b J1    -> B b                   B b J0   -> hi Z0 Z1
a E S   -> E S k0                b E S    -> E S k0
k0 A    -> A k0                  k0 B     -> B k1
k1 B    -> B k1                  ki E     -> hi E
A h0    -> h0 A1                 B h1     -> hi B1
S h0    -> S r                   r A1     -> L r
r B1    -> m M                   L m M    -> m M A1
S m M   -> S I r                 I m M    -> I I r
r Z0 Z1 -> L g J1                r E      -> f E  or  g E
L g     -> f J0  or  g J0        I f      -> f J1
```

The Hamiltonian is
$$
H_L=N+\tfrac12 N_H+\tfrac1{256}(T+T^\dagger).
\tag{2}
$$
On the full tensor product all terms preserve the three number charges and $N$ by inspection, and $W$ by the guard. Each pattern contains one head and its position in the pattern is fixed. In a sector with $b$ heads, each column and row of $T$ has absolute sum at most $52b$ by counting the rule and the matched head. Hence $\|T+T^\dagger\|\le104 b$. Since $0\le N\le L-b$, the spectrum of (2) lies in $[0,L]$. Headless constant words of data realize both endpoints. All definitions apply for $L\ge5$.

The individual bad-bond indicators are not conserved. For example, in `F F D00 F` the middle two letters can hop to give `F D00 F F`, moving the bad bond. In the selected sector the bad bond itself moves in the two rules containing `E S` on the left. The resolution uses neither individual local constraints as commuting integrals of motion nor a projector onto an orbit of the dynamics. Even the weight $N$ ranges over $0,\ldots,n$ in this sector. We will prove the single-cycle property from the local rules.


## 3. Exhausting the joint sector

Orient each word starting at `S` and ending at `E`. Denote a data string by two binary registers $x,y$, both written **least significant bit first**. The weight $w=N$ at such a word is $s(x)$. Let an entry mean `S F` followed by $n$ data letters and `E`. The following proof describes the whole directed graph in the sector, not just evolution from one initial state.

**Main scans.** With a head `F` or `G`, both sides consist of arbitrary data. The forward scan moves `F` to the right, charging phase $z$ per one in $y$. It turns at `E` and returns as `G`. The next head is `C` at the left. With head `C` or `R` we have a prefix of P letters and a suffix of data. Passing over a low one of $y$ replaces it with `Pi`, retaining the corresponding bit $i$ of $x$ and contributing $z^i$. The first zero becomes one, the head turns to `R` and the prefix is restored with the low bits of $y$ zero. This increments $y$. Every such carry state occurs. In a `C` state supply ones in the prefix to reconstruct the input. In an `R` state supply zeros to reconstruct the output. With no zero to stop the carry, `C E` turns to `U E`. The chain will reenter at `R E`, having advanced $x$ and reset $y$.

**Outer register.** Heads `U,V` have P letters on the left and J letters on the right. They convert the P representation to J from right to left and back from left to right, retaining the bits of $x$. In this part of the computation $y$ is absent. The following are all the other possible interiors, read directly from the bond table. A star means any number, a plus at least one. The suffix $Z$ means either the empty string or `Z0 Z1` followed by arbitrary J letters. The spaces distinguish tokens.

```text
A*     a J*                 A* B+ b J*
A* B*  ki A* B*             A* B* hi A1* B1* Z
I* L*  r A1* B1* Z          I* L* m M A1* B1* Z
I*     f J*                 I* L+ g J*
```

For `ki` and `hi` the index is 1 exactly when the last letter to the left is `B`. In that case `ki` forbids `A` immediately to the right and `hi` forbids `A1` there. Thus the concatenated portions on either side are sorted, using `A1,B1` as the marked copies of `A,B`. The table has no way to enter an additional phase inside one of these interiors. For example `Z0` must be followed by `Z1`, and `M` can only follow `m`. This is where using the **entire** joint charge sector matters.

The forward scan `a,b` reads the initial zeros as `A` and then the ones as `B`. For a nonfinal word the bits have a unique decomposition
$$
0^u1^{v+1}0\,q .
$$
The rule on `B b J0` saves the last one and the following zero as the pivot `Z0 Z1`, entering `hi` after $u$ letters `A` and $v$ letters `B`. For a final word $0^u1^v$ the scan instead reaches the end. Moving the triple `a E S` or `b E S` to `E S k0` moves the delimiters one site left. The `ki` pass now runs over the sorted string, entering `hi` at the end with an empty pivot suffix. These are the only moves changing the origin.

The `hi` pass retreats across the sorted prefix, leaving `A1,B1` letters. The resulting `r` starts to their left. On a prefix of $u$ marked zeros and $v$ marked ones, it creates $v$ letters `I` and $u$ letters `L` in this order. Indeed, `r` moves right across `A1`, leaving `L`. If there is a `B1` it becomes the pair `m M`, which crosses left over the `L` letters restoring `A1`, deposits one `I` and restarts. If none is left the scan ends at the pivot or `E`. The number of unprocessed ones decreases on each such return.

At a pivot the rule `r Z0 Z1` appends one `L` and starts `g` with a `J1` on its right. With no pivot, `r E` starts `f` or `g` according as there is no `L` on the left or there is one. These scans convert the `L` letters to J zeros, then the `I` letters to J ones, moving left. The exact change of bits is
$$
0^u1^{v+1}0\,q\longmapsto 1^v0^{u+1}1\,q,\qquad
0^u1^v\longmapsto 1^v0^u\ \text{at wrap}.
\tag{3}
$$
This is cyclic succession of the weight-$w$ words in increasing integer order. In the first case the lowest possible zero with a one below it is raised and the remaining lower ones are packed in the least positions. The wrap includes $w=0,n$.

**No extra cycles.** For clarity, the inverse choices at the junctions can be checked without assuming an entry in the past.

- At `R` the next data bit 1 undoes the turn, 0 undoes the return step, and `E` undoes `V E`. At `U,V` the inverses trace the respective sweeps to `C E` and `S f`.
- A `b` with only one `B` on its left comes from `a`, otherwise it comes from `b`. A `k0` at the left boundary undoes the delimiter move, with the last bit choosing `a` or `b`. Elsewhere the previous letter determines the step of `ki`, with the preceding neighbour fixing its old index.
- For `hi` a marked letter on the right undoes a retreat. A pivot undoes the pivot creation and `E` undoes the `ki` turnaround. The index disambiguates the sorted boundary. At `r` the left letter `S`, `L` or `I` undoes respectively the start, right scan or deposit. For `m M`, a following `A1` undoes a left step, anything else undoes the turn at `B1`.
- At `f` or `g` the right neighbour `E` undoes a pivotless exit. A following `J0` undoes the move of `L`. For `J1` the two cases undo `I f` and the pivot exit, respectively.

Each forward choice in these descriptions is forced too. For instance the alternatives in `L g` are resolved by whether another `L` is on the left. Forward and backward choices preserve membership in the displayed lists, so the guard retains them. Any extra replacement would have to stay in the same lists to pass the guard. The rules at that head and its neighbours exclude it. From any interior the scans terminate or consume one more marked one, and from any main state the next entry is reached in finite time. Thus there are no disconnected histories absent from (3).

It follows that on weight $w$, $T$ is a unit-modulus weighted permutation with **one cycle**. Between successive moves of the origin there are $\binom nw$ outer words, each using all $2^n$ inner words. Each full tour changes the origin by one, so precisely $L$ tours close the cycle. The one-step spatial translation to the left on configurations equals advancing a tour as an unweighted permutation. The accumulated phase over a tour is the same from any starting point since the rules are translation invariant.

Let $K_{n,w}$ be the number of words with origin fixed, and $M_{n,w}=L K_{n,w}$ the cycle size. Uniformly over all weights,
$$
K_{n,w}=\binom nw\left[2(n+1)2^n+O(2^n+n^2)\right].
\tag{4}
$$
The displayed leading term counts `F,G`. For each $x$ there are $2\sum_{j=0}^n2^{n-j}$ carry/return states. The other scans cost $O(n^2)$ steps per overflow of $y$ since each outer one requires at most two traversals of the prefix. See [the counting check](audit.md) for a separate formula.

## 4. Exact eigenvectors and their phases

The flux exponent per tour is the positive integer
$$
B_{n,w}=\binom nw n2^{n-1}+\binom{n-1}{w-1}(2^n-1)
$$
with the out-of-range binomial zero. The first term counts all inner ones seen by `F`. The second counts the carries past an outer one in position $i$ exactly $2^{n-i-1}$ times per inner cycle. Set $M=M_{n,w}$. The eigenvalues of $T$ satisfy $\lambda^M=z^{L B_{n,w}}$, each with multiplicity one. With configurations $c_j$ in cycle order and $p_j$ the cumulative exponent up to but excluding the step out of $c_j$, the normalized amplitudes are
$$
\langle c_j|\psi_\lambda\rangle=M^{-1/2}z^{p_j}\lambda^{-j}.
\tag{5}
$$
The energy is $w+1/2+(\lambda+\bar\lambda)/256$. The number $\theta$ is irrational by the binary lemma below, so two inverse roots cannot both occur. The real energies are simple within a weight, and different weights have disjoint bands. Thus (5) covers **every** energy eigenvector in the stated sector up to phase. On each weight, $T^{K_{n,w}}$ equals translation to the left times $z^{B_{n,w}}$. Each momentum therefore gets $K_{n,w}$ roots equally spaced on the unit circle, with some offset.

Within the same tour write the time and cumulative exponent at entry $(x,y)$ as
$$
\begin{aligned}
j(x,y)&=j_x+(2n+6)y-2s(y),\\
p(x,y)&=p_x+\sum_{t=0}^{y-1}s(t)+\sum_{i=0}^{n-1}x_i\left\lfloor y/2^{i+1}\right\rfloor .
\end{aligned}
\tag{6}
$$
Here $j_x,p_x$ are the values at $(x,0)$. Before overflow, a tick costs $2(n+1)+2(1+r)$ steps for $r$ trailing ones. Through $y$ ticks the sum of $r$ is $\sum_{j\ge1}\lfloor y/2^j\rfloor=y-s(y)$. Each carry past position $i$ contributes exactly $x_i$. On a main scan at a specified position, add to the first line an offset independent of the data, and to the second the digit sum of the traversed part of $y$ on `F`, or all of $s(y)$ on `G`. The constants in (6) may depend on the chosen origin. All main words with the same origin can be placed within one tour from first entry to last entry.

## 5. Why local coherences vanish

**Binary lemma.** For every fixed integer $b\ge1$,
$$
\inf_{i\ge0,\ 1\le |d|\le b}\operatorname{dist}(d\,2^i\theta,\mathbb Z)>0.
\tag{7}
$$
Write $t_j=s(j)\bmod 2$. No interval of $8q$ consecutive indices has $t_j=t_{j+q}$ throughout, for any $q\ge1$. For even $q$ restrict to even indices and divide both indices by two, using $t_{2j}=t_j$. For odd $q$ the interval contains $4a+1,4a+2$ with equal bits. Their translates by $q$ start at an even index, where two consecutive bits are opposite by $t_{2j+1}=1-t_j$. This proves the assertion and excludes eventual periodicity. If (7) failed, some sequence of shifted digit strings would, by diagonal extraction, converge digit by digit to an expansion of a rational with denominator at most $b$. Both binary expansions at a dyadic boundary, including limiting strings at 0 and 1, are eventually periodic. This contradicts the same finite forbidden intervals in every limit string.

Fix a physical interval of length $m$. Compare two main words identical outside it, with only data inside. The two delimiters and the head are fixed outside, so this is a block of digit positions $i,\ldots,i+m-1$ in both registers. Write
$$
h=n-i-m,\quad y=2^{i+m}H+u,\quad y'=2^{i+m}H+u',\quad d=y'-y=2^i d_0.
$$
Hold all the other external bits fixed and sum over the $2^h$ choices of $H$. If the new $x'$ does not have the same weight there is no pair. Otherwise the time difference in (6) is independent of $H$. The difference of cumulative phase exponents, including the partial scan, is
$$
c+d\,s(H)+aH,\qquad
a=\sum_{\ell=i}^{i+m-1}(x'_\ell-x_\ell)2^{i+m-1-\ell}.
\tag{8}
$$
Indeed, all integers between $y$ and $y'$ have the same high part, giving the digit-sum term with its sign. Above the block the floor terms cancel. Below it the high part cancels in the difference. Inside, each differing outer bit contributes the indicated coefficient of $H$. The partial-scan difference is independent of $H$. The integer $a$ vanishes exactly when the outer blocks agree, by uniqueness of binary expansion in reverse order.

For any off-diagonal pair the modulus of the normalized high-bit sum is therefore
$$
\left|2^{-h}\sum_{H<2^h}z^{d\,s(H)+aH}\right|
=\prod_{j=0}^{h-1}|\cos(\pi\theta(d+a2^j))|.
\tag{9}
$$
All dependence on the eigenphase has disappeared from the modulus. If $d=0$ then $0<|a|<2^m$ and the geometric sum is bounded by $2^{1-h}/|1-z^a|$. If $d\ne0$, put $u_j=\theta(d+a2^j)$. The identity $2u_j-u_{j+1}=\theta d$ and (7) give a fixed lower bound on the distance to an integer for at least one member of each adjacent pair. Thus (9) is at most $C_m'\gamma_m^h$ with $\gamma_m<1$ in **both** cases. Small or zero $h$ is allowed after increasing the constant. It is important here that the carry contributes the outer bit. Without that contribution the sum for a pure outer exchange would have no such cancellation.


## 6. The reduced-state bound

Call a configuration good for the given block if it is on an `F,G` scan and contains only data letters throughout the block. By (4) and uniformity over all ring translations, the fraction that is not good is $O_m(1/n)$. In a main word there are just three exceptional sites, and at most $3m$ translations hit them. In any matrix element of a local contraction between two configurations, the configurations must agree outside the block. Each row or column therefore has at most $35^m$ possible partners. By (5), discarding from the expectation all ordered pairs in which either configuration is not good costs at most twice $35^m$ times the discarded fraction. This argument handles cross terms with the slow sorting part of the cycle.

On the good diagonal, for a fixed main head and position, the data are uniform over all $x$ of weight $w$ and all $y$. The second bits are independent fair bits. The first bits are a sample without replacement from $w$ ones and $n-w$ zeros. Coupling sampling with and without replacement by retaining the same sampled indices until a collision costs at most $\binom m2/n$ in total variation. The good diagonal thus gives $\rho_{w/n}^{\otimes m}$ up to $O_m(1/n)$ in trace norm, including the normalization loss.

For the good off-diagonal terms, fix the scan direction, relative head position and ring rotation. For fixed local input and output letters, sum (5) over external data, first over $H$ in (9). The number of assignments before cancellation is bounded by $\binom nw 2^n$, so the absolute contribution for these fixed choices is at most
$$
\frac{\binom nw 2^n}{M}\, C'_m\gamma_m^{n-i-m}.
$$
For each relative head position and direction there is at most one rotation placing a prescribed first digit $i$ at the first physical block site. Hence the sum over rotations of the last factor is at most $1/(1-\gamma_m)$, apart from the fixed constant. Summing over the $2(n+1)$ main head choices and the at most $16^m$ ordered pairs of data strings gives $O_m(1/L)$ by (4). This handles the most significant digits too, even though the bound at a single such placement need not be small.

Taking the supremum over all local contractions gives a trace-norm error $O_m(1/L)$ relative to $\rho_{w/n}^{\otimes m}$. An energy in the window satisfies $|w/n-e|\le\delta_L+4/L$, by the band formula and $L-n=3$. The one-site trace distance in the norm used here is $2|w/n-e|$ and tensoring costs at most a factor $m$. This proves (1). The trace in the question is a convex combination of these same reduced eigenstates. No lower bound on the window width, smoothing, or interchange of the time and volume limits has been used.

For every $e\in(0,1)$ take $w$ nearest to $ne$. The whole band lies in the shell for $\delta_L=4/L$. Its multiplicity in each momentum is $K_{n,w}\ge 2(n+1)2^n\binom nw$. Its limiting log rank per site is
$$
s_*(e)=\log 2-e\log e-(1-e)\log(1-e).
$$
The same rate holds in the pooled shell of this width by (4) and the elementary binomial entropy estimate. The bands at $w=0,n$ show that $e$ is strictly interior even after the charge restriction. In particular these sectors have an extensive energy range, with no weight fixed by the four resolved numbers.

## 7. Equilibrium and local quantum correlations

For any fixed real $\beta$, the restricted Gibbs state $S_L\exp(-\beta H_L)/\operatorname{Tr}(S_L\exp(-\beta H_L))$ has the same local limit at $e=(1+\exp\beta)^{-1}$. By (4) and the bounded bandwidth, the probability of weight $w$ is within constant factors depending only on $\beta$ of the binomial law with parameters $n,e$. Concentration of $w/n$ and the uniform weight-wise estimate of Section 6 give the assertion. Thus the thermal reference can also be recognized without choosing a width sequence.

An optional local change of basis exhibits an interacting version with entangled equilibrium marginals. Apply the Hadamard to the first bit on each data site, with identity on the other letters. Then apply a controlled sign $(-1)^{ii'}$ to every nearest-neighbour pair of data sites, acting identically on any other pair. Call the product $U$. The two-site gates commute. $U$ is translation invariant, preserves the four charges (the data letters have identical incoming and outgoing compatibility), and enlarges supported intervals by at most one site at each end under either conjugation. Thus $U H_L U^\dagger$ has range at most seven sites and satisfies the same ETH estimate against its own shell trace, by pulling observables back. Its limiting local states are the conjugates in the sense of local expectations of the product state in (1).

For example, write $X,Z$ for Pauli matrices on the first data bit extended by zero outside the data subspace. In this limit
$$
\langle Z_{i-1} X_i Z_{i+1}\rangle=1-2e .
$$
On a four-site interval the sum of absolute expectations of the two adjacent such observables is at most one for states separable across its middle bond. Indeed the two factors on either side anticommute there and are contractions, giving a Euclidean unit-ball bound on their expectations. Apply Cauchy–Schwarz on product states and convexity. Thus every eigenstate in a shrinking shell of the conjugated model has entanglement across this local cut for large sizes when $e<1/4$ or $e>3/4$ in the interior. The basis change does not remove the one-head restriction.

## 8. Comparison and boundaries

- [Shiraishi, *Analytic model of thermalization*](https://arxiv.org/abs/1709.06315) embeds classical reversible cellular automata in Hamiltonian dynamics. [Ippoliti and Long, *Infinite temperature at zero energy*](https://arxiv.org/abs/2509.04410), especially Sections II and III, give periodic Feynman–Kitaev constructions and thermal matrix elements for nontrivial feedback-register states. We use the cyclic Hamiltonian principle. Here the weight-dependent tour is forced by a fixed local rule at every length, and the carry-weighted phase in (8) controls *all* the eigenvectors of the stated static sector, with an energy-dependent thermal limit on physical sites.
- [PC-5219, contribution 4282](https://github.com/bochencs/pc5219-strong-eth-translation-invariant-floquet-obstruction/blob/0eed43c93cfee6978ba0e24ea69e7173fe5a02a3/strong-eth.tex) includes a Floquet construction using occupancy and an interval count. [Tsuji](https://arxiv.org/abs/2611.22391) studies Floquet eigenstates in Singer-cycle Clifford circuits. Our operator is a fixed time-independent Hamiltonian. The arrows in Section 2 specify summands in (2), with no imposed schedule of external gates. We do not infer Hamiltonian ETH merely from a circuit result.
- [PC-664, contribution 1873](https://github.com/bochencs/pc0664-eth-narrow-band-obstruction/blob/2003de61885776a1edc63f0288bfd22a8cf95e8d/PROOF.md) distinguishes anomalous subspaces of very narrow bands from anomalous **exact** eigenvectors. [Our companion argument](bands.md) shows both the obstruction and strong diagonal ETH in the same resolved model. Its width and rank statements are specific to (2).
- The [tilted-field test of Kim, Ikeda and Huse](https://arxiv.org/abs/1408.0535) uses a different Hamiltonian. Neither that model nor the registered Lean theorem is proved here. We make no priority claim for the clock principle or for symmetry resolution.
- There is only one head. The off-diagonal part in (2) has bounded norm in this sector, and $N$ is conserved but not fixed. The extensive band centres come from $N$. Sector selection and a fixed energy alone do not enforce local mixing. For example, a computational word at an entry with all inner bits zero lies in a shell containing its whole band and has a locally detectable bias. Its component along a single exact eigenvector is small. Outside the stated sector there are even headless product eigenstates with arbitrary second bits and interior weights. In particular (2) fails unrestricted strong ETH. The result is specific to the stated additive charges. If one requires positive densities of heads or defects, or every charge value, those stronger requests remain open here.


## 9. Varying the two phases

The single explicit choice above gives the stated rate. There is also a two-parameter statement with no claimed rate. In the `F` rules use $\exp(2\pi i\alpha)$ in place of $z$, and in the `C` rules use $\exp(2\pi i\beta)$, retaining their indicated powers. For Lebesgue-almost every pair $(\alpha,\beta)$ modulo one the same diagonal ETH limit holds simultaneously for every interior density and fixed support.

First exclude rational $\beta$ and the countable set of resonant lines on which twice the total flux, in turns, is integral for some size and weight. These are genuine lines since the scan coefficient in Section 4 is positive. For a pure outer exchange the geometric estimate uses only $\beta$. For a nonzero inner change, the angles in turns in (9) become
$$
u_j=\alpha\,2^i d_0+\beta\,a2^j .
$$
Then $2u_j-u_{j+1}=\alpha\,2^i d_0$. For a fixed $\epsilon>0$, if $\operatorname{dist}(\alpha\,2^i d_0,\mathbb Z)\ge\epsilon$, each consecutive pair has at least one cosine factor of modulus at most $\cos(\pi\epsilon/3)$ for $0<\epsilon<1/2$. Otherwise use the bound one. Almost surely, for each nonzero integer $d_0$ the proportion of exceptional $i$ in the first $n$ positions tends to $2\epsilon$ for all rational such $\epsilon$.

Indeed the fractional part of $d_0\alpha$ is uniform if $\alpha$ is. Its binary digits have the fair independent law as seen by the lengths of dyadic intervals. For any specified word of length $b$, occurrences at positions in a fixed residue class modulo $b$ have independent indicators. The variance of their average over $k^2$ samples is at most $1/(4k^2)$. Chebyshev's inequality and summability give convergence along squares, and filling between consecutive squares changes the average by $O(1/k)$. Intersect these probability-one statements over all words and residues, and bound each interval inside and outside by unions of dyadic intervals. The claim follows, also after intersecting over the integers $d_0$.

In the rotation sum of Section 6 the nonexceptional positions still contribute a bounded geometric sum for fixed $\epsilon$. The exceptional positions contribute at most $(2\epsilon+o(1))n$ for each nonzero $d_0$. Only finitely many such integers occur at a fixed block length. After division by $L$ let $\epsilon$ decrease to zero. This yields the uniform limit without a size-dependent parameter. This robustness is restricted to these two phases. Perturbing the transition graph or the hopping magnitudes is a different question.

