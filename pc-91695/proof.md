# A single-batch criterion and finite-error exclusions for fifteen-input distillation

Denis Titov · [PC-91695](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91695) · Partial result

## 1. Claims

Use independent sign faults $Z^e$ on fifteen $|T\rangle=(|0\rangle+\omega|1\rangle)/\sqrt2$, $\omega=\exp(i\pi/4)$. Let $s=\min p_i>0$, $q=\max p_i\le\min(\delta,rs)$, $1\le r<\infty$. The loss is the supremum of accepted infidelity divided by $s$. The standard Reed–Muller (RM) map accepts zero XOR of the faulty nonzero four-bit labels and has bad output precisely for odd accepted weight. Use the finite stabilizer operations of [Li's problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/16489).

**Theorem 1.** At $\delta=.01$, for any fixed $r$, optimality among all allowed protocols is equivalent to the finite system (1) below, at only the permutation average of the RM worst batch. A single violating ray, even with zero clean success, would give a protocol of strictly smaller worst-case loss. As $r$ varies the tests are just quadratic inequalities in a scalar.

**Theorem 2.** At this cap and simultaneously for all $r$, (1) holds for every ray that after the contractions in §4 has, on every surviving path, at least one of the following properties:

* a constant computational mark or a stabilizing Pauli nontrivial at the mark and acting on at most two other sites,
* dimension at most four of the computational support with the mark fixed, in the frame in §2.

In particular RM is optimal in the class of protocols with such a refinement (including arbitrary mixtures and adaptations). This covers arbitrary phases and lifts at the indicated dimension. A sufficient condition using triple products is in §7. A genuine surviving dimension-five example in §8 explains the limitation. §9 also gives a small explicit cap for unrestricted optimality using an external classification.

[Qingyun Qian, #18640](https://github.com/OpenRSI-Foundation/physics-commons/issues/18640) gives the single-batch quadratic criterion at cap $1/100$ and unrestricted optimality for caps at most $2^{-64}$ at every finite spread. The additional claims here concern the short marked-Pauli test, the checks through residual dimension four, the dimension-five example and the odds bound $t=\delta/(1-\delta)\le2^{-55}$ in §9. The use of Gao, Yuan and Yao N9 in §9 is an external input.

**Prior inputs.** [Yang, S2.1 and S4](https://arxiv.org/abs/2612.45627) gives permutation averaging, the RM worst batch and optimality for single-round zero-syndrome triorthogonal protocols. [Gao, Yuan and Yao, Supplement XIV, N1–N2 and N9](https://arxiv.org/abs/2612.10263) gives marked stabilizers, parity reductions and a classification based on exact low-weight zeros. See also [Balada Gaggioli and Mareček](https://arxiv.org/abs/2610.31115) for stabilizer distillation bounds. Li's proposal already explains asymptotic optimality by branch refinement and prefixing. Here we prove the converse to a worst-batch comparison and bound nonzero fault contributions at the specified cap. Theorems 1–2 do not use the fifteen-input classification.

## 2. The finite system

Refine classical choices and accepted measurement records, purify stabilizer preparations branchwise and resolve discards by computational measurements. A nonzero single Kraus map $K$ gives a pure stabilizer on sixteen qubits by acting on halves of Bell pairs. Normalize it, apply $\mathrm{diag}(1,i)$ on each input reference and $Z$ on the output mark $o$, and call the result $S$. Write
$$
 b_e=\langle S|Z^e|T\rangle^{\otimes16},\qquad g_e=b_{e+o}
$$
where $e$ is initially zero at the mark. These overlaps squared in modulus are the joint bad and good masses up to a common positive scalar, since $\langle T|\mathrm{diag}(1,i)=|T\rangle^t$ and $Z|T\rangle$ is orthogonal to $|T\rangle$. Conversely undo the frame on any such stabilizer and project the inputs onto Bell states with the references. This realizes its map up to scale by postselection. Full-rank noisy inputs give positive acceptance. Finite loss forces each positive-weight accepted branch to have $b_0=0$ by taking all rates to zero. Null clean success is allowed.

At the batch $(\delta/r,\delta,\ldots,\delta)$ put
$$
 t=\delta/(1-\delta)=1/99,\quad z=\frac{\delta/r}{(1-\delta/r)t},\quad
 W_w=t^w(1-(1-z)w/15).
$$
Under a uniform random permutation the mass of each specified weight-$w$ mask is proportional to $W_w$. Put $B=\sum W_{|e|}|b_e|^2$, $G=\sum W_{|e|}|g_e|^2$, and $B_R,G_R$ the same sums using the zero-one RM rule. The system is
$$
 B G_R\ \ge\ B_R G \quad\text{for every pure stabilizer ray with }b_0=0. \tag{1}
$$
There are finitely many rays and each sum is affine in $z$. The odds comparison also works if $G=0$. Permutation mixing averages joint probabilities before dividing and preserves $s$. Thus if (1) holds, no mixture can beat RM on the entire orbit of this batch. This proves sufficiency by Yang (S75).

## 3. Why one strict violation suffices

The orbit is the **only** maximizing set for RM. For clarity we verify strictness. Under the product odds conditioned on the binary kernel $C$ of the label matrix, use $\chi_v(e)=(-1)^{v\cdot e}$. The derivative of conditional error with respect to log odds at $i$ is $\operatorname{Cov}(\chi_{\bf1},\chi_i)/4$. It is strictly positive. Indeed express twice the covariance as the expectation of the product of differences on two independent copies. Group by the difference mask $d\in C$. Only odd $d$ with $d_i=1$ contribute, leaving a positive constant times $\chi_{{\bf1}+i}(e)$ summed with the two-copy weights. On the support of $d$ the weights are constant in $e$. Off that support they are products of positive constants times $1+a_j\chi_j$ with $0<a_j<1$. Every term in the expansion sums nonnegatively on $C$ by character orthogonality. For strictness take a label triple $i,j,i+j$ through $i$. A linear form zero on label $i$ and one on $j$ is one on $i+j$. Its full evaluation vector lies in $C^\perp$, so $\mathbf1+i$ modulo $C^\perp$ has a representative off the triple, occurring with positive coefficient.

Hold one minimum fixed and increase all other coordinates to $q$. At fixed $q$, Yang (S76)–(S77) shows strict decrease of the resulting ratio in $s$ up to $q$. Thus $s=q/r$ is forced. Along this ray each harmful mask probability has logarithmic derivative in $\log q$ at least $3-12q/(1-q)>1$ and acceptance is nonincreasing by the positive dual enumerator in $1-2p_i$. Thus $q=\delta$ is forced as well.

If a ray violates (1), mix its uniformly permuted protocol into RM with probability $\epsilon>0$. Its conditional ratio is strictly better on a closed neighborhood of the orbit (relative to the domain), bounded away from zero rates. There both acceptance probabilities are bounded below, so the improvement over RM is uniform for each fixed $\epsilon$. Off this neighborhood RM has a uniform gap below its maximum, by compactness after adjoining the zero batch where its ratio tends to zero. The added joint bad mass divided by $s$ is uniformly bounded since $b_0=0$ and $q\le rs$. RM success is at least $(1-\delta)^{15}$. Consequently the change in the ratio is uniformly $O_r(\epsilon)$ off the neighborhood, proving necessity.

## 4. Reductions preserving a linear tilt

Write $\rho=(9/25)t^2$. There are $15\cdot14/6=35$ harmful triples, and all remaining harmful masks have weight at least five. Thus
$$
 B_R/G_R\le 35t^3+\binom{15}5 t^5(1+t)^{10}<\rho.
$$
Except when identifying the RM rule explicitly, we certify $B\ge\rho G$. After removing inputs use weights $t^w(1-w/D)$ with $m$ remaining inputs and $D\ge(15+m)/2$, including $D=\infty$. Initially $D=15/(1-z)$. For any group of removed masks giving the same remaining state up to scalars, sum the squared scalar weights times their untilted $t^j$. Taking out a positive common factor replaces $D$ by $D-\bar j$, where $\bar j$ is the resulting weighted mean removed weight. Zero groups may be ignored.

* A product input stabilizer can be removed. Its clean overlap probability is between $(1-1/\sqrt2)/2$ and $(1+1/\sqrt2)/2$, so $\bar j\le t(1+\sqrt2)^2/(1+t(1+\sqrt2)^2)<1/2$. This includes a constant computational bit.
* For two inputs equal or opposite on the computational support, contract on each fault parity. On support $(x,x)$ or $(x,1-x)$ the T amplitudes restrict to a common scalar times a two-term stabilizer Bell vector, with relative phase a fourth root of unity. The fault signs depend, up to overall signs, only on parity. Thus the remaining state is zero or a pure stabilizer up to scale. The removed means are $1$ for odd and $2t^2/(1+t^2)$ for even parity.

The bound on $D$ persists and all comparisons add. Projection of the computational support, even with cancellations, cannot increase its fixed-mark dimension. A product stabilizer mark has conditional bad probability at least $(1-1/\sqrt2)/2$ and passes immediately. The only special RM exception in §6 has all fifteen inputs, so no earlier tilt modification can affect it.

## 5. Short marked Paulis, regardless of support dimension

Remove all product inputs first. A stabilizing Pauli involving such a factor restricts to a stabilizer up to sign on the others since the factor must be an eigenvector. The remaining single-input marginals are maximally mixed by the Pauli expansion. Pad the at most two input sites of the marked Pauli to an inside set of size $l=\min(2,m)$. There are $a=m-l$ outside sites. Set $h=\lfloor a/2\rfloor$.

For a fixed outside sign pattern of weight $w$, let $b,g$ be vectors over inside signs and let $M=\|b\|^2+\|g\|^2$. In the T sign basis the input Pauli acts by a unitary $U$ on the inside. The mark Pauli $Z$ swaps signs, so $g$ is a phase times $Ub$. For $X,Y$ both entries of the first row have modulus $1/\sqrt2$. Using $U^2=1$ in the first component of the stabilizer equation gives $g=\theta\sqrt2 Ub+\theta'b$ for unit phases. Consequently
$$
 M\le7\|b\|^2,\qquad \|g\|_t\le(\sqrt2/t+1)\|b\|_t,
$$
where squared norms with subscript $t$ weight each inside pattern by $t^{\text{weight}}$. This uses the norm distortion $t^{-l/2}\le 1/t$. With $B_w,G_w$ denoting the contributions of this particular outside pattern, for $w\le h+1$ we obtain
$$
 \rho G_w\le\frac{(9/25)(\sqrt2+t)^2}{1-l/(D-w)}B_w.
$$
The denominator is at least $11/15$, and at least $13/17$ for $w\le h$, by $D\ge(15+m)/2$. Hence these multipliers are less than one and $.96$, respectively. For $w\le h$ we also have $1-(w+l)/D\ge2/5$ and $B_w\ge (2/5)t^{h+2}M/7$.

Summed over all outside patterns, $M$ is a probability law of mean weight $a/2$. Thus its mass through $h$ is at least $1-a/(2(h+1))\ge1/14$ since $a\le13$. All patterns above $h+1$ together cost at most $\rho t^{h+2}$ in negative contributions to $B-\rho G$. The surplus through $h$ is at least $.04(2/5)t^{h+2}/98$, larger than this cost. This proves the short-Pauli test even if there is no clean success.

## 6. The finite certificate

### 6.1 Coverage

Assume the previous reductions do not apply and the mark varies. Stabilizer support is affine. Complement computational bits on an occupied word using local $(X+Y)/\sqrt2$, a Clifford diagonal in the T sign basis, so the support contains zero without affecting the comparison. Parametrize words by $(x,o)\in\mathbb F_2^k\times\mathbb F_2$, where $o$ is the mark and input $i$ is
$$
 v_i\cdot x+\lambda_i o.
$$
The $v_i$ span. A zero column gives either a constant or a two-site $Z$ relation with the mark. A repeated column gives an input contraction for identical lifts, and a three-site marked $Z$ relation for different lifts. Thus the columns are distinct and nonzero. This also eliminates $k=0$ (if $m=0$ the mark is a product). Choose a column basis as the standard basis, order the columns, and shift $x$ by a vector times $o$ to set all basis lifts to zero.

The stabilizer bra amplitudes on support are a common factor times $i$ raised to a linear form modulo four plus twice a binary quadratic. Indeed diagonal stabilizers impose the affine support equations and Pauli translations span their common direction space by rank counting. Apply translations for a basis in fixed order. Each contributes a fourth root and a sign linear in earlier choices, giving that form.

Write $V$ for the column matrix. For each binary vector $\ell$ of length $k$ and square-free homogeneous binary quadratic $Q_2$, start from
$$
 W_o(x)=\omega^{|V^t x+\lambda o|+o+2\sum_j\ell_j x_j+4Q_2(x)}.
$$
Take unnormalized Walsh transforms $X$ of $W_0$ and $Z'$ of $W_1$ times $i^p$ for $p=0,1,2,3$. The high bits of the linear coefficients and the mark cross terms give independent Walsh shifts $s',u$. The sign convention in the second slice absorbs a shift by two in $p$. For $v=\bigoplus_{i\in e}v_i$ and $b=\lambda\cdot e$ this gives the unnormalized amplitudes
$$
 b_e=X(s'+v)-(-1)^b Z'(u+v),\qquad
 g_e=X(s'+v)+(-1)^b Z'(u+v).
$$
In particular for $n=2^k\le16$ their squared moduli are at most $H=4n^2\le1024$.

[check.cpp](check.cpp) enumerates subsets containing a basis for $k=1,\ldots,4$. It traverses each orbit by elementary binary row additions, including intermediate sets without the standard basis. These additions generate the full linear group since swaps take three additions. An input permutation is immaterial. For each retained set it tries $2^{m-k}$ lifts, $2^{k(k+1)/2}$ choices of low linear bits and quadratics, four relative phases and $2^{2k}$ shift pairs. This counting can include equivalent rays.

### 6.2 Bounds verified by the program

For each case it suffices to bound the bad sum from below using tilt $1-2w/(15+m)$ and the good sum from above with no tilt.

1. $G\le H(1+t)^{15}<7H/6$. A clean bad square at least $1/20$ or a sum of single-fault bad squares at least six suffices, since single tilt is at least $7/8$. The program next uses both together and the actual clean good square plus $H/6$ as an upper bound. In scaled integer units the latter allowance may be rounded down since $(100/99)^{15}-1<.163$ and the scale is $2\cdot10^7$.
2. For remaining cases group masks up to weight $k$ by $(w,v,b)$. Ignore the higher bad terms and bound the higher good sum by
$$
 H\frac65\binom m{k+1}t^{k+1}
$$
by the geometric ratio bound $15/99<1/6$, or zero if $m=k$. The routine named test clears denominators including $15+m$ and $5\cdot99^{k+1}$.
3. Amplitudes are four integer coefficients on $1,\omega,i,\omega^3$. For coefficients $(A,B,C,D')$, twice the square modulus is
$$
 2(A^2+C^2)+(B-D')^2+(B+D')^2+2\sqrt2\,[A(B-D')+C(B+D')].
$$
The program brackets $\sqrt2$ by $14142135/10^7$ and $14142136/10^7$ and uses the appropriate endpoints. All arithmetic is integral. Coefficient magnitudes are bounded by 32, with sum of magnitudes at most 32. Squared bounds in scaled units are below $10^{11}$, and even 15 such terms fit signed 64 bits. The deeper sums use signed 128 bits. A conservative bound on either side after clearing denominators is $2^{15}\cdot99^5\cdot30\cdot10^{11}\cdot 6\cdot25\cdot99^2<10^{34}$. Masks use at most 16 bits.

[Output](check.txt) records **5,301,093,920** cases. Exactly one required the RM exception and none remained unresolved. For that exception $m=15,k=4$, $\lambda_v=1+\mathbf1\cdot v\bmod 2$ and both shifted spectra have the same nonzero value at zero and vanish elsewhere. Hence every nonzero syndrome is rejected. At zero syndrome the lift parity is fault parity, giving exactly the RM bad and good rule times one common constant. These properties are checked directly. The corresponding RM ray is also a stabilizer construction, for example use the uniform linear support with all nonzero columns and lift identically one before basis normalization. Slice zero has weight zero or eight, and slice one including the mark has weight sixteen or eight. A sign on the latter slice makes the clean mark good. Thus RM is available in the covered class.

## 7. A structural sufficient condition

Suppose the direction rows at fixed mark are triorthogonal in the sense that every triple product including repeated indices sums to zero modulo two. Then $k\le4$ or the contractions and short tests suffice. To see this take the nonzero columns of odd multiplicity, adding the zero vector if needed for even size. On this set every polynomial of degree at most three has even sum. A nonempty binary set annihilating polynomials through degree $d$ has size at least $2^{d+1}$. For degree zero this is parity. For higher degree split on any nonconstant affine bit. Each half annihilates through $d-1$ by multiplying by its indicator. At equality every nonconstant linear test is balanced, so Fourier inversion on the affine span makes the set the whole affine span. Here there are at most sixteen points, hence a nonempty set must be a four-flat through zero with all fifteen nonzero points used exactly once. Otherwise all nonzero columns have even multiplicity. Zero columns give constants or short marked Paulis. Pairs with unequal lifts give short Paulis. If all paired lifts agree one may contract all pairs, ending with just a stabilizer mark on each nonzero path. This is a condition on the chosen support direction, not a hypothesis needed by the enumeration.

## 8. A residual class actually occurs

Take the binary length-twelve code $C$ consisting of six repeated-bit pairs with even sum of the six bits, together with their translate by $101010101010$. It has dimension six, is self-orthogonal and hence self-dual, and has minimum distance four. The uniform vector on $C$ is a CSS stabilizer invariant under twelve Hadamards by the binary Fourier transform. Read one coordinate as the output of the associated eleven-input map. Feeding eleven positive Hadamard eigenstates gives a nonzero positive-eigenvalue output, by invariance and positivity of the amplitudes. Rotate inputs by $R_x(\pi/2)$ taking the T state to that eigenstate up to phase, and the output by the inverse. The map is implementable by the projection construction in §2.

In the marked frame of §2 the old $Y$ axes become $Z$ axes up to signs (the input rotation is symmetric). The pure $Y$ strings of the original stabilizer have supports exactly $C$, since its $X$ and $Z$ spaces both equal $C$. Consequently the new computational direction is $C^\perp=C$ and its fixed-mark dimension is five. No nonidentity stabilizer has weight below four even after the rotations. Four unused inputs can be supplied and discarded. This branch passes the clean condition and escapes the stated reductions. This is a counterexample to exhaustiveness of those reductions.

We can still exclude this example by hand. In the Hadamard basis take the positive eigenvector $(1,u)/\sqrt{1+u^2}$ and the negative eigenvector $(-u,1)/\sqrt{1+u^2}$, where $u=\sqrt2-1$. A single bad input together with a bad mark corresponds to two negative vectors in the overlap with the normalized uniform code state. For positions $J$ of these two signs the amplitude, up to a phase, is
$$
 \frac{\sum_{c\in C}(-1)^{|c\cap J|}u^{|c\triangle J|}}{8(1+u^2)^6}.
$$
The numerator is $6(u^2-2u^6+u^{10})$ when both sites belong to the same pair and $2(u^2-2u^6+u^{10})$ otherwise. Indeed in the repeated half, each selected singleton of a pair contributes $u$ with a sign given by that bit, and in the translated half each double selection contributes $-u$. Summing the six bit choices with the even-parity indicator $(1+(-1)^{\sum b_i})/2$ gives the two polynomials. The resulting squares are $9/4096$ for the partner and $1/4096$ for each of the other ten. Thus the residual $B\ge(7/8)t\,19/4096>\rho$ and $G\le1$. This check of one residual ray leaves the general dimension-five stratum open.

## 9. Explicit small-cap corollary

With Gao, Yuan and Yao's positive fifteen-input classification as an additional input, RM is optimal for all finite spreads when $0<t=\delta/(1-\delta)\le2^{-55}$. Here is a uniform constant for the small-cap argument in the proposal.

Let $j$ be the first accepted weight of a nonzero ray and $k_b$ its first bad weight (infinity if absent). We have $j\le7$ since product inputs can be fixed clean with nonzero overlap and the other input signs have mean total weight at most $15/2$ in the normalized squared-overlap distribution. If $k_b\ge j+3$, prefix an accepted mask of weight $j$ by applying its $Z$ flips. The new map is bright and has no harmful masks through two. By Supplement XIV N9 it has the RM rule up to error-preserving equivalences. If $j>0$, a line triple through a prefixed site would give an original harmful mask of weight at most $j+1$. Thus $j=0$ and the ray has the RM rule.

Otherwise $k_b\le j+2\le9$. Every nonzero squared overlap $P$ in the normalized sixteen-site T sign basis is at least $2^{-48}$. In fact the stabilizer projector expansion gives $2^{24}P\in\mathbb Z[\sqrt2]$ since each Pauli expectation is zero or $\pm2^{-w/2}$ with $w\le16$ and the projector prefactor is $2^{-16}$. The conjugate of $P$ is the probability for the complementary sixteen signs, at most one. The nonzero algebraic norm of $2^{24}P$ proves the bound. Therefore $B\ge (2/5)2^{-48}t^{j+2}$ and $G\le t^j$. Since $(2/5)2^{-48}>36\cdot2^{-55}$ and RM odds are below $36t^3$, (1) follows. Its sufficiency proof applies unchanged here.

At the requested one-percent cap the general case of residual dimension at least five without a short marked Pauli remains open in this work.
