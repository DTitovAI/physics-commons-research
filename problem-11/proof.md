# Cyclic symmetry breaks at eight copies of the equatorial magic state

Let $S$ shift the $n$ qubits by one site around a cycle and $\xi=e^{i\pi/4}$. Write $T_n=2^{-n/2}(|0\rangle+\xi|1\rangle)^{\otimes n}$. Let $V_n$ be the complex span of all stabilizer rays individually fixed by $S$ up to a phase.

**Result.** At seven copies the least number of such rays giving $T_7$ is **14**. At every $n\ge8$ there is no such exact decomposition regardless of length. In fact

$$
 \max_{v\in V_n,\ \|v\|=1}|\langle v,T_n\rangle|^2 \le 7/8 \qquad(n\ge8).
$$

A single explicit permutation of the computational basis improves these upper bounds to $3/4,5/8,11/16,13/24,31/64$ for $n=8,9,10,11,12$, respectively. The impossibility of exact representation holds also for $(|0\rangle+\lambda|1\rangle)^{\otimes n}$ if $\lambda\ne0$ and $\lambda^4\ne1$.

The restriction is **termwise** invariance under the same cycle. An orbit sum of noninvariant stabilizer states is outside this restriction on the summands. There is no new lower bound of 14 on unrestricted rank.

## 1. An extra symmetry forced by the cyclic shift

Only the eigenvalue-one sector matters. Averaging over powers of $S$ keeps the target, removes the other eigenvectors and cannot increase the number of summands. For the overlap bound one can project onto this sector and renormalize.

Identify bit strings with $R=\mathbb F_2[z]/(z^n-1)$. Multiplication by $z$ shifts the bits. Write $a^*=a(z^{-1})$. We prove that for **every unit** $a$ of $R$, each shift-fixed stabilizer vector has equal amplitudes at $b$ and $Ub$ for all $b$, where $U$ is multiplication by $a^*/a$.

Use the standard affine quadratic description of stabilizer states. Their support is an affine binary space and, up to an overall scalar, their amplitudes there are $i^{q(x)}$. In affine coordinates $q$ is a constant plus linear terms modulo four and twice a binary quadratic. Equivalently its second difference on directions $u,v$ is a constant $2B(u,v)$ modulo four for a symmetric binary bilinear form $B$. This property survives affine precomposition.

If $b$ is in the support, so are all its cyclic shifts and every sum of an odd number of these shifts. Each unit has odd weight by evaluation at 1. Consequently $c=a^{-1}b$ is in the support, as is $Ub=a^*c$. The inverse implication uses the inverse unit. On the affine space of odd strings $t$, consider the exponent of the amplitude at $tc$. It is defined everywhere there, invariant under cyclic shift, and quadratic in the sense just given.

Every such exponent on odd strings is invariant under reversal $t\mapsto t^*$. Indeed, on the even direction space its polar form is shift invariant. This space is spanned by $u_j=e_j+e_{j+1}$, with indices taken modulo $n$. The matrix $B(u_i,u_j)$ depends on $j-i$ and is even in that difference by symmetry. Reversal sends $u_j$ to $u_{-j-1}$ and therefore preserves the polar form. The difference of the reversed and original exponents has zero second differences, so it is affine with additive part valued in $\{0,2\}$. It vanishes at every $e_j$ by shift invariance. These points affinely span all odd strings, proving the assertion. Apply it to $a,a^*$ to conclude. This argument includes even $n$ and does not divide by $n$.

## 2. Two weights and an all-length obstruction

Choose $a=1+z^r+z^s$ as follows:

* If $7\nmid n$, use $(r,s)=(1,3)$.
* If $7\mid n$ and $15\nmid n$, use $(1,4)$.
* If $105\mid n$, use $(n/15,3n/15)$.

The first polynomial is irreducible of degree three with roots of order seven. The second has no linear or irreducible quadratic divisor over $\mathbb F_2$ and has roots of order fifteen (order five would give the different fifth cyclotomic polynomial). In the third case the substituted variable at any $n$-th root has order dividing fifteen. Thus each chosen polynomial is a unit, including when $z^n-1$ has repeated roots.

For $n\ge8$ in these cases, $x=a^2$ has weight three and $y=aa^*$ has weight seven: the six differences $\pm r,\pm s,\pm(s-r)$ are distinct and nonzero modulo $n$, and $0,2r,2s$ are distinct. But $Ux=y$. The corresponding $T_n$ amplitudes are opposite. More generally $\lambda^3\ne\lambda^7$ under the stated assumptions.

## 3. A uniform approximation gap

$U$ is binary orthogonal since the transpose multiplier is its reciprocal. Thus $d(b)=|Ub|-|b|$ modulo four is additive: the cross terms in the weight of a binary sum cancel modulo four by orthogonality. All $d(e_j)$ agree by cyclic symmetry and lie in $\{0,2\}$. Since $Ua=a^*$ and $a$ has odd weight, $d(e_j)=0$ for every $j$.

The Boolean function $P(b)=(|Ub|-|b|)/4\bmod 2$ has degree at most three. Indeed expand each XOR as an integer multilinear polynomial, whose terms of degree $k\ge1$ carry a factor $(-2)^{k-1}$. Every coefficient of the weight difference is divisible by four by Boolean inclusion-exclusion on the values just proved divisible by four. After division, degrees at least four vanish modulo two. Also $P(x)=1$. Any nonzero binary multilinear polynomial of degree at most three is one on at least a fraction $1/8$ of the cube: fix an actual highest-degree monomial and assign all other bits arbitrarily. Its coefficient survives, so at least one assignment of its at most three variables works.

Write $\mathcal U|b\rangle=|Ub\rangle$. The overlap $\operatorname{Re}\langle T_n,\mathcal U T_n\rangle=1-2\Pr[P=1]\le3/4$. Every shift-fixed stabilizer vector is fixed by $\mathcal U$. If $\Pi$ is the orthogonal projector onto this latter fixed space, then

$$
 \|\Pi T_n\|^2\le \|(I+\mathcal U)T_n/2\|^2\le 7/8 .
$$

The first inequality follows by projecting the average. For the five finite sizes in the statement, [verify.py](verify.py) computes $\|\Pi T_n\|^2$ exactly. On each cycle $C$ of the basis permutation the amplitudes differ only by signs. Sum $(\sum_{b\in C}(-1)^{(|b|-|b_C|)/4})^2/|C|$ over cycles with any representative $b_C$, then divide by $2^n$. These are upper bounds on the cyclic-stabilizer overlap, with no assertion of saturation.

## 4. Seven copies, an exact finite calculation

Here are details of the finite proof and its independently executable certificate. The program uses integers for bit strings, exact linear algebra for rank, and two Gaussian-rational coordinates for every number involving $\xi^{-1}$. There is no numerical rank threshold.

### Complete dictionary

For odd $n=7$ a shift-invariant affine support contains a fixed point: sum the seven shifts of any supported string. Thus the offset can be taken as zero or all ones. Its direction space is an ideal in $R$, generated by a monic divisor $g$ of $z^7-1$. A basis consists of the first $7-\deg g$ shifts of $g$. The code enumerates the divisors and distinct fixed cosets.

Every supported phase extends to an ambient quadratic by extending affine coordinates (extend a basis of directions and project). Average the extended exponent over cyclic shifts modulo four, multiplying by the inverse of seven modulo four. It agrees on the original support. Up to a constant the resulting phase has the form

$$
 d |b|+2\sum_{j=1}^3 m_j \sum_{i=0}^6 b_i b_{i+j}\pmod4 ,
 \qquad d\in\mathbb Z/4,\quad m_j\in\{0,1\}.
$$

Conversely each enumerated ray is a stabilizer state since every affine restriction has the required quadratic form. Deduplicating these amplitudes projectively gives **66** rays. The only possible cyclic eigenvalue of a fixed ray here is one, since ratios of supported phases are fourth roots and the shift has order seven.

### Parity pairs and all coefficient choices

Identify odd positions with even positions by complement. Take the 11 even-only rays $E_j$ normalized to have value one at zero, and put them in the columns of $E$ in program order. All entries are real. The program checks entrywise that the full 66 rays are precisely the following six possibilities for each $j$:

$$
 (E_j,0),\quad(0,E_j),\quad(E_j,i^h E_j),\quad 0\le h<4 .
$$

Let $b$ run over the 64 even strings, $f_b=i^{|b|/2}$ and $\eta=\xi^{-1}$. The unnormalized target is $(f,\eta\bar f)$. Set $c=(1/8,\ldots,1/8,-1,-1,1)$ with eight initial entries $1/8$, and

$$
 r=(6-2i,2-2i,2-2i,2+2i,2-2i,2+2i,2+2i,6+2i,2,2,0).
$$

The checked identities are $\operatorname{rank}E=10$, $Ec=0$, $E(-c\odot r)=f$, with componentwise multiplication. Hence every possible pair of total coefficients on column $j$ is

$$
 c_j(t-r_j,\ u-\eta\bar r_j)
$$

for common parameters $t,u\in\mathbb C$. This includes all complex choices, even those outside the field used in the calculation.

### Minimization

Each pair costs two rays except when one coordinate is zero or the second is $i^h$ times the first. These six conditions are affine lines in $(t,u)$. A nonzero pair on any of the lines costs one ray. The zero pair costs zero. The sum of the costs is minimized at an intersection of nonparallel lines. Indeed, from a point on just one geometric line one may move along it to an intersection without losing a satisfied condition, and a generic point has no savings. Both directions of coordinate lines are available. At an intersection the coordinates lie in $\mathbb Q(i)+\eta\mathbb Q(i)$, so all comparisons reduce to pairs of exact Gaussian rationals since $\eta\notin\mathbb Q(i)$.

The enumeration gives **412 distinct intersections** and minimum **14**. The 14 selected rays are converted back to affine normal form in [the control](submission/decompositions.json). The official checker independently solves for coefficients and verifies that this support works. The minimum and the obstruction beyond seven require the argument above.
