# A four-eigenvalue separability test for conjugate local diagonal unitary invariant states

Partial result for [OpenPhysics Problem 70](https://openrsi.foundation/openrsi-physics/#task-frontier-appt-separability). The problem asks whether every absolutely PPT bipartite state is separable. Here PPT means positive under partial transpose. Absolute PPT (APPT) requires PPT after every **global** unitary conjugation.

## Statement

On two copies of $\mathbb C^d$, suppose $R$ is invariant under $D\otimes\overline D$ for every diagonal unitary $D$ in fixed local bases. Equivalently,

$$
R=\sum_{i,j} C_{ij}|ii\rangle\langle jj|
  +\sum_{i\ne j} b_{ij}|ij\rangle\langle ij|,
\qquad C\succeq0,\quad b_{ij}\ge0.
$$

The ordered pairs can have different populations, including $b_{ij}\ne b_{ji}$. The matched block $C$ is an arbitrary complex Hermitian positive semidefinite matrix. Normalization is immaterial.

**Theorem.** Let $d\ge2$ and fix ordered eigenvalues $\lambda_1\ge\dots\ge\lambda_N\ge0$, $N=d^2$. All invariant states with this spectrum are separable if and only if

$$
\lambda_1\le\lambda_{N-1}+2\sqrt{\lambda_{N-2}\lambda_N} \tag{1}
$$

In particular every APPT state of the displayed form is separable, in every local dimension. When (1) fails, the same spectrum admits an invariant state whose partial transpose has a negative eigenvalue. The quantifier over all realizations with this symmetry matters. A diagonal, separable realization exists for every spectrum. Local changes of basis are allowed. A general global rotation can leave the class.

The same equivalence holds for $m\times n$ systems with $m,n\ge2$ if the matched block runs over $i\le\min(m,n)$ and all other product basis positions have only diagonal populations. The square case is exactly the full conjugate local diagonal unitary invariant (CLDUI) class.

**Consequence for the search for counterexamples.** No block-positive entanglement witness of this symmetry detects any APPT state, including states without the symmetry. Indeed, averaging an APPT input over these local rotations preserves APPT by convexity. The average is separable by the theorem, and averaging preserves the expectation of an invariant witness. This argument also applies after a local change of basis.

## Four eigenvalues at a time

Given any four eigenvalues occupying distinct slots, assign their values $x,y,z,w$. Condition (1) gives

$$ w\le z+2\sqrt{xy}. \tag{2} $$

To see this, for $a\le b\le c$ the smallest expression obtained by placing one of them outside the square root is $b+2\sqrt{ac}$. Both comparisons follow by factoring the difference of square roots. The three selected ordered values dominate the bottom three eigenvalues entry by entry. Also $w\le\lambda_1$.

For APPT, (2) follows directly. A Schmidt-rank-two unit vector has partial-transpose eigenvalues $u^2,v^2,uv,-uv$ and zeros, for $u,v\ge0$, $u^2+v^2=1$. Rotate any four eigenvectors of the state onto these four slots. APPT gives $xu^2+yv^2+(z-w)uv\ge0$ for all such $u,v$, which yields (2), including zero eigenvalues by continuity. In particular, choosing the four extremal slots yields (1). The spectral test is classical. We use it as the input to the separable construction below. [Hildebrand](https://arxiv.org/abs/quant-ph/0502170), [Johnston](https://arxiv.org/abs/1309.2006).

**Necessity for all invariant realizations.** Assign $\lambda_1,\lambda_{N-1}$ to $(|11\rangle\pm|22\rangle)/\sqrt2$ respectively. Put $\lambda_{N-2},\lambda_N$ on $|12\rangle,|21\rangle$ and distribute the remaining eigenvalues on the other product basis vectors. This state has the required symmetry. Its partial transpose has a principal minor with determinant $\lambda_{N-2}\lambda_N-(\lambda_1-\lambda_{N-1})^2/4$, strictly negative whenever (1) fails. The rest of the proof establishes sufficiency.

## A bound on the overlap of two rows

Write $F_{ij}(S)=\sum_k |S_{ik}||S_{jk}|$ for $i\ne j$. For Hermitian $S=aI+LH$, where $a,L\ge0$ and $0\preceq H\preceq I$, we use two estimates:

1. If $L\le2a$, then $F_{ij}(S)\le aL+L^2/2$.
2. For $a=0$, $F_{ij}(S)\le 9L^2/16$.

Here is a dimension-independent proof. Put $h=H_{ii}$, $k=H_{jj}$, $v=|H_{ij}|$, and $t=(h+k)/2$. Positivity of the two principal minors of $H$ and $I-H$ gives $v\le\min(t,1-t)$. The squared norms of the parts of rows $i,j$ outside columns $i,j$ are at most $h-h^2-v^2$ and $k-k^2-v^2$ by $H^2\preceq H$. Apply Cauchy–Schwarz to these tails and bound their product of norms by the arithmetic mean of the squared norms. Since $(h^2+k^2)/2\ge t^2$, this gives

$$ F_{ij}(S)\le 2aLv+L^2[t-(t-v)^2]. \tag{3} $$

For $t\le1/2$ the right side is at most $aL+L^2/2$. For $t=1/2+u\ge1/2$ it is increasing in $v$ up to $v=t$. Substitute $v=1-t$ to obtain

$$
aL+L^2/2+(L^2-2aL)u-4L^2u^2 .
$$

This proves the first estimate. For $a=0$, completing the square gives $1/2+u-4u^2\le9/16$. The constant $9/16$ is sharp for this factor estimate. For $H=I-zz^*$ with $z=(\sqrt{3/8},\sqrt{3/8},1/2)$ the first two rows give equality.

## Constructing a Gram factor within the available populations

Assume $d\ge3$ and first take $p>0$, where $p\le q$ are the two smallest **directed** populations $b_{ij}$, counted with multiplicity. Put $b=\sqrt{pq}$, $s=\lambda_{\min}(C)$ and $M=\lambda_{\max}(C)$. Apply (2) to the slots for $s,M,p,q$. Apply it once more with the negative slot assigned to a third directed population $r\ge q$, distinct as a slot from $p,q$. This gives

$$ M-s\le 2b,\qquad M\le p+2\sqrt{sq},\qquad q\le p+2\sqrt{sq}. \tag{4} $$

There are enough slots even at $d=3$. If $M=s$, use separate eigenvectors of $C$ for its two equal extreme eigenvalues.

We construct $C=SS^*+cI$ with $c\ge0$ and $F_{ij}(S)\le b$ for every pair.

* If $M\le9s$, take $S=\sqrt C$ and $c=0$. Its spectrum lies between $a=\sqrt s$ and $a+L=\sqrt M$, with $L\le2a$. Estimate 1 gives $F_{ij}(S)\le (M-s)/2\le b$. A scalar factor has zero row overlap.
* If $M>9s$, take $S=\sqrt{C-sI}$ and $c=s$. We show $M-s\le7b/4$. First, $p\le3s$ would give $q\le3s+2\sqrt{sq}$, hence $q\le9s$, then $M\le9s$. Thus $p>3s$. From $q\le p+2\sqrt{sq}$ we get $q\le3p$ by solving the quadratic in $\sqrt{q/p}$. Set $v=(q/p)^{1/4}\in[1,2]$. Since $2\sqrt{s/p}<2/\sqrt3<3/2\le1+1/v$,

$$
b+2\sqrt{sb}-(p+2\sqrt{sq})=
(v-1)\bigl[p(v+1)-2v\sqrt{sp}\bigr]\ge0.
$$

  Consequently $9s<M\le b+2\sqrt{sb}$. This implies $s<b/4$, since $b\le4s$ would give $M\le8s$. For $u=\sqrt{s/b}<1/2$, we have $(M-s)/b\le1+2u-u^2=2-(1-u)^2\le7/4$. Estimate 2 now gives $F_{ij}(S)\le(9/16)(M-s)\le63b/64<b$.

## Turning the factor into product states

If $p=q$, set all weights $g_i=1$. If $p<q$, the unique least directed entry is $b_{i_0 j_0}=p$. Set $g_{i_0}=\sqrt{p/q}$ and all other weights to 1. Then

$$ (g_i/g_j)F_{ij}(S)\le b_{ij} \qquad(i\ne j). \tag{5} $$

Indeed, the cost on an edge leaving $i_0$ is at most $p$, on one entering $i_0$ it is at most $q$, and on all other edges it is at most $b\le q$.

For each column $z$ of $S$, take the product vector with local coordinates

$$
x_i=\operatorname{phase}(z_i)\sqrt{g_i |z_i|},\qquad
y_i=\sqrt{|z_i|/g_i}
$$

with any phase for a zero coordinate. Average its unnormalized projector over $D\otimes\bar D$, choosing diagonal phases independently among the three cube roots of unity. The matched vectors $|ii\rangle$ share the trivial character, and all $|ij\rangle$ for $i\ne j$ have distinct nontrivial characters. Thus this is a finite separable sum with matched block $zz^*$ and directed populations $(g_i/g_j)|z_i||z_j|$. Summing over columns leaves $cI$ on the matched coordinates and the nonnegative residuals from (5) on the other product basis vectors. These diagonal residuals complete an explicit separable decomposition of $R$.

For zero populations, apply the proof to $R+\varepsilon I$ and take the limit in the closed finite-dimensional separable cone. Condition (2) persists upon adding $\varepsilon$ to every eigenvalue, since its left and the outside term on the right increase equally.

For a two-dimensional matched block, (2) gives $M-s\le2\sqrt{b_{12}b_{21}}$. Since $2|C_{12}|\le M-s$ by the two-by-two eigenvalue formula, we have $|C_{12}|^2\le b_{12}b_{21}$. A Gram factor of $C$ obtained by pivoting on $C_{11}>0$ has only one column nonzero in both rows, with overlap $|C_{12}|$. If $C_{11}=0$, $C$ is diagonal. Choose $g_1/g_2=\sqrt{b_{12}/b_{21}}$ for positive populations and apply the same construction, with zeros treated by a limit. In rectangular dimensions, apply the proof to the matched coordinates and their crossing pairs. Extra diagonal entries already give product projectors. Formula (2) applies to the same chosen slots in the full spectrum. The one-dimensional case is immediate.

## Why the unrestricted problem still needs another step

With two qutrits, the spectrum $(3,3,1,1,1,1,1,1,1)$ satisfies (1) at equality. Every CLDUI realization is therefore separable. Yet take $R=I+2P_{12}+2P_{13}$, where $P_{ij}$ is the projector onto $(|ij\rangle-|ji\rangle)/\sqrt2$. This other realization has partial-transpose expectation $-1/3$ on $(2|11\rangle+|22\rangle+|33\rangle)/\sqrt6$. Thus the set of spectra in the theorem is strictly larger than APPT. The negative expectation excludes this particular spectrum from APPT.

## Example outside two published sufficient tests

For two qutrits take $b_{ij}=1$, $z=(2,2,1)/3$, and

$$ C=\tfrac14 I+\tfrac{319}{324}zz^*. $$

Before trace normalization the spectrum is $(100/81,1,1,1,1,1,1,1/4,1/4)$. Hildebrand's two qutrit APPT matrices both reduce to the same matrix with diagonal $(1/2,2,2)$ and only one pair of nonzero off-diagonals, $-319/324$ in slots $(1,2),(2,1)$. Its leading $2\times2$ determinant is $3215/104976>0$. Hence this example is strictly APPT. Its actual partial transpose is positive definite too. Its largest eigenvalue is simple and its eigenvector has unequal Schmidt coefficients, so it is outside every maximally-entangled Bell-diagonal basis.

The comparison matrix of $C$ (replace off-diagonals by minus their moduli) has determinant $-10272811/1549681956$. Thus the sufficient comparison-matrix test of Johnston and MacLean does not certify this example. Tran's Theorem C would require $181/81\le7/4$, which fails. The Gram factor in our construction has rational entries, $S=I/2+(11/18)zz^*$. The verification program reconstructs the state entry by entry.

## Scope and sources

Johnston and MacLean established the correspondence between this symmetry class and pairwise complete positivity. Their Section 6 treats a finite collection of orientations associated with Hildebrand's criterion via nonpositive off-diagonal entries of a comparison matrix. Here the orientation of the matched block, its phases and all directed populations are free. The row estimates and asymmetric scaling produce the separable decomposition. [Johnston and MacLean, Sections 5–6](https://arxiv.org/pdf/1807.06897).

Patra and Hiesmayr obtain separability in two specified Bell-diagonal families. Tran gives sufficient conditions on the spectrum for absolute separability. The example above distinguishes the present family from those Bell bases and from Tran's linear test. Arunachalam, Johnston and Russo previously ruled out detection of APPT entanglement by several standard tests and witnesses. The APPT problem for arbitrary joint eigenvectors remains open in the sources consulted. [Patra and Hiesmayr](https://arxiv.org/abs/2610.12000), [Tran, Theorem C](https://arxiv.org/html/2611.01492v1), [Arunachalam, Johnston and Russo](https://arxiv.org/abs/1405.5853), [Problem 70](https://openrsi.foundation/openrsi-physics/#task-frontier-appt-separability).

## Reproduction

* Run `python verify.py` with SymPy 1.14. The script checks both three-by-three Hildebrand matrices for two strictly APPT examples, one per Gram-factor branch. The second has asymmetric directed populations. For each example it sums the characters of all $4^3$ local phase rotations and reconstructs the state exactly from product projectors and nonnegative diagonal residuals. It separately checks the sharp row constant, a failed-criterion spectrum, and the unrestricted negative-partial-transpose orientation above.
* In a Mathlib environment run `lake env lean Bounds.lean` (use an absolute path if the file is outside the project). The checked lemmas cover the finite row-moment bound, both row-overlap inequalities and the spectral estimate for $M>9s$. The proof connecting these inequalities to quantum separability is the written argument above. The output and pinned tool versions are in [the replay record](trace/replay.json).
