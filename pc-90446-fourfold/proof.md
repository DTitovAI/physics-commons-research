# Obstructions to algebraic fourfold unbiasedness

The equations and the parameters are those of [PC-90446](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90446). For distinct settings, individual outcomes are denoted by $A,B,C,D$. A pair satisfies $ABA=A/n$. A triple satisfies $A(BC+CB)A=2A/n^2$. Both follow by summation from the fourfold equations. All statements are finite dimensional.

**Theorem 1.** At $n=4$, no quadruple satisfying the equations contains a pair equivalent to the coordinate measurement and a real Hadamard measurement tensored with $I_r$. There is no restriction on either of the two remaining settings or on $r$.

**Theorem 2.** At $n=2^k\ge4$, the Hadamard–Clifford triple of [Designolle and Farkas, Theorem 7](https://arxiv.org/abs/2609.20728) using two aligned Walsh tables has no extension. Alignment means the same labeling of rows by the binary group in both tables, up to the absorptions described below.

**Proposition 3.** At any $n\ge3$, every hypothetical quadruple has even rank. The three loop involutions at each string reduce together to two-dimensional blocks with fixed nonzero oriented volume. The splitting may depend on the string.

Theorem 1 strengthens the four-outcome [fixed-triple obstruction of Huai-Ming Yu](https://github.com/hmyuuu/OP/tree/ab3c43e0d453f5f3c39448506868776a531a3608/research/OP-0002-fourfold-unbiased-measurements). Theorem 2 goes in a different direction. The unrestricted value of $t_*$ remains undecided.

## 1. Four outcomes with just one prescribed pair

Index the coordinates by $0,1,2,3$. As in Yu's normalization, after row signs, column signs and permutations we can use the sign rows
$$
 (++++),\quad (+-+-),\quad (++--),\quad (+--+).
$$
Indeed after making the first row and column positive, the remaining three columns each have a single plus below the first entry, in different rows. Thus $A_a$ is a coordinate projection and each $B$ has blocks $h_i h_j I/4$ for one of these sign vectors $h$.

Fix **only one outcome** $C$ of the third setting. Factoring its rank-$r$ projection by an isometry and using $A_i C A_i=A_i/4$ gives
$$
 4C_{ij}=E_i E_j^*,\qquad E_0=I,
$$
with unitary $E_i$. The gauge is a common right multiplication. In the triple anchored at $A_a$, orthogonality of the four sign vectors applied to
$\sum_j h_a h_j(E_jE_a^*+E_a E_j^*)=2I$
makes every off-diagonal block skew-adjoint. Thus $E_1,E_2,E_3$ are skew-adjoint unitaries anticommuting in pairs.

For every outcome $D$ of the fourth setting let $R=4D-I$. It has zero diagonal. The same argument gives $R_{ij}=G_iG_j^*$ off the diagonal, $G_0=I$ and $G_1,G_2,G_3$ another such family. In particular $R_{ji}=-R_{ij}$. The equations anchored at the first setting imply
$$
 A_a(CR+RC)A_a=0,\quad
 A_a\big[B(CR+RC)+(CR+RC)B+CBR+RBC\big]A_a=0. \tag{1}
$$
In the second equality replacing $D$ by $I$ gives three copies of the lower triple expression. This accounts for the centering factor four. We will also use $\sum_D R=0$.

### A small linear calculation

For the $E$ family the central involution $-E_1E_2E_3$ splits the internal space into signs $+$ and $-$. On sign $s$, the generators are $(U,V,sW)$ tensored with the identity on the multiplicity space, with
$$
 U=\begin{pmatrix}0&i\\i&0\end{pmatrix},\qquad
 V=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad W=UV .
$$
Indeed $E_3=sE_1E_2$ there and $E_2$ unitarily identifies the two eigenspaces of $E_1$ with eigenvalues $i,-i$. Choosing paired bases gives this normal form. Write $H_1=U,H_2=V,H_3=W$. We may arrange for a nonempty positive sector, since interchanging coordinates 1 and 2 reverses the sign and permutes the Hadamard outcomes.

For cyclic $(i,j,k)$ of $(1,2,3)$ put
$$
 Z_i=(R_{0i}+R_{jk})/2 .
$$
Use superscripts on blocks to indicate the two sign spaces of the **fixed** $E$ family, in target, source order. Equation (1) gives:

1. $R_{0i}^{++}=R_{jk}^{++}=X_i=\sum_{l=1}^3 H_l\otimes A_{il}$, with $\sum_i A_{ii}=0$ and $A_{il}=-A_{li}$ for $i\ne l$. The coefficients are Hermitian by skew-adjointness. In particular $\sum_i\{H_i,X_i\}=0$, suppressing identity factors.
2. $Z_i^{--}=0$. To see this, swap coordinates 1 and 2 on the negative sector in the calculation of item 1, then undo the swap. It reverses the signs of the complementary oriented pairs.
3. $Z_i^{+-}=-H_i T$ for a single rectangular operator $T$. If $T=0$ then every $R_{ij}^{+-}=0$.

Here are exact details to verify the finite step. For a single ordered pair of multiplicity labels of signs $(+,s)$ take the six upper blocks $d_{ij}$ in the complex basis $1,U,V,W$, put $d_{ji}=-d_{ij}$ and set diagonal entries to zero. No adjoint restriction within these rectangular entries is used. Form $L_{ij}=E_i^+ E_j^{+*}$ and $N_{ij}=E_i^s E_j^{s*}$ using the displayed two-dimensional matrices. Set $M=Ld+dN$. The rows of the system are the four coefficients of each
$$
 M_{aa},\qquad
 \sum_j h_a h_j(M_{ja}+M_{aj})+
 \sum_{j,l}h_j h_l(L_{aj}d_{la}+d_{aj}N_{la}).
$$
There are 80 scalar rows and 24 columns. [check.py](check.py) constructs these rows by integer quaternion multiplication, eliminates over the rationals and tests each kernel basis vector against the identities in items 1 and 3. Ranks are 19 for $s=+$ and 20 for $s=-$. For the latter, the four basis images under $d\mapsto d_{03}+d_{12}$ are nonzero on four different single coordinates. This proves the injectivity in item 3. These coefficient calculations are valid over $\mathbb C$ since the structure constants are integers and $1,U,V,W$ form a complex basis of $M_2(\mathbb C)$. Applying them entry by entry permits all multiplicities.

### Why opposite signs cannot mix

This step uses the projection structure. Let $J=-G_1G_2G_3$. Then
$$
 Z_i=-G_i(I+J)/2,\qquad \|Z_i\|\le1,\qquad
 Z_iZ_j=-\epsilon_{ijk} Z_k\quad(i\ne j),
$$
where $k$ is the remaining index and $\epsilon_{123}=1$. These identities follow from $G_i^2=-I$ and anticommutation. The upper-right block of the last identity, using $Z_j^{--}=0$, gives
$$
 X_i H_j T=-H_i H_j T\qquad(i\ne j).
$$
Fix $j$ and put $w=H_j T u$. For each $i\ne j$, $X_i w=-H_i w$. Also $H_i w$ is up to sign $H_k T u$ with $k\ne i$, so $X_i H_i w=w$. Hence $\{H_i,X_i\}w=2w$ for both $i\ne j$. The remaining anticommutator has norm at most 2, yet their sum vanishes. This forces $w=0$ and $T=0$. By item 3 and adjoints, all off-sector blocks vanish, for each $D$.

### Completeness contradiction on the positive sector

Now $X_i=R_{0i}^{++}$ are skew-adjoint unitaries satisfying $X_iX_j=-\epsilon_{ijk}X_k$ for $i\ne j$. The coefficients $A_{il}$ commute. In detail, $X_i^2=-I$ forces all commutators within row $i$ to vanish by the three independent $H_l$ coefficients. Any two off-diagonal variables share a row after using skew symmetry of their indices. A diagonal variable commutes with both off-diagonal variables in its row and with the third by the zero diagonal sum. Finally for cyclic $(i,j,k)$, the $H_k$ coefficient of $X_iX_j=-X_k$ gives
$$
 A_{ii} A_{jj}+ A_{ij}^2=-A_{kk}.
$$
Its right side and the square are Hermitian, hence $A_{ii}$ and $A_{jj}$ commute too.

Diagonalize the coefficients simultaneously **for this one $D$**. On each joint eigenvector the real matrix $O=(-A_{il})$ of eigenvalues has unit rows and the first row crossed with the second gives the third, by the multiplication law. Thus $O\in SO(3)$. Its trace is zero and its off-diagonal entries are skew. Its angle is $2\pi/3$, and the symmetric part $-I/2+3uu^t/2$ is diagonal, so the unit rotation axis $u$ is a signed coordinate vector.

For each $D$ let $P_{D,i}^\pm$ be the spectral projections on the multiplicity space for the two rotations about axis $i$ with angles $\pm2\pi/3$. These six projections sum to the identity for that $D$. Since $\sum_D R=0$, the operator matrices $O$ sum to zero over the four outcomes. The $i$th diagonal coordinate gives
$\sum_D(P_{D,i}^++P_{D,i}^-)=4I/3$.
The skew component in the complementary plane gives $\sum_D(P_{D,i}^+-P_{D,i}^-)=0$. Each individual projection is therefore bounded by $2I/3$ and must vanish. This contradicts completeness on a nonzero space. No common eigenbasis across the different $D$ was assumed. This proves Theorem 1.

## 2. Aligned Walsh triples, all binary group sizes at least four

Here the index set is $\mathbb F_2^k$. Take $A_a$ coordinate, $n B_{ij}=h_i h_j I$ and $n C_{ij}=k_i k_j F_{ij}$ with $F_{ij}=E_iE_j^*$, where $h,k$ independently run through the characters in the same row labeling. The $E_i$ are unitary and all off-diagonal $F_{ij}$ skew-adjoint. Row signs can be put into the $E_i$ after a common diagonal change of gauge, and column signs and order are immaterial. We do not assume an arbitrary row permutation preserves the alignment.

Take $R=nD-I$. As before, its diagonal is zero and its off-diagonal blocks are skew-adjoint, using the $A,B,D$ triples. The $A,C,D$ triples, by extraction of the $k_a k_j$ coefficient at anchor $a$, give $\{F_{aj},R_{ja}\}=0$ for $j\ne a$. In (1) the same vanishing holds with this new centering.

Define $\Phi_{ajl}=\{R_{jl},F_{la}\}$ for three distinct indices. In the second equation (1) multiply the $aa$ block by $n^2 h_a k_a h_j k_l$ and average over both characters. Put $v=a+j+l$, a fourth distinct index. The term $BRC$ gives $R_{jl}F_{la}$. In $BCR$ the $h$ average selects the first intermediate index $j$ and the $k$ average selects the second $v$, giving $F_{jv}R_{va}$. In $CBR$ the corresponding term is $F_{al}R_{va}$. Adding the adjoints therefore gives
$$
 \Phi_{ajl}+\Phi_{jav}+\Phi_{lva}=0 .
$$
On the four slots $(a,j,l,v)$ the two substitutions are $(12)(34)$ and $(13)(24)$. Their pullbacks are commuting involutions, so the sum of identity and both has eigenvalues in $\{-1,1,3\}$. Thus $\Phi=0$.

For each $j\ne l$, choose $a$ distinct from both. Using both orders of $j,l$, the matrix $R_{jl}$ anticommutes with $F_{ja}$ and $F_{al}$. It commutes with their product $F_{jl}$ and also anticommutes with $F_{jl}$ by the earlier triple equation. This invertible product forces $R_{jl}=0$. We get $D=I/n$, impossible for a projection. This proves Theorem 2.

## 3. An unrestricted rank obstruction

Fix an outcome in each setting. Choose an isometry $V_a$ onto the first range and put $V_j=\sqrt n P_j V_a$ for the chosen outcomes $j=b,c,d$. These are isometries onto the corresponding ranges and $V_a^*V_j=cI$ where here $c=1/\sqrt n$ is a scalar. Put $s=\sqrt{1-c^2}$. The three normalized overlaps $\sqrt n V_b^*V_c,\sqrt n V_c^*V_d,\sqrt n V_d^*V_b$ are unitaries by the pair relation, and their Hermitian parts equal $cI$ by the triples through $a$. Write them as $U=cI+i sX$, $V=cI+i sY$, $W=cI+i sZ$ with Hermitian involutions.

Compressing the six orderings to $V_a$ yields the sum of $UV,VW,WU$ and their adjoints multiplied by $c^4$. Therefore
$$
 \{X,Y\}+\{Y,Z\}+\{Z,X\}=0.
$$
The remaining triple gives $\operatorname{Re}(UVW)=cI$, where the real part denotes the Hermitian part. Expansion and the last equation yield
$$
 (XYZ-ZYX)/(2i)=\lambda I,\qquad \lambda=c/s=1/\sqrt{n-1}.
$$
Multiply by $X$ and take the trace. The left side has trace zero by cyclicity. Thus $\operatorname{tr}X=0$ and the rank is even.

Commuting the volume equation with $X$ gives $X\{Y,Z\}X=\{Y,Z\}$, and the commutator with $Z$ works for $\{X,Y\}$. Each anticommutator already commutes with its two generators, and the sum relation now gives centrality of all three. In each joint eigenspace the half-anticommutators give a real Gram matrix with diagonal 1 since any real linear combination of the generators squares to its quadratic form times identity. The off-diagonal entries sum to zero. This Gram matrix has full rank: the completely alternating product of the three matrices (signed sum divided by six) equals $(XYZ-ZYX)/2$ by the scalar pair relations, so linear dependence is impossible. Orthogonalize the three generators over the reals to obtain three pairwise anticommuting Hermitian involutions. Their product squares to $-I$, and the alternating product changes by the determinant of the basis change. Thus the Gram determinant equals $\lambda^2$. The third orthogonal generator is a scalar multiple of the first two multiplied together, since their product with the third is scalar. Pairing the positive and negative eigenspaces of the first by the second gives the claimed two-dimensional blocks. This argument is local to one string and places no global Hadamard hypothesis on the measurements.

