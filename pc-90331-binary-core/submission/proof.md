# A symplectic reduction and a uniform binary range for five-party replica bounds

Denis Titov · Independent researcher · [PC-90331](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90331)

## 1. Result

Take a pure binary Pauli stabilizer AME on five groups of $k$ qubits, $d=2^k$. Write $L\subset\bigoplus_{i=0}^4 V_i$ for its Lagrangian label space, $P_i$ for the local projections, $\omega_i$ for the local symplectic forms, $A_i=P_i^*\omega_i P_i$ and $X_{ab}=\ker P_a\cap\ker P_b$ inside $L$. Define
$$
 s=\max_{a,b,i\ {\rm distinct}}\operatorname{rank}(A_i|_{X_{ab}\times X_{ab}}).
$$
For $n=2^h\ge2$ set $N=n^4$, $\delta=[n\equiv2\bmod3]$, $D=2n^2-\delta$.

**Theorem.** The bound $|Z_n|\le d^{-(2N-D)}$ holds simultaneously at every such index if either $s=0$ or $k\le56s$. In particular it holds for **all $k\le112$**, with no restriction on the incidence defect $r$ of [Zhang and Cui, #3354][Z]. It also holds at every $n\ge8$ satisfying
$$
 (n^2-4n+2+2\delta)k\le n(n-1)(n-2)^2s.                 \tag{1}
$$
Consequently each fixed binary stabilizer AME satisfies the bound at all sufficiently large dyadic indices. All assertions survive arbitrary unitaries on individual parties and products of covered states by cancellation and multiplicativity.

This is partial for the public question. In particular the theorem does not decide arbitrary complex perfect tensors. For $k>112$, small positive $s$ and failure of (1), the previous coverage in [Z] still applies. We give no counterexample.

**Inputs.** We use [Z, §§2–6] for the overlap, alternating pencil budget and generic restriction, and [Z, §8] for the zero-defect inequality. Our core argument extends the endpoint construction of [Z]. The additive-array input is [#3283, Theorem 1][T]. For $n=2,4$ the unrestricted result is already proved by [Zhang and Cui, original note §§4–5][O]. The new estimates below can thus use $n\ge8$.

Every pair projection of $L$ is onto and every triple projection injective by the AME property, so $\dim X_{ab}=k$. Indeed a missing pair direction would give a nonzero label in $L^\perp=L$ supported there. Write $b(C)$ for the dimension of the intersection of the sitewise power of a linear code $C$ with its translate by the five shifts of PC-90331. Put $K=b(L)$. Stabilizer projector orthogonality gives $|Z_n|^2\le2^{-5kN+K}$ as in [Z, §2]. Our target is
$$
 K\le kN+2kD.                                           \tag{2}
$$
For any letterwise subspace filtration, the intersection dimension is at most the sum on the associated code pieces: map both copies to the quotient and bound the image by the quotient intersection, with kernel the intersection on the subcode. No splitting of the state is required.

## 2. Removing a common subcode when $s=0$

Every $P_iX_{ab}$ with $i\notin\{a,b\}$ is now Lagrangian in $V_i$. Complementary pairs among the other four give the same plane, since their labels overlap only at $i$ and the planes are orthogonal. Thus there are three planes at each site, counted with repetitions. Write $C_i$ for their intersection.

Fix five distinct indices $f,a,b,c,d$. For $x\in X_{fa}$,
$$
 x\in X_{fb}+X_{fc}
 \ \Longleftrightarrow\ P_c x\in P_c X_{fb}
 \ \Longleftrightarrow\ \omega_c(P_c x,P_c X_{fb})=0 .
$$
The last condition is equivalent to the same one at $d$: the labels overlap only at $c,d$ and $L$ is isotropic. Therefore membership in $X_{fb}+X_{fc}$ is equivalent to membership in $X_{fb}+X_{fd}$. Interchanging $b,c$ shows equivalence with membership in $X_{fc}+X_{fd}$ as well. In particular at $c$ these tests say that $P_c x$ lies in all three planes there. The same holds at $b,d$. Thus membership of any one surviving symbol in its $C_i$ implies it for all three.

Put $C=\bigoplus_i C_i$ and $Y_{fa}=X_{fa}\cap C$. Its projection at each surviving site is exactly $C_i$, since $X_{fa}$ projects bijectively onto the corresponding Lagrangian. The dimensions $\dim C_i$ are therefore all equal, say $r$. This is precisely the parameter in [Z]: the sum of any three $X_{fa},X_{fb},X_{fc}$ has dimension $3k-r$ by the equivalences just proved.

For fixed $f$, any two $Y_{fa},Y_{fb}$ span the same $2r$-space $H_f$ containing all four. Indeed for $x\in Y_{fa}$ decompose $x=y_b+y_c$ with $y_b\in X_{fb}$ and $y_c\in X_{fc}$. At $c$, $y_b$ has symbol in $C_c$, hence $y_b\in Y_{fb}$, and similarly for $y_c$. Since $H_f\cap H_a=Y_{fa}$ by the two zero positions, $H_0+H_1$ has dimension $3r$ and contains all $H_i$ by the two-generator description. Triple injectivity now implies
$$
 H=L\cap C=H_0+H_1,
$$
with every three-symbol projection onto the respective $C_i$ bijective.

Set $L_0=L\cap C^\perp$. The image of $L$ in $V/C^\perp=C^*$ is $H^\circ$ (annihilator in $C^*$), since its annihilator in $C$ is $C\cap L^\perp=H$. Thus this outer quotient has dimension $2r$ and all pair projections bijective. The middle code $M=L_0/H$ in $\bigoplus C_i^\perp/C_i$ is Lagrangian of dimension $5(k-r)$. It has AME projections. To see it, a word of $L_0$ vanishing modulo $C$ on a triple can be canceled there by $H$, and must then vanish everywhere after cancellation. This gives triple injectivity, and pair surjectivity follows by symplectic duality.

All $X_{fa}$ lie in $L_0$ since their local planes are isotropic and contain $C_i$. Their images have dimension $k-r$, so they are exactly the two-zero spaces of $M$. The span of any three with fixed $f$ loses at most $2r$ dimensions under passage to $M$, since $H\cap\ker P_f=H_f$. Its dimension is thus at least $3k-r-2r=3(k-r)$. The parameter of [Z] for $M$ is zero.

By ordinary duality of the translated pair of copies, $b(H)=rN+b(H^\circ)$: take the annihilator of their sum in the ambient space of dimension $5rN$. As in [Z, §8], the pair-bijective additive code $H^\circ$ obeys $b(H^\circ)\le rD$ by [T]. Apply the zero-defect case of [Z] to the middle code. Zero-sized terms may simply be omitted. The filtration gives
$$
 K\le b(H)+b(M)+b(H^\circ)
 \le rN+2rD+(k-r)N+2(k-r)D,
$$
as claimed. This includes every intermediate $k/2<r<k$ with $s=0$.

## 3. An estimate for the common kernel

Work over the algebraic closure of $\mathbb F_2$, with
$R_j=\mathbb F[u_1,\ldots,u_j]/(u_i^n:1\le i\le j)$.
Use the first pencil of [Z, §5],
$\sum_{i=1}^3 u_i A_i+tA_4$ on $L\otimes R_3$. Any permutation of the parties is allowed by changing the reference shift as in [Z]. Let $S=\ker P_4$, $X_i=X_{4i}$ for $0\le i\le3$. The common nullity $c$ is the dimension of the space
$$
 x\in S\otimes R_3,\quad y\in X_0\otimes R_3,\qquad u_i x-y\in X_i\otimes R_3\quad(1\le i\le3).   \tag{3}
$$
Indeed the constant equation requires the tuple of scaled symbols, with zeros at positions 0 and 4, to lie in $L^\perp=L$, defining $y$ uniquely.

Project the $3k$-space $S$ to dimension $2k$ along a $k$-plane disjoint from all six pair sums $X_i+X_j$. Such a plane exists over the infinite field: each individual transversality determinant is a nonzero polynomial in the entries of a frame, and their product remains nonzero. The projected $X_i$ are pairwise complementary. Choose coordinates in which $X_0,X_1$ project to the horizontal and vertical axes, $X_2$ to $(q,q)$ and $X_3$ to $(Tq,q)$ with $T,I+T$ invertible. Writing the projected unknowns as $(p,q),(w,0)$ yields
$$
 w=u_1p=u_2(p+q)=u_3(p+Tq).
$$
The kernel of this projection on solutions has dimension exactly $k$. There $y=0$, each $u_i x=0$ by transversality, and $x$ is the top monomial times a vector in the chosen plane. We claim
$$
 c\le (3n^2/2+1)k .                                    \tag{4}
$$

Here are details for the projected count, a two-axis version of [T, §3]. Set $v=u_1$, $z_i=u_{i+1}$ for $i=1,2$. With $X=q,\ Y=p$ the two relations become
$$
 z_i X=T_i(v+z_i)Y
$$
where $T_1=I$, $T_2=T^{-1}$.
Pair polynomials by the coefficient of the top monomial in a product. This nondegenerate pairing makes multiplication self-adjoint. At each degree $j$ evaluate the unknowns against monomials $z^\alpha v^{j-|\alpha|}$, writing the vectors $X_\alpha,Y_\alpha$ as zero for exponents outside $[0,n-1]$. Multiplying the relations by test monomials of degree $j-1$ gives
$$
 X_{\alpha+e_i}=T_i(Y_\alpha+Y_{\alpha+e_i}).
$$
Thus all $X$ are determined apart from the pure $v$ term for $j<n$. Comparing at mixed indices gives
$$
 (T_i+T_l)Y_{\alpha+e_i+e_l}
 =T_l Y_{\alpha+e_i}+T_i Y_{\alpha+e_l}\qquad (i\ne l).
$$
Only the axes need be counted. For $j<n$ this gives at most $(2j+2)k$ dimensions, including both pure $v$ terms.

For $j=n+b$, $b\ge0$, fix one axis $i$ and the other $l$. For $0\le a\le b$ form $F_a(w)=\sum_{p=0}^{n-1}Y_{p e_i+a e_l}w^p$. The top coefficient vanishes by testing the first relation at $z_i^{n-1}z_l^av^{b-a}$, and the constant coefficient by truncation. For $a<b$ the mixed relation gives
$$
 F_a=(I+(1+w)T_l^{-1}T_i)F_{a+1}.
$$
Indeed compare at powers $p=1,\dots,n$ with base index $(p-1)e_i+a e_l$; zero monomials also give valid identities. The multiplier has invertible leading and constant matrices. Thus $F_b$ has degree at most $n-2-b$ and inherits divisibility by $w^{b+1}$ from $F_0$. It determines $F_0$ and costs at most $(n-2-2b)_+k$ dimensions. Summing both axes and lower degrees gives
$$
 \left(n(n+1)+2\sum_{b\ge0}(n-2-2b)_+\right)k=3n^2 k/2
$$
since $n$ is even. This proves (4).

## 4. Using a nonzero local form twice in the degree budget

Permute so that $s$ is attained on $X_3$ at site 1. Put $G_i=A_i|_{S\times S}$. Let $g$ denote the generic nullity of the first pencil and $g',c'$ the generic and common nullities of the pencil
$$
 u_1G_1+u_2G_2+tG_3\quad\text{on }S\otimes R_2 .
$$
The two applications of [Z, (4), §§5–6] give
$$
 K\le(n-2)g+2kn^3+2c,\qquad
 g\le(n-2)g'+2kn^2+2c'.                                 \tag{5}
$$
Specifically, in characteristic two the regular shifts become $1+u_i$ by Frobenius, so their constant contribution vanishes. For generic nonzero $t$ the first kernel is identified with the kernel of $\sum_{i=1}^3u_iG_i$ over $R_3$ via $x'=x-y/t$ and $u_i\mapsto u_i/(1-u_i/t)$ as proved in [Z, §5]. The second leading form has radical $X_3$ because $P_3:S\to V_3$ is onto. The bound $c'\le kn$ needs no relabeling: a common vector takes values in $X_3$ and both $G_1,G_2$ are injective there as maps to $S^*$. The two-variable coefficient recursion determines each total-degree diagonal from one entry and kills all diagonals below degree $n-1$ by their boundary, as in [Z, §6].

**Gain.** Split $S=X_3\oplus U$ with $G_3|_U$ nonsingular. Over the generic parameter field with $R_2$ coefficients the $U$ block is invertible, because its constant term is $tG_3|_U$ and the variables are nilpotent. Its Schur complement on $X_3$ has degree-one part
$$
 u_1 G_1|_{X_3\times X_3}+u_2 G_2|_{X_3\times X_3}
$$
and all remaining terms have degree at least two. Its rank over the parameter field is at least the rank of the degree-one part: scale both variables by a common nonzero scalar and divide the map by that scalar. The rank is constant off zero by ring conjugation, and specialization at zero cannot increase it. Now scale $u_2$ alone to zero in the linear part. The resulting rank is $s\,n(n-1)$ by multiplication by $u_1$. Hence
$$
 g'\le kn^2-s\,n(n-1).
$$
This step uses the two-slot restriction, in contrast to injectivity of the one-slot maps in the preceding bound on $c'$.

Inserting this and (4) into (5) gives
$$
 K-kN\le(5n^2-4n+2)k-s\,n(n-1)(n-2)^2 .
$$
Comparison with (2) proves (1). At $n=8$ its two numerical coefficients are 36 and 2016. At $n\ge16$, $n(n-1)(n-2)^2\ge n^4/8$ alone is too crude at 16, but $(n-1)\ge 3n/4$ and $(n-2)\ge 3n/4$ give at least $27n^4/64>56n^2$. The left coefficient is at most $n^2$. Nonzero alternating rank is at least two. This proves the stated uniform range and the eventual result.

## References

[Z] Xinglang Zhang and Zhiqing Cui, [Dyadic five-party replica bounds from stabilizer matrix pencils][Z], [#3354](https://github.com/OpenRSI-Foundation/physics-commons/issues/3354). In particular the alternating pencil budget, change of variables and endpoint filtration originate there.

[T] Denis Titov, [Dyadic five-party contractions with matrix slopes and a sheet bound for arbitrary perfect tensors][T], [#3283](https://github.com/OpenRSI-Foundation/physics-commons/issues/3283).

[O] Xinglang Zhang and Zhiqing Cui, [Five-party perfect tensors at dyadic replica indices][O], [#3053](https://github.com/OpenRSI-Foundation/physics-commons/issues/3053). The four-level sharp family is theirs.

[Z]: https://github.com/DelicateNorman/pc-90331-pencil/blob/c45f4ce3839f5da1786f7e73f9fecadf3881c0ee/submission/proof.md
[T]: https://github.com/DTitovAI/physics-commons-research/blob/9fd219bc593a99cb9c1d23a650a22aeea78cf78f/pc-90331-dyadic-sheets/proof.md
[O]: https://github.com/DelicateNorman/dyadic-perfect-tensors/blob/f39ce2b9912f7ddd835384e3baa3f63ffddd88cb/proof.md
