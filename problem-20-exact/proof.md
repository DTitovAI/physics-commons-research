# Sharp permanental-dominance gaps for five real planar vectors

Denis Titov (DTitovAI), independent researcher. Research assisted by OpenAI Codex. 5 December 2026.

## The theorem

Let $A$ be a real positive semidefinite Gram matrix of five vectors in a plane. If the diagonal is positive, normalize each vector to unit length and write
$G_H=\operatorname{per}(A)-\sum_{\pi\in H}\chi(\pi)\prod_j A_{j,\pi(j)}$ for the resulting matrix. The original inequality has the additional factor $\prod A_{jj}$ on the constant side. A zero diagonal entry gives a zero row and equality on both sides, for every constant.

The labels are elements of $\mathbb F_5$. The three group characters are respectively the trivial character on translations, the trivial character on the affine maps of slopes $\pm1$, and the character on all affine maps equal to $+1$ for slopes $\pm1$ and $-1$ for slopes $\pm2$. For each of these cases the sharp constant is the **smallest real root** of an irreducible sextic over $\mathbb Q$. The tuples below list coefficients in descending powers.

- $C_5$, minimum in $(6.548322786364281,6.548322786364282)$.

  $(192768325376,-2695909920880,25687406817111,-1083378877560404,17741839906735162,-111375593335811460,242780834078209575)$.

- $D_5^+$, minimum in $(5.572529457880564,5.572529457880565)$.

  $(20920000,-212763400,4039675377,-166949851112,2256633647576,-12141472933920,23094414723600)$.

- $F_{20,2}$, minimum in $(4.835665690980752,4.835665690980753)$.

  $(75790000,-519166150,40036555851,-1505657714112,18530443896192,-93997492346880,169995776716800)$.

For each case there is one equality configuration up to affine relabeling, individual sign changes and a common rotation. Modulo sign changes and rotations alone it has 20 distinct labeled images. Reflection preserves this orbit. A representative consists of the directions of
$$
(1,0),\quad (1,t),\quad (-s,1),\quad (s,1),\quad (1,-t).
$$
The respective $(t,s)$ are approximately $(0.716711679,0.349369984)$, $(0.706130186,0.368492288)$ and $(0.690665557,0.390473894)$. The algebraic calculation below specifies them exactly.

If the normalized gap is within $\epsilon\le 1/50000$ of its minimum, then after affine relabeling and choosing the common orientation of the first line, the Euclidean norm of the four deviations of the physical line angles is at most $\sqrt{\epsilon}$ radians.

## Subset formula and the remaining rational cases

Write $z_j=e^{2i\theta_j}$, where $\theta_j$ is the angle of the $j$th line. Put $e_1=\sum_j z_j$, $e_2=\sum_{i<j}z_i z_j$, and
$$
q=\sum_{j\bmod5} z_jz_{j+1}-\sum_{j\bmod5}z_jz_{j+2}.
$$
Expanding each cosine as two exponentials gives, for $z^S=\prod_{j\in S}z_j$,
$$
\prod_j A_{j,\pi(j)}=2^{-5}\sum_{S\subseteq\mathbb F_5} z^S\overline{z^{\pi S}}.
$$
Summing over all permutations gives $k!(5-k)!$ copies for each pair of subsets of equal cardinality $k$. Complementary sizes contribute equally. Thus
$$
P=\operatorname{per}(A)=15/2+(3/2)|e_1|^2+(3/4)|e_2|^2 .
$$
The translations have one orbit on singletons and two orbits on pairs, the edges and the diagonals. Their subgroup matrix function is $P/24+|q|^2/32$. Each subset or its complement has at most two elements and is fixed by a reflection. Pairing the two cosets of the translation group in the dihedral group therefore gives $d_{D_5^-}=0$ and $d_{D_5^+}=2d_{C_5}$. The affine group is transitive on subsets of each cardinality, so $d_{F_{20,0}}=P/6$. Adding the trivial and quadratic affine characters gives $2d_{D_5^+}$, hence $d_{F_{20,2}}=|q|^2/8$. In particular
$$
32G_{C_5}=230+46|e_1|^2+23|e_2|^2-|q|^2,\qquad
32G_{D_5^+}=220+44|e_1|^2+22|e_2|^2-2|q|^2,
$$
$$
32G_{F_{20,2}}=240+48|e_1|^2+24|e_2|^2-4|q|^2.
$$

The resulting sharp values for $D_5^-$ and $F_{20,0}$ are $15/2$ and $25/4$. In both cases equality requires $e_1=e_2=0$. Since $|z_j|=1$, $e_{5-k}=e_5\overline{e_k}$. The root polynomial becomes $w^5-e_5$, so the doubled directions form a regular pentagon. Conversely every such pentagon has $e_1=e_2=0$.

For the four-vector $A_4$ case of the benchmark the corresponding identity is $G=3/2+(9/8)|e_1|^2+(1/8)|e_2|^2$. The character has real part $1$ on the identity and double transpositions and $-1/2$ on three-cycles. Direct expansion on the 27 rational chart nodes below checks every coefficient of the identity. The root polynomial at equality is $w^4+e_4$, giving a regular square in doubled directions and sharp value $3/2$. These three rational values complete the six-case list alongside the sextics. Prior work already exhibited their sharp numerical levels. [Prior certified bounds](https://github.com/OpenRSI-Foundation/physics-commons/issues/147)

## Global exclusion and stability

Use the first line as angle zero. Each of the other four lines has a representative $(1,u)$ or $(-u,1)$ with $-1\le u\le1$. The sixteen charts cover the full four-torus, including chart boundaries. In each chart the discrepancy of the unnormalized vectors is a polynomial $N$ of degree at most two in each coordinate, because each vector occurs twice in every permutation product. The unit-vector gap is $N/D$, $D=\prod(1+u_i^2)>0$.

Let the reference chart use the second representation for labels 2 and 3. Let $c=(t_0,s_0,-s_0,-t_0)$, where the respective positive pairs, in units of $10^{-4}$, are $(7167,3494)$, $(7061,3685)$ and $(6907,3905)$. Write $R=c+[-1/32,1/32]^4$. The rational test point $c$ gives the upper bound used by the exhaustive check,
$$
U=10^{-6}\lceil 10^6G(c)\rceil+1/50000.
$$
In the three cases $U$ is $6.548343$, $5.57255$ and $4.835686$.

For each chart, interpolate $N-UD$ from the $3^4$ nodes with coordinates $-1,0,1$. The univariate Bernstein triple of a quadratic with these samples $a,b,c'$ is $(a,2b-(a+c')/2,c')$. Tensor products give its 81 control coefficients. A polynomial whose coefficients are all positive is positive throughout the closed box. Midpoint subdivision uses the two triples $(p,(p+r)/2,(p+2r+s)/4)$ and $((p+2r+s)/4,(r+s)/2,s)$ for controls $(p,r,s)$. The program clears positive denominators. It bisects successive coordinates cyclically.

Around the 20 exact affine images of $c$, take chart boxes of radius $1/128$. Checked rational interval division maps each such closed box strictly into $R$ under its inverse relabeling. For an ordered pair of vector representatives $v,w$, the ratio of their determinant and dot product, or the negative reciprocal, gives the new coordinate after reanchoring at $v$. The verifier checks that every denominator has fixed nonzero sign. It terminates each spatial branch either by strict positivity or by inclusion in one of the certified boxes. The respective numbers of leaves are 21,253, 22,645 and 25,699. The largest total bisection depth is 40. This step localizes the **whole sublevel** $G\le U$.

In doubled-angle coordinates $x_j=2\theta_j$, a chart has $x_j=2\arctan(u_j)$ plus a chart-dependent constant. Set $L_jN=(1+u_j^2)\partial_jN-2u_jN$. Then $\partial_{x_j}G=L_jN/(2D)$ and $\partial_{x_i}\partial_{x_j}G=L_iL_jN/(4D)$. These numerators are again quadratic in each variable. On $R$, coefficientwise exact Schur elimination proves positive definiteness of the 81 Bernstein control matrices of $16D(\nabla_x^2G-I/2)$, up to a common positive interpolation factor. Their convex combinations remain positive definite. The coordinate image of $R$ is a rectangle in $x$.

Compactness gives a global minimizer. Localization brings it into $R$, where strict convexity permits only one stationary point. Every affine relabeling preserves the gap because conjugation preserves the three group characters. Reversing the labels $j\mapsto-j$ and reflecting all line angles also preserves both $R$ and the gap. Its unique stationary point is consequently fixed by this involution, which gives $u=(t,s,-s,-t)$. Along the segment from the minimizer to any other point of $R$, Taylor's theorem gives $G-G_{\min}\ge\|x-x_*\|^2/4$. Since $x=2\theta$, this proves the stated stability for $G-G_{\min}\le1/50000$. [Integer subdivision and curvature check](verify.py) · [Independent Fourier checks](fourier_audit.py) · [Per-chart counts](verification.json)

## Algebraic identification

On the fixed set write $h=ts$. The denominator is $(1+t^2)^2(1+s^2)^2$. Its numerator $N$ has coefficients $(a,b,c,d,e,f,g)$ on the monomials $(1,t^4,s^4,h^4,h,h^2,h^3)$. These tuples are $(11,23,115,11,-4,16,4)$, $(10,22,110,10,-8,8,8)$ and $(10,24,120,10,-16,-4,16)$. Evaluation on the integer grid $\{-2,-1,0,1,2\}^2$ recovers the direct permutation numerator, which has degree at most four in each variable.

The stationary equations are $A=(1+t^2)N_t-4tN=0$ and $B=(1+s^2)N_s-4sN=0$. Eliminate $s$. In each case the resultant has an irreducible factor $f(t)$ of degree 24. The linear subresultant gives $s=h_1(t)$ in $\mathbb Q[t]/(f)$. Substitution verifies both original equations in that field and verifies that division by the denominator is allowed. Isolate the real root of $f$ within $10^{-3}$ of $t_0$ to width $10^{-85}$. Exact interval evaluation puts its lifted $(t,s,-s,-t)$ in $R$. Restricted stationarity gives unrestricted stationarity because the gradient of an invariant differentiable function at a fixed point belongs to the fixed subspace of the orthogonal involution in angle coordinates. This identifies the unique global representative.

The resultant for the value in the same number field is the fourth power of the irreducible sextic listed above, up to a nonzero constant. Exact real-root counting gives precisely one real root at or below the attainable rational value $G(c)$. Interval evaluation gives the listed rational decimal endpoints. Direct interval transport of the isolated pair gives exactly one point in each of the 20 disjoint labeled boxes. [Elimination and root isolation](algebra.py)

## One continuous family

Define $K_k=P-k|q|^2/8$ on $0<k\le1$. The three gaps are $(23/24)K_{6/23}$, $(11/12)K_{6/11}$ and $K_1$. For **every real $k$** in this range there is exactly one affine orbit of minimizing line configurations. Its unique representative in the common rectangle below is reflection-symmetric and depends real-analytically on $k$. On the symmetric set its numerator is
$$
(12-2k)(1+t^4s^4)+24t^4+120s^4+(24-28k)t^2s^2+16k(t^3s^3-ts).
$$

For the labeling $(0,1,3,2,4)$ of the powers of a primitive fifth root of unity, $P=15/2$ and $|q|^2=20$. Indeed the edge sum is $1+2(\zeta+\zeta^{-1})=\sqrt5$ for $\zeta=e^{2\pi i/5}$ and the diagonal sum is its negative. Since $P\ge15/2$ everywhere, every minimizer for $k>0$ must have $|q|^2\ge20$.

Use the common reference rectangle with first interval $(0.65,0.77)$, second $(0.28,0.44)$, and their negatives in reverse order for the third and fourth. Its Bernstein Hessian controls at both endpoints $k=0,1$ prove $\nabla_x^2K_k>I/4$ throughout the rectangle by affine dependence on $k$. For global localization partition $[0,1]$ into eight equal closed intervals. In each interval choose a fixed rational trial point $c$. The difference $D(K_k-K_k(c))$ is affine in $k$. If its Bernstein coefficients are positive at both parameter endpoints, the box contains no minimizer for any parameter in that interval. The second exclusion uses positivity of the control coefficients of $D(20-|q|^2)$. Every remaining terminal box maps strictly into the common reference rectangle by a single specified affine relabeling. The calculation has 154,674 leaves across eight intervals and sixteen charts and uses rational or integer arithmetic throughout. [Uniform verifier](family.py)

Strict convexity and compactness now give one representative in the reference rectangle. Its four nonreference lines occupy separate open quarter-circle arcs of projective angles with respect to the first. In particular the five lines are distinct. A nontranslation affine relabeling fixes an index. If that relabeling stabilizes the normalized configuration up to common rotation, that rotation fixes the indexed projective line, and hence fixes all projective lines individually. Distinctness forces the identity relabeling. A nonidentity translation stabilizing the configuration would make $z_j$ a nonconstant geometric progression of fifth roots up to rotation, which has $q=0$. Thus the orbit has 20 elements for every $k>0$. Reflection combined with label reversal fixes the representative as above.

For continuity, any sequence of representatives at parameters tending to $k$ has accumulation points in the closed rectangle. Each is a global minimum by continuity of the objective. The certified Hessian bound on the closure gives at most one stationary point there. The implicit function theorem for the nonsingular stationary equations now gives local real analyticity and the unique representatives agree on overlaps.

The results concern quantitative gaps on real Gram matrices of rank at most two. The full-rank and complex Hermitian versions have a different optimization domain.
