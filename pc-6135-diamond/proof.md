# Free-space crystallization to cubic diamond by radial pair forces

Denis Titov · PC-6135 · Partial result

## 1. Result and scope

Consider identical point particles in $\mathbb R^3$, with no imposed box, density, network, species, or angles. Put
$$
 {\cal E}_V(X)=\sum_{i<j} V(|x_i-x_j|),\qquad E_N=\inf_{\#X=N}{\cal E}_V(X).
$$
We give a sufficient family of smooth radial potentials selecting the two-site cubic diamond. The target is motivated by inverse design. The wells and barriers here are engineered, with very conservative widths and perturbation sizes. They are not a model fitted to elemental carbon. The general physical problem and the planar Lennard–Jones checker remain open here.

Let $t_1,\ldots,t_4$ be the sign choices of $(1,1,1)/\sqrt3$ with an even number of minus signs, starting with all plus. Write
$$
 L=(2/\sqrt3)\{z\in\mathbb Z^3:\ \textstyle\sum z_i\ \text{even}\},\qquad
 \Lambda=L\cup(L+t_1),\qquad B=\{x:|x|<1\}.
$$
Use $\widehat f(k)=\int e^{-ik\cdot x}f(x)\,dx$. Let
$$
 \eta(v)=\begin{cases}\exp(-1/v)&v>0,\\0&v\le0,\end{cases}
 \qquad \chi(k)=\frac{\eta(4-|k|^2)}{\eta(4-|k|^2)+\eta(|k|^2-1)} .
$$
For $s>3$, let $W(r)=(1+r^2)^{-s/2}$ and define $H$ by
$$
 \widehat H(k)=(1-\chi(k))\widehat W(k)+\chi(k)\widehat W(0).
$$
Use the notation
$$
 \|a\|_*=\sup_{r\ge0.99}(1+r)^{24} \sum_{\ell=0}^2 |a^{(\ell)}(r)|,\qquad B_s=\|H\|_*.
$$
The radial profile and the radial function are identified. $B_s$ is finite by §2. For $3<s\le6$ we give a purely numerical sufficient option below.

**Conditions.** Put $u=3r^2$, $h=10^{-6}$, $j\in\{3,8,11\}$, $(w_3,w_8,w_{11})=(1,w,0)$ with $0.210\le w\le0.216$. Allow opposed slopes
$$
 (\ell_3,\ell_8,\ell_{11})=(8\lambda,-\lambda,0),\qquad 0\le\lambda\le10.
$$
The windows are $|u-j|\le h$. On $r\ge0.99$ take any smooth $V_0$ with the following properties.

- Inside each window $V_0\ge-w_j+\ell_j(u-j)+(u-j)^2$, with equality for $|u-j|\le h/2$.
- Outside the windows up through $u=63/4$ require $V_0\ge10^6$.
- For $u>63/4$ require $V_0\ge0$, with $V_0=0$ for $u\ge15.99$.

Take $V\in C^\infty(0,\infty)$ with $V(r)\ge10^4 r^{-4}$ for $0<r\le0.99$, eventually nonpositive, and for $r\ge0.99$ require
$$
 V=V_0+U-c W,\qquad c\ge0,\qquad
 \|U\|_*+c\big(1+B_s+(s-3)^{-1}\big)\le 10^{-140}.             \tag{1}
$$
The first two shells can carry nonzero, oppositely directed radial forces even before adding the independent small perturbations. For example at $U=c=0$ and $\lambda=1$ neither attractive shell is sampled at its own minimum. The spacing is relaxed. In particular, $c=0$ is allowed. An attractive inverse-sixth asymptote is obtained with $s=6$ and $c>0$.

**Theorem.** Under (1) and the stated conditions the energy is stable and every $E_N$ is attained. The function
$$
 e(a)=\tfrac12\sum_{z\in\Lambda\setminus\{0\}}V(a|z|)
$$
has a unique minimum $b$ in $[1-10^{-10},1+10^{-10}]$, in the interior. Set $e_*=e(b)$, $\rho=3\sqrt3/(8b^3)$ and $R_N=(N/(\rho|B|))^{1/3}$. Then $E_N/N\to e_*$. For any sequence of minimizers as $N\to\infty$, one can choose particles $x_N$ and a subsequence on which
$$
 \sum_{x\in X_N}\delta_{x-x_N}\ \longrightarrow\ 
 \sum_{z\in\Lambda}\delta_{bQz},\qquad Q\in O(3),                 \tag{2}
$$
against all continuous compactly supported tests. The full period group is $bQL$. For every fixed observation radius and tolerance, all but $o(N)$ choices of root have a local match up to that tolerance to some orthogonal image, in the sense of §7. The same local conclusions hold for $0.99$-separated sets of energy $Ne_*+o(N)$.

There is also a size and shape result. Write $\mathcal P_J(A)=\int_A\int_{A^c}J(x-y)\,dy\,dx$. For $c=0$ or $s>4$, $E_N-Ne_*=\Theta(N^{2/3})$. For $c>0$,
$$
 E_N-Ne_*\ \sim\ \frac{c\rho^2}{2}
 \begin{cases}
 R_N^{6-s}\mathcal P_{|\cdot|^{-s}}(B),&3<s<4,\\
 4\pi^2 R_N^2\log R_N,&s=4 .
 \end{cases}                                                    \tag{3}
$$
For $c>0$ and $3<s<4$, up to translations the empirical probability measures at scale $R_N$ converge weakly to the uniform probability on $B$. This last statement concerns the macroscopic shape. We make no assertion of a single crystal orientation throughout a finite sample.

The proof uses three ingredients. A local inequality singles out a tetrahedral star using pair distances only. A second-shell rule fixes the registration of adjacent stars and converts opposite shell forces to a squared centroid plus a boundary error. Finally averaging transported steps over all tetrahedral labelings removes every linear error except one scalar stress, which vanishes at the relaxed length. Sections 3–4 include a small finite certificate in [check.py](check.py) using only integer arithmetic. Section 9 gives additional numerical details and explicit examples.

## 2. Separation, splitting, and stress normalization

A set of minimum distance $a$ has at most $(1+2r/a)^3$ particles in any closed ball of radius $r$, by volume. If $a<0.99$, either endpoint of a closest pair has interaction sum strictly positive. Indeed the pair contributes at least $10^4 a^{-4}$. For distances from $0.99$ to $2.31$ the negative part is at most 2 per particle, costing at most $2(1+4.62/a)^3$. Further out the negative part costs at most $10^5 a^{-3}(\|U\|_*+c(1+(s-3)^{-1}))$ by summing on $[2^k,2^{k+1})$, $k\ge1$, using $(1-2^{3-s})^{-1}\le1+2/(s-3)$. The remaining core terms are nonnegative. Removing an endpoint lowers energy. The same packing bound at separation $0.99$ gives a linear lower bound, hence stability by induction. The infimum is unchanged on restricting to this separation since any removed particles can be replaced far apart with nonpositive interactions. In a separated minimizing sequence at fixed $N$, pass to a subsequence on which each difference vector converges or diverges in norm. Bounded differences give disjoint limiting clusters. The cross energies tend to zero, and one can translate the finitely many limiting clusters far enough apart to make all cross terms nonpositive. This attains the infimum. Strict improvement for a close pair excludes it in any minimizer.

$H$ is Schwartz. Indeed $\widehat W$ is smooth off zero with rapid decay there at infinity, including all derivatives. For any monomial $x^\alpha$, apply sufficiently many Laplacians to $x^\alpha W$ to obtain an integrable function, then divide its transform by the corresponding power of $-|k|^2$ away from zero. Near zero $\widehat H$ is constant. Put $J=H-W$, $P=V_0+U-cH$ on $r\ge0.99$. Then $\widehat J=\chi(\widehat W(0)-\widehat W)\ge0$ since $W\ge0$. For a separated configuration and $\mu=\sum_i\delta_{x_i}$,
$$
 {\cal E}_V(X)={\cal E}_P(X)-\tfrac c2 N J(0)
       +\frac{c}{2(2\pi)^3}\int\widehat J(k)|\widehat\mu(k)|^2\,dk.       \tag{4}
$$

The vectors $t_i-t_1$, $2\le i\le4$, are a basis of $L$ by their determinant. Its covolume is $16/(3\sqrt3)$. The two sites are equivalent by $x\mapsto t_1-x$. The first shells of $\Lambda$ have $3|z|^2=3,8,11,16$ with multiplicities $4,12,12,6$. This follows by listing the integer triples $\sqrt3 z$ of squared norm at most 16 with coordinates all even and sum divisible by 4, or all odd and sum congruent to 3 modulo 4. For $a$ in the theorem interval every nonzero reciprocal vector of $aL$ has norm greater than 2, since it has a pairing of magnitude at least $2\pi$ with a basis vector of length less than 2. The periodization of $J$ on $aL$ is identically zero. Its series converges locally uniformly by the decay $O((1+r)^{-s})$ and every Fourier coefficient vanishes, including the mean. This applies also at the offset $at_1$. Thus, using $e_F$ for the lattice sum of a profile $F$,
$$
 e(a)=e_P(a)-c J(0)/2.
$$
Only $a$ near 1 is used in this identity.

On that interval $\sum_j m_j j\ell_j=0$, so $e_{V_0}$ is a constant plus $\frac12\sum_{j=3,8,11} m_j j^2(a^2-1)^2$ with $m_j=4,12,12$ respectively. Its second derivative exceeds 1. By packing, the first two derivatives of $e_{U-cH}$ are bounded by $10^6\,10^{-140}$ (sum on unit annuli of $|z|$ with the factors $|z|,|z|^2$). This proves strict convexity and gives $|b-1|\le10^{-125}$.

For $j=3,8,11$ choose smooth cutoffs $\psi_j(u)$ between 0 and 1, one for $|u-j|\le0.01$ and zero for $|u-j|\ge0.25$, with first two derivatives bounded by $10^6$. For example smooth a trapezoid with two ramps of width $0.1$ by two box averages of width $0.02$ and a smooth probability supported within $0.005$, starting with a plateau of half-width $0.1$. Set
$$
 T_b=\sum_j\psi_j(u)\left(\ell_j j(b^2-1)+[j(b^2-1)]^2+2j(b^2-1)(u-jb^2)\right),
 \quad P=C+A,\quad C=V_0-T_b,\quad A=U-cH+T_b .
$$
Then $\|A\|_*\le10^{-90}$ by the derivative bounds and $r<2$ on the supports. In window $j$ one has $C\ge-w_j+\ell_j(u-jb^2)+(u-jb^2)^2$, with equality near the ideal lengths. Outside the windows $C\ge0$, and $C\ge5\cdot10^5$ through $u=63/4$ there. Consequently
$$
 e_C(b)=-2-6w,\qquad e_C'(b)=0,\qquad e_A'(b)=0.                   \tag{5}
$$
The last identity is essential even for arbitrarily small fixed perturbations.

## 3. A local exclusion inequality

For the rest of the proof use $0.99$-separated configurations. A pair is **forbidden** if $u\le63/4$ and it lies outside all windows. A center is **bad** if it lies within $2.4$ of either endpoint of any forbidden pair. At a center $x$ write $n,m$ for the numbers of other sites in windows 3 and 8, called first and second neighbors. No pair of neighbors in these two lists of a nonbad center is forbidden. A first neighbor will also be called a contact.

**Local claim.** At a nonbad center one has
$$
 n+w m\le 4+12w .
$$
Equality requires four contacts, all six mutual distances in window 8, and twelve second neighbors. In all other cases $n+w m\le4+12w-0.05$.

We first handle $n\le2$. In the directions of the $m$ second neighbors on the unit sphere, any two distinct points have cosine within $10^{-6}$ of $13/16$, within $10^{-6}$ of $1/2$, or at most $5/16+10^{-6}$. This follows by substituting the windows in the cosine rule, including the possibility of distance beyond the cutoff. Call the first type close. Each direction has at most two close partners. Indeed, for two partners of one direction, let $a,b'$ be the respective cosines with it, and $v$ their mutual cosine. The cosine of their projected angle in its tangent plane is
$$
 (v-ab')/\sqrt{(1-a^2)(1-b'^2)}.
$$
The third type of $v$ would give less than $-1$. In the first two types the angle lies strictly between $63^\circ$ and $119^\circ$. Three such projected rays are impossible. If contained in a semicircle, the extreme ones are over $126^\circ$ apart. Otherwise all three successive gaps are less than $119^\circ$.

Put a cap of angular radius $\theta=\arccos(0.86603)$ about each direction. Each has area $>0.841$, and only close pairs overlap since $\cos(2\theta)>0.500001$. Each overlap has area $<0.254$. In detail, with center separation $d$, set
$$
 \alpha=\arccos(\tan(d/2)/\tan\theta),\qquad
 \beta=\arccos((\cos d-\cos^2\theta)/\sin^2\theta).
$$
The two sectors minus the two spherical triangles of angles $\alpha,\alpha,\beta$ give $2\pi-4\alpha\cos\theta-2\beta$. Throughout the close interval $\alpha>0.9798$ and $\beta>1.3180$ radians. See [crosscheck.py](crosscheck.py) for rational bounds on these elementary estimates. There are at most $m$ overlapping pairs. Hence $m(0.841-0.254)\le4\pi$, giving $m\le21$.

### Three or more contacts

Use vectors $v=\sqrt3(y-x)$ and bilinear product $[v,w]=2v\cdot w$. Three contacts have a Gram matrix $M'$ within $3h$ entrywise of a matrix $M$ with diagonal 6 and off-diagonal entries from $E=\{3,-2,-5\}$. Indeed their mutual squared distances in these coordinates are at most $4(3+h)<63/4$. By permuting the three labels one need consider only the ten multisets of three entries. All ten determinants are nonzero integers, with positive ones between 12 and 138. These checks are included in **basis** in [check.py](check.py). The determinant changes by less than $0.1$ by expansion, so a negative determinant is impossible. The first two leading principal minors of $M$ are positive. Its least eigenvalue is at least $12/81$ by the trace 18 and the product bound for the other two. Since $\|M'-M\|_{\rm op}\le9h$, both inverses have operator norm below 7. In particular any such triple is a basis.

For an additional first or second neighbor take its column $p'$ of three products with the basis, and round to $p$ as follows.

- For a first neighbor each coordinate lies within $3h$ of an entry of $E$. Use that entry.
- For a second neighbor use the entries $8,3,0$ for distances to the basis in windows $3,8,11$ respectively. For larger distances project the coordinate to $[-10,11-63/4]$. Cauchy–Schwarz gives a true lower bound above $-10$. Again each change is at most $3h$.

Let $Q(p,q)=p^TM^{-1}q$. For any two such columns, including equal ones, replacing $p'^T(M')^{-1}q'$ by $Q(p,q)$ costs less than $1/512$, even including an additional $3h$ for the shell errors in the comparison value. Indeed $\|(M')^{-1}p'\|\le\sqrt{7(16+2h)}<11$ and $\|M^{-1}p\|<12$ by the inverse identity. The total error is bounded by
$$
 12\cdot11\cdot9h+6h(12+11)+3h < 1/512.
$$
For first neighbors only, $Q(p,p)=6$ and $Q(p,q)\in E$ for distinct neighbors, exactly, since their rational denominators divide $\det M\le138$. In particular their rounded columns are different. The function **first_extensions** lists every possible set of additional first neighbors. Including the initial triple, $n\le6$. When $n=6$ the checked products always contain a triple of type $(3,-2,-5)$, so we can relabel at the outset to use that type. Products with the initial triple in this check are just the rounded coordinates. For $n=4$ with initial type $(-2,-2,-2)$ the fourth column must also consist of three $-2$'s. This tetrahedral case is handled in §4.

Here are the remaining finite checks, together with a specification permitting reimplementation.

| $n$ | lists tested after the reductions | upper bound on $m$ |
|---:|---:|---:|
|3|6|16|
|4, nontetrahedral|13|11|
|5|9|7|
|6|1|2|

1. Cover second columns by the products of the three singletons and one interval above. Bisect a widest coordinate until widths are at most $1/2$. During subdivision require that $Q(p,p)$ can equal 16 and that products with each extra first column can be one of $11-j$ or at most $11-63/4$, always allowing error $\tau=1/512$. These are necessary conditions only.
2. For boxes $p=x\pm u$, $q=y\pm v$ (componentwise radii), enclose $Q$ by center $Q(x,y)$ and radius
$$
 |M^{-1}x|\cdot v + \big(|M^{-1}y|+|M^{-1}|v\big)\cdot u ,
$$
where absolute values are entrywise. All final boxes satisfy $4u^T|M^{-1}|u<5$ by a checked inequality. Hence two distinct second neighbors cannot occupy the same box. Their difference would have squared product norm below 5 in $Q$, whereas the actual squared product norm is at least $6-2h$ by the nonforbidden condition and the replacement costs at most $4\tau$.
3. Join two boxes if their product interval enlarged by $\tau$ can contain $16-j$ or reach down to $16-63/4$. First intersect the enlarged interval with both bounds from $Q(p\pm q,p\pm q)=32\pm2[v_p,v_q]$ up to $4\tau$, where $v_p,v_q$ are the physical vectors in the scaled coordinates. This is just polarization with the two norm errors and twice the product error. The implementation scales coordinates by 2048, uses the adjugate and rounds divisions outwards.
4. A realizable list gives a clique. To exclude size $k$, greedily remove at most $k-1$ independent sets. If vertices remain, every $k$-clique uses one of them. Branch over its first such vertex and recurse with $k-1$ on its neighbors, omitting previously tried vertices. The nonempty $k=1$ case fails the exclusion. The assertions in **main** verify the table with $k$ one above each stated bound. Run with assertions enabled.

The table, $m\le21$ for $n\le2$, and §4 for the tetrahedron prove the local claim. Indeed the losses for $n\le2$, $3$, nontetrahedral $4$, $5$, $6$ are at least $2-9w,1-4w,w,5w-1,10w-2$, respectively. The smallest is at least $0.05$ on the whole interval.

## 4. Registration and local energy

Suppose the four contacts form the tetrahedral case. Take any ordering of the outgoing physical steps $X=(x_1,\ldots,x_4)$ relative to this center. Write $T=(t_1,\ldots,t_4)$, $M=\frac34 XT^T$, and let $Q$ be its orthogonal polar factor. Here and below let $\varepsilon\le2h$ bound all the local window errors $|u-jb^2|$ in use. The global choice $2h$ always works and we also use smaller local choices. Since $TT^T=4I/3$, $T\mathbf1=0$, the entrywise bound
$$
 |(X^TX-b^2 T^TT)_{ij}|\le\varepsilon/2
$$
gives $\|M^TM-b^2I\|_{\rm op}\le1.5\varepsilon$. Write $X=MT+\bar x\mathbf1^T$ with $\bar x$ the column mean. Each entry of $X^T\bar x$ has magnitude at most $\varepsilon/2$, and $XX^T\ge4MM^T/3$ as quadratic forms. Thus $|\bar x|\le\varepsilon$ and
$$
 |x_i-bQt_i|\le5\varepsilon.                                    \tag{6}
$$
The polar frame is exactly equivariant under relabeling by all 24 orthogonal symmetries of the tetrahedron.

For a second neighbor $y$ relative to the center set $q_i=6y\cdot Qt_i/b$. Then
$$
 \sum q_i=0,\qquad \sum q_i^2=48|y|^2/b^2=128+O(17\varepsilon)
$$
with absolute error at most $17\varepsilon$. By (6) and the cosine rule each coordinate is within $100\varepsilon$ of 8, 3 or 0, or is less than $-4.749$. Indeed use $3|y|^2+3|x_i|^2-3|y-x_i|^2$ divided by $b^2$, using the strict cutoff in the last case. With no 8 the positive sum is at most $3(3+100\varepsilon)$, so the square sum is below 109. An 8 and another positive entry of type 3 or 8 would cost at least
$$
 (8-100\varepsilon)^2+(3-100\varepsilon)^2+(11-200\varepsilon)^2/2>128.1 .
$$
Two entries below $-4.749$ are then impossible, and exactly one is necessary. Thus $q$ is within $300\varepsilon$ entrywise of a permutation of $(8,-8,0,0)$. Inverting by $y=bQTq/8$ shows that every second neighbor is within $300\varepsilon$ of a unique $bQ(t_i-t_j)$, $i\ne j$. Separation gives $m\le12$, as needed.

Call a nonbad center with equality in §3 **regular**. At a regular center every ordered pair $i\ne j$ occurs. Suppose the contact at step $x_i$ is itself regular. Its three other contacts are second neighbors of the initial center by the tetrahedron at $x_i$. All have type 8 in coordinate $i$ since they are contacts of $x_i$. They must therefore use the three different $j\ne i$. Label the reverse step $i$ and these three outgoing steps $j$ respectively. The outgoing vectors are within $305\varepsilon$ of $-bQt_j$ (including the reverse). By (6) at the new site and $TT^T=4I/3$, its new frame $Q'$ satisfies
$$
 \|Q'+Q\|_{\rm op}\le2000\varepsilon.                            \tag{7}
$$
The matching is reversible and equivariant. Indeed it is the unique matching of the two outgoing stars by opposite vectors to within $0.01$, by the separation of the four steps at either site. This enforces the cubic registration. A constraint on just the tetrahedral bond angles would not justify (7).

Let $D$ count nonregular sites, $F$ count forbidden pairs, and
$$
 S=\sum_{\text{unordered pairs in windows }j}(u-jb^2)^2 .
$$
At most $420F$ sites are bad, by packing in the two radius-$2.4$ balls of each pair. Even there $n+m<100$ by packing. Let $Z_j$ denote the sum of the signed deviations $\delta_{xy}=3|x-y|^2-jb^2$ over unordered pairs of window $j$. Counting rewards half at each endpoint gives a loss of at least $0.025$ per nonbad irregular site relative to the ideal reward. The penalty $5\cdot10^5 F$ more than covers the possible excess and this loss at bad sites. Consequently
$$
 {\cal E}_C-N e_C(b)\ge0.025D+S+\lambda(8 Z_3-Z_8).
$$

**Opposed shell forces.** Let $G$ sum first deviations over all steps out of regular sites and let $H_2$ sum second deviations over the six unordered pairs of contacts at each regular site. The centroid identity at each such site gives
$$
 4G-H_2=3\sum_{x\ {\rm regular}}\left|\sum_{i=1}^4 x_i\right|^2
$$
with $x_i$ relative to $x$, since $4\cdot4\cdot3=6\cdot8$. At any site there are at most 30 contacts by packing. Hence $|G-2Z_3|\le60hD$. To compare $2H_2$ to $2 Z_8$, count oriented two-step paths through a regular midpoint, excluding immediate returns. For a regular start, (7) and the preceding assignment by ordered labels show that different paths represent distinct second neighbors. There are exactly three paths per regular contact of that start. Each irregular contact can thus cost only three omissions. There are at most $30D$ such incidences over regular starts. From each irregular start count both lists in full, with at most 90 paths and 100 second neighbors. Since $|\delta_{xy}|\le2h$, this gives $|H_2-Z_8|\le280hD$. It follows that
$$
 8 Z_3-Z_8\ge 3\sum_{x\ {\rm regular}}\left|\sum_i x_i\right|^2-520hD .
$$
For the allowed nonnegative $\lambda$ the loss is at most $0.0052D$. We obtain
$$
 {\cal E}_C(X)-N e_C(b)\ge0.01 D+S.                              \tag{8}
$$
Also $D\ge c_0 N^{2/3}$ with an absolute $c_0>0$. The union $\Omega=\bigcup_i(x_i+2B)$ has volume at least $N|0.49B|$. At every regular center and in every direction a contact has projection above $0.32$ by (6) and the inradius $1/3$ of the ideal tetrahedron. Thus every point on that center's radius-2 sphere lies strictly in another ball, since $4(0.32)>|x_i|^2$ for a contact step in the notation of (6). The area of the boundary of the union is at most $16\pi D$. Apply the ordinary three-dimensional isoperimetric inequality.

## 5. Local charts without an assumed graph

For $R=1,2,4,\ldots$ let $U_{x,R}$ be the sum defining $S$ restricted to pairs with both ends within $60R$ of $x$. Call $x$ usable at $R$ if every site in that ball is regular and $U_{x,R}\le10^{-24}R^{-4}$. By packing and counting the number $M_R$ of other starts (those not usable),
$$
 \sum_x U_{x,R}\le10^7 R^3 S,\qquad M_R\le10^{32} R^7(D+S).        \tag{9}
$$

Every $z\in\Lambda$ of norm at most $6R$ has a path from zero of at most $35R$ alternating steps $d_j=(-1)^j t_{i_j}$, starting at $j=0$. To see this, subtract $t_1$ when necessary, express the resulting vector $v$ in the basis $t_i-t_1$, and use two steps per signed basis vector, then the final $t_1$ if needed. Each coefficient has magnitude at most $3|v|/4$ by inversion of the three-coordinate system. Fix one such word for each $z$, independently of the sample and starting frame.

From any usable $x$ with any labeled frame $Q_0$, follow each word in the sample using the label transport of §4. For the outgoing frame at step $j$ set $P_j=(-1)^j Q_j$. Denote the actual step by $p_j$ and the displacement to the endpoint by $\Delta_z$. All steps and neighborhoods needed for (6)–(7) stay well inside the test ball, even for a word of $36R$ steps. With $U=U_{x,R}$,
$$
 |p_j-bP_jd_j|\le5\sqrt U,\quad
 \|P_{j+1}-P_j\|\le2000\sqrt U,\quad
 |\Delta_z-bP_0z|\le10^7R^2\sqrt U\le10^{-5}.                      \tag{10}
$$
The last estimate sums the telescoped frame differences. It applies also to any alternative such short word. Equal template endpoints give the same physical site by separation, and distinct endpoints give distinct sites by the minimum distance in the template.

All actual sites within $2R+2$ of $x$ are represented. The covering radius of $L$ is at most $2/\sqrt3$. In integer coordinates round to the nearest integers. If parity is wrong change a coordinate with largest absolute residual $m'\le1/2$ in the cheaper direction. The resulting squared distance is at most $1+3(m')^2-2m'\le1$. Thus for any site in the indicated ball choose a closest $bQ_0L$ point relative to $x$. Its coordinate has norm at most $(2R+2)/b+2/\sqrt3<6R$. Its actual representative lies within $1.16$ of the site in question. Unless identical, the two must be contacts by regularity and the distance restrictions. Extending the chosen word by one step gives an ideal endpoint within $10^{-5}$ after applying $bQ_0$ of the physical displacement in question. Its coordinate therefore still has norm below $6R$, and it agrees with the fixed representative by separation. The same argument applies to a point of space, up to the conclusion that it lies inside a radius-2 ball whenever it is within $2R+2$ of a usable center. In particular this whole region is in $\Omega$.

## 6. The linear term for two alternating sublattices

We prove
$$
 |{\cal E}_A(X)-N e_A(b)|\le10^{75}\|A\|_*(D+S).                  \tag{11}
$$
Split $A=\sum_R A_R$ by multiplying by $\zeta(r/R)-\zeta(2r/R)$, omitting the subtracted term for $R=1$. Here $\zeta$ is smooth, between zero and one, one through 1, zero from 2, with first two derivatives bounded by $10^6$. Each piece is supported through $2R$, starting at $R/2$ for $R>1$. Its radial extension has value, gradient and Hessian bounded by
$$
 H_R=10^{18}\|A\|_*R^{-24}
$$
for $r\ge0.99$ by the product rule. Lattice sums and their first derivatives can be added termwise by absolute convergence.

Fix $R$ and sum the rooted differences with weight $1/2$. Discarding unusable starts costs at most $10^5 H_R R^3 M_R$ by packing. At usable starts, average over the 24 orderings of the initial star. By §5 the rooted difference for each labeling is a sum over $0<|z|\le6R$. Taylor expand about $bz$ in the initial frame. The segment stays in $r\ge0.99$ by (10). With $m$ the word length for this $z$ put
$$
 a_j=P_j^T p_j-bd_j,\qquad K_j=\tfrac12(P_j^TP_{j+1}-P_{j+1}^TP_j).
$$
Then
$$
 P_0^T\Delta_z-bz=\sum_{j<m} a_j+
 b\sum_{j<m}K_j\sum_{j<l<m}d_l+{\cal R},\qquad
 |{\cal R}|\le10^{13}R^3 U .                                      \tag{12}
$$
Indeed write $p_l=P_l(bd_l+a_l)$, telescope $P_0^TP_l-I$ as a sum of $P_0^TP_j(P_j^TP_{j+1}-I)$, and replace the leading factors by $I$. Their errors are bounded by $2000j\sqrt U$. For an orthogonal $G$ the symmetric part of $G-I$ equals $-(G-I)^T(G-I)/2$, so replacing the other factors by $K_j$ costs at most $2\cdot10^6 U$ each. Replacing $P_0^TP_l a_l$ by $a_l$ costs at most $10^4 l U$. With $m\le35R$ these give (12). Thus, apart from the displayed linear terms dotted with $\nabla A_R(bz)$, the per-word error including Taylor remainder is at most $10^{15} H_R R^4 U$.

Here is the reindexing for the linear terms. A labeled state is a regular site with an ordering of its four outgoing steps. At a fixed word position $j$, the image of all usable labeled starts under the prefix of length $j$ consists of distinct labeled states. Indeed one can undo the steps in reverse order, with each reverse step carrying exactly the same label and the inverse matching. This property uses the transport, not a global choice of sublattice. Enlarge the image to **all** regular labeled states, at a cost of at most $24M_R$ additional states for this position. In the enlarged sum take $K_j=0$ for an outgoing step to an irregular neighbor. The summand now depends only on the current state, the position, and the fixed word. Each added vector $a_j+bK_j\sum_{l>j}d_l$ has norm at most $100R$.

For a regular site $y$ write
$$
 \sigma_y=\tfrac14\sum_{i=1}^4 \big((Q_y t_i)\cdot x_i-b\big)
$$
in any ordering of its outgoing steps $x_i$. This scalar is independent of the ordering. At that site the average over all 24 orderings satisfies
$$
 \operatorname{avg} a_j=\sigma_y d_j,\qquad \operatorname{avg}K_j=0. \tag{13}
$$
To verify this, fix the physical step receiving label $i_j$. The six relabelings fixing this label transform the vector by the inverse orthogonal action and the matrix by conjugation, by (6)–(7) and equivariance. The invariant vectors are precisely along $t_{i_j}$. Projecting onto $d_j$ and averaging the four physical choices gives $\sigma_y$. A skew matrix invariant under the $120^\circ$ rotation about $t_{i_j}$ generates rotation about that axis. Conjugation by the reflection interchanging two other labels negates this generator. Consequently no skew part survives. The sign $(-1)^j$ is already included in both $P_j$ and $d_j$. Merely averaging over proper rotations would not give this last argument.

Since $\sum_jd_j=z$, the remaining linear sum, with its factor $1/2$, is exactly $e_{A_R}'(b)\sum_{y\ {\rm regular}}\sigma_y$. The number of words per start is less than $10^4R^3$ by packing in the template. Including discarded starts, the reindexing error and the Taylor error, we obtain
$$
 \left|{\cal E}_{A_R}-N e_{A_R}(b)-e_{A_R}'(b)\sum_y\sigma_y\right|
 \le 10^{40}\|A\|_*\left(R^{-19} M_R+R^{-17}\sum_x U_{x,R}\right).
$$
Use (9), sum over dyadic $R$ and apply (5). This proves (11). In particular the perturbation leaves no error proportional to $N$ in the comparison. Combining (4), (8), (11) yields
$$
 {\cal E}_V(X)-Ne_*\ge \frac{D+S}{200}
  +\frac{c}{2(2\pi)^3}\int\widehat J(k)|\widehat\mu(k)|^2\,dk.       \tag{14}
$$

## 7. Upper bound and microscopic limit

Take the $N$ sites of $b\Lambda$ closest to zero, breaking ties arbitrarily. Their Voronoi cells in the infinite crystal have bounded diameter and volume $1/\rho$ by coverage, periodicity and site interchange. Their union differs from $R_NB$ by volume $O(R_N^2)$, by sandwiching the union between balls with radii the last selected distance plus and minus a cell diameter.

The energy minus $Ne_*$ on this set is minus half the sum of interactions from selected sites to omitted sites. For each displacement $v$ at most $C_1 R_N^2(1+|v|)$ selected sites cross out, by a boundary annulus for $|v|\le R_N$ and the count $N$ otherwise. The displacements lie in three translates of $bL$. Thus $V_0+U$ contributes $O(R_N^2)$. Replacing each crossing $W$ by its average over the two cells costs at most $C_2(1+|v|)^{-s-1}$ per crossing, again summable with the indicated weight since $s>3$. Multiplying the cell integral by $\rho^2$ and changing the union to the ball (cost at most twice $\|W\|_1$ times the symmetric difference volume before this factor) gives
$$
 E_N-Ne_*\le (c\rho^2/2)\,\mathcal P_W(R_N B)+O(R_N^2).             \tag{15}
$$

For $G=W$ or $G=W_K=\min(W,W(K))$ with fixed $K>1$, use the crossing volume of a radius-$R$ ball under translation by $r$. This is $\pi R^2 r-\pi r^3/12$ for $0\le r\le2R$ and the full volume afterwards, by spherical caps. Integrate against $4\pi r^2 G(r)\,dr$. For $s>4$ one gets $O(R^2)$. For $s=4$ one gets $4\pi^2 R^2\log R+O_K(R^2)$. For $3<s<4$, scaling by $R$ and dominated convergence give $\mathcal P_G(R B)\sim R^{6-s}\mathcal P_{|\cdot|^{-s}}(B)$. The dominating radial integrand is a constant times $r^{2-s}\min(1,r)$.

This proves the bulk limit by (14) and, using §4, the two-sided surface order for $c=0$ or $s>4$. It gives $D+S=o(N)$ on minimizers. This estimate holds also on the separated sets in the theorem by (14) alone. For fixed $R$, all but $o(N)$ roots are usable by (9), and all but $o(N)$ have $U_{x,R}$ below any fixed positive threshold. Hence (10) and coverage give a simultaneous one-to-one match to any prescribed tolerance, including all particles and all template sites within any prescribed fixed ball, allowing their matches just outside its boundary. Choose roots by a diagonal argument on growing radii and decreasing tolerances. Use one ordering at each such root and pass to a subsequence of its frames converging to $Q$. This proves (2) without rotating the samples. A period must take zero to another site. The second coset cannot supply one since $2t_1\notin\Lambda$. Every element of $L$ works. This gives the full period assertion.

## 8. A sharp correction and a macroscopic ball

Take $c>0$, $3<s\le4$. Choose a nonnegative radial Schwartz function $\phi$ of integral one with transform supported in $|k|\le1$, e.g. the normalized square of the inverse transform of a nonzero real radial smooth bump supported in $|k|<1/2$. Set $f=\phi*\mu$. For the union $\Omega$ of §4 we claim
$$
 \|f-\rho 1_\Omega\|_2^2\le C_3(D+S),\qquad
 \int_{\Omega^c} f\le C_3(D+S).                                   \tag{16}
$$
Here constants can depend on the interaction and $\phi$. The sum of $\phi$ on any rigid image of $b\Lambda$ is identically $\rho$ by the two-coset periodization in §2. Split $\phi$ by the dyadic cutoffs of §6. Each piece $\phi_R$ has supremum and first derivative bounded by $C_m R^{-m}$ for arbitrarily large fixed $m$. On $\Omega$ assign each point to a nearest particle $x$ with a fixed tie rule. Compare its actual sum to the sum on $x+bQ_x\Lambda$ using the same frame at every scale, arbitrary for irregular $x$. At usable starts all contributing positions on either side have representatives with $|z|\le6R$ by §5. By (10) the difference for this piece is bounded by $C_m R^{5-m}\sqrt{U_{x,R}}$. At any other start it is bounded by $C_m R^{3-m}$ by packing. The assigned regions have volume at most $|2B|$. Squaring, integrating, using (9), then summing the $L^2$ norms gives the first estimate inside $\Omega$ (take $m=20$). Outside, no usable particle contributes at scale $R$ by coverage of its radius-$2R$ neighborhood by $\Omega$. Integrating absolute values thus costs at most $C_m R^{3-m}M_R$ at that scale. This proves the second estimate and also the first outside by the uniform bound on $f$ from packing. Since $|\Omega|\le N|2B|$, integration and Cauchy–Schwarz give $|\Omega|\sim N/\rho$ on minimizers.

For even nonnegative $G\in L^1$ put
$$
 {\cal Q}_G(g)=\tfrac12\iint G(x-y)|g(x)-g(y)|^2\,dx\,dy .
$$
Its Fourier multiplier is $\widehat G(0)-\widehat G(k)$. Since $|\widehat\phi|^2\le\chi$, the Fourier term in (14) is at least $c\mathcal Q_W(f)/2$. At any $0<\delta<1$,
$$
 \mathcal Q_W(f)\ge (1-\delta)\rho^2\mathcal P_{W_K}(\Omega)
          -2\delta^{-1}\|W_K\|_1 C_3(D+S).
$$
Indeed reduce the kernel pointwise, apply the elementary square inequality and use $\mathcal Q_G(g)\le2\|G\|_1\|g\|_2^2$. Since $\|W_K\|_1\to0$, fix $K$ large enough that on minimizers
$$
 E_N-Ne_*\ge (D+S)/400+
    (c\rho^2/2)(1-\delta)\mathcal P_{W_K}(\Omega).                    \tag{17}
$$
The [Riesz rearrangement inequality, Burchard, Theorem 4.1](https://www.math.utoronto.ca/almut/rearrange.pdf) bounds this perimeter below by that of the equal-volume ball, since the kernel is radially nonincreasing and the volume term fixed. Its radius is $R_N(1+o(1))$. The ball estimates in §7 apply with this fixed $K$. Compare with (15) and let $\delta\downarrow0$ to obtain (3).

### Why the shape follows for $3<s<4$

Put $A_N=\Omega/R_N$ and let $B_N$ be the centered equal-volume ball. Define
$$
 L_N(t)=\iint_{B_N^2}1_{\{|x-y|<t\}}\,dx\,dy
          -\iint_{A_N^2}1_{\{|x-y|<t\}}\,dx\,dy\ge0
$$
by Riesz. The integral of $L_N$ against the negative derivative of $g_N(t)=R_N^s W_K(R_N t)$ equals
$$
 \big(\mathcal P_{W_K}(\Omega)-\mathcal P_{W_K}(R_N B_N)\big)/R_N^{6-s}
$$
by integration in layers. For fixed $\delta$ and corresponding fixed $K$ from (17) its limsup is at most $\delta\,\mathcal P_{|\cdot|^{-s}}(B)/(1-\delta)$ by (3). On every fixed $[a,M]\subset(0,\infty)$ the weight converges uniformly to $s t^{-s-1}$ irrespective of the value of fixed $K$. Thus $\int_a^M 2t L_N(t)\,dt\to0$ on letting $\delta\downarrow0$. The contribution from zero to $a$ is uniformly $O(a^2)$, so this holds from zero as well. Layer integration now shows for each fixed $M>2$, with $\nu_N=1_{A_N}\,dx/|A_N|$,
$$
 \iint\min(M^2,|x-y|^2)\,d\nu_N(x)d\nu_N(y)
 \longrightarrow \iint |x-y|^2\,d\nu_B(x)d\nu_B(y)=6/5 ,           \tag{18}
$$
where $\nu_B$ is uniform probability on the unit ball.

For two independent draws the limsup probability of distance at least $M$ is at most $6/(5M^2)$. Choose a radius-4 ball containing over half the mass for each large $N$ by averaging this estimate at $M=4$. Translate its center to zero. The mass beyond $4+M$ is bounded by twice the probability for distance at least $M$, giving tightness. Every weak limit has density at most $1/|B|$ because $|A_N|\to|B|$. By (18) and monotone convergence, its pair second moment is $6/5$. This gives finite second moment by fixing an integrable slice, and variance $3/5$ about the mean. At this density cap only the uniform unit ball about the mean achieves this variance. Any missing mass inside the ball is replaced outside, strictly increasing the integral of squared distance. This proves convergence up to translations, for example by choosing translations within $1/N$ of the least bounded Lipschitz distance to $\nu_B$. Otherwise the tight subsequence argument would contradict a positive lower bound on that distance.

Finally (16) and Cauchy–Schwarz give $\|f-\rho1_\Omega\|_1=o(N)$. Smoothing by $\phi$ changes any unit Lipschitz probability average on the scaled coordinates by at most $R_N^{-1}\int |x|\phi(x)\,dx$. Hence the same conclusion holds for the empirical probabilities.

## 9. Examples and numerical size of (1)

For a smooth example, take the plateau $10^6$ with a smooth convex interpolation to the three indicated quadratics in the outer halves of the windows, then turn the plateau smoothly to zero between $63/4$ and $15.99$ in $u$. Below $0.99$ turn it smoothly into $10^6 r^{-4}$ on $[0.90,0.97]$ and keep that core below $0.90$. This has ample slack for subtracting $cW$. In particular $U=0$ works. For $3<s\le6$ one may take
$$
 0<c\le10^{-300}(s-3),\qquad \|U\|_*\le10^{-141}
$$
subject to the core and eventual sign. The small numbers exhibit a range only. They are not estimates of an optimal threshold.

There are also real analytic examples of the form
$$
 V(r)= r^{-32}p(1/r)-c(1+r^2)^{-s/2}
$$
with $p$ a finite polynomial. For the preceding plateau construction approximate $V_0(1/z)/z^{32}$ on $[0,z_0]$, $z_0=1/0.99$, in $C^2$ by a polynomial (approximate the second derivative uniformly and integrate twice). The quotient is zero near zero. After multiplying by $z^{32}$, the change is arbitrarily small in $\|\cdot\|_*$ since $d/dr=-z^2 d/dz$. The strict core inequality holds with slack on $[z_0,z_0+\epsilon]$ for some $\epsilon>0$ by continuity. Add $(z/(z_0+\epsilon/2))^m$ to the polynomial. For large $m$ it changes the $C^2$ approximation on $[0,z_0]$ by arbitrarily little, is positive on the intervening interval and dominates the polynomial and the required core bound on $[z_0+\epsilon,\infty)$, by factoring out the original degree there. Thus (1) holds for suitable finite $m$, even in a small open coefficient neighborhood at that degree for fixed $3<s\le6$ and sufficiently small fixed $c>0$. The negative asymptote ensures the eventual sign.

Here is a verification of $B_s\le10^{145}/(s-3)$ for $3<s\le6$. Write normalized derivatives for derivatives divided by their order factorial. For orders $j\le24$, those of $\eta$ are bounded by $72^j$. At $v>0$ use the complex circle of radius $v/2$, on which $\operatorname{Re}(1/z)\ge2/(3v)$, and maximize $(2/v)^j e^{-2/(3v)}$. At zero all derivatives vanish. As a function of $|k|^2$ the denominator of $\chi$ exceeds $1/2$ since one argument is at least $3/2$. The normalized derivatives of the quotient have bounds $1000^j$. For the induction from the product identity the factor for $j\ge1$ is at most $2(72/1000)^j+4\sum_{l\ge1}(72/1000)^l<1$. In the transition region substitute $2k_1 z+z^2$ into this finite Taylor polynomial. At $|z|=10^{-4}$ its absolute majorant is below 2. Hence normalized derivatives in $k_1$ are at most $2\cdot10^{4j}$.

Let $p=s/2$ and $r=|k|$. Gaussian integration gives
$$
 \widehat W(k)=\frac{\pi^{3/2}}{\Gamma(p)}
 \int_0^\infty e^{-t-r^2/(4t)}t^{p-5/2}\,dt,\qquad
 \widehat W(0)\le 26/(s-3)
$$
by splitting the spatial integral at 1 for the bound. For $r\ge1$ change $k_1$ by a complex number of magnitude at most $1/4$. The real part of the new squared radius is at least $7r^2/16$. Since $t/2+7r^2/(64t)\ge r/3$, the modulus of the transform there is bounded by $3\widehat W(0)e^{-r/3}$ by scaling the remaining gamma integral. Cauchy's estimate for normalized derivatives of order $j\le24$ of $(ik_1)^l\widehat W$, $0\le l\le2$, gives $3\cdot4^j(1+r)^2\widehat W(0)e^{-r/3}$. For the constant transform use the same bound without the exponential. The product rule, including the constant region $r<1$, thus bounds the absolute derivatives of orders 0 and 24 of $(ik_1)^l\widehat H$ by
$$
 \frac{10^5\,24!\,10^{96}}{s-3}(1+r)^2
 (1_{\{r\le2\}}+e^{-r/3}).
$$
The integral of the last two factors in three dimensions is below $10^6$ by expansion. Invert at $(x,0,0)$, $x\ge0.99$, integrating by parts 24 times for $x^{24}H^{(l)}(x)$. Use $(1+x)^{24}\le2^{24}(1+x^{24})$ and sum over the three derivatives. This implies the announced bound.

## 10. Scope and antecedents

- [Blanc and Lewin](https://arxiv.org/abs/1504.01153) give the general mathematical context. Diamond as a target of isotropic pair interactions is well established. [Rechtsman, Stillinger and Torquato](https://arxiv.org/abs/0709.3807) use lattice sums, phonons, defects and molecular dynamics for diamond and wurtzite. [Marcotte, Stillinger and Torquato](https://arxiv.org/abs/1212.3657) optimize monotone interactions over pressure ranges. We do not prove crystallization for their particular potentials. The distinction here is a lower bound for arbitrary free configurations and a conclusion for every sequence of exact minimizers of a different explicit family.
- Physics Commons [#510](https://github.com/OpenRSI-Foundation/physics-commons/issues/510) and [#931](https://github.com/OpenRSI-Foundation/physics-commons/issues/931) treat FCC and BCC targets. [#6981](https://github.com/OpenRSI-Foundation/physics-commons/issues/6981) treats a planar triangular target. Earlier work [#9436](https://github.com/OpenRSI-Foundation/physics-commons/issues/9436) concerns planar rectangles. The alternating four-contact network here has two sites per primitive cell. Neither tetrahedral contacts alone nor high coordination enforces it. Sections 3–6 address the competing local stars, the registration and the linear terms of this particular network.
- The frequency splitting and capping strategy builds on the planar triangular analysis in [#11841](https://github.com/OpenRSI-Foundation/physics-commons/issues/11841). The comparison with occupied volume here uses overlapping balls and coverage by one of the two sublattices. [Kubin and Ponsiglione](https://arxiv.org/abs/2004.06820) already link Riesz attraction and round macroscopic shapes for hard spheres. We claim no novelty for that connection. Here microscopic order at a non-close-packed density must be established for a smooth pair force. The truncated-moment argument also gives the macroscopic limit in the stated fractional range.
- No claim of priority, experimental realization, convergence of a particular assembly dynamics, or classification of general pair potentials is made. The purpose of the examples is to give explicit sufficient conditions in an inverse-design regime.
