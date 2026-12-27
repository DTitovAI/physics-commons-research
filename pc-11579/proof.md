# Removing the logarithmic loss for the twisted Hecke triangle zeta function

Denis Titov · PC-11579

## 1. Results

Use the normalization in the question. Fix $w>2$, a finite-dimensional unitary twist $\varrho$ and the limit-set dimension $\delta$ of $\Gamma_w$. For every real $\sigma_0$,
$$
 \sup_{\sigma\ge\sigma_0}\log |Z(\sigma+it,\varrho)|
       =O_{w,\varrho,\sigma_0}(|t|^\delta),\qquad |t|\to\infty.       \tag{1}
$$
Moreover, **for every $\sigma_0>\delta/2$** there exists $\eta>0$ such that the right hand side can be replaced by $O(|t|^{\delta-\eta})$. Thus the logarithmic factor in the question can be dropped on every requested half-plane. There is a power improvement on a range extending strictly to the left of $1/2$. We give upper bounds. Determining the least possible power at each cutoff, including a matching lower bound, remains open.

We use [Naud, Pohl and Soares (NPS), formula (3), Propositions 2.1 and 2.2](https://arxiv.org/abs/1810.04489). Their Theorem 1.1 gives a bound with arbitrary positive power loss. See also their discussion at the end of §2.2 concerning polynomial losses, and [Soares on Mayer-type transfer operators, Theorem 1.1](https://arxiv.org/abs/2005.11808). The logarithmic benchmark improved by (1) is the one specified in the Physics Commons question.

For comparison [Qingyun Qian and Huai-Ming Yu, PC-11578, §§1–5](https://github.com/QingyunQian/OpenProblemHunter/blob/479efedcd68b9f4b35a1011a1f03acf663f79a66/problems/PC-011578-hecke-stopped-branches/README.md) uses stopped branches to count resonances for covers. We adapt their equal-depth separation, square-sum estimate and common low-rank approximation for the cusp tail. [Qingyun Qian and Huai-Ming Yu, PC-9139, §§4–5](https://github.com/QingyunQian/OpenProblemHunter/blob/479efedcd68b9f4b35a1011a1f03acf663f79a66/problems/PC-009139-cusped-fractal-window/README.md) treats a general cusped setting with a power loss. The main estimate below uses a summable, branch-dependent rank and local area distortion. The stronger assertion uses the complete operator power, a product cutoff for the exceptional terms and propagation from a zero count to the original holomorphic function. No order comparison of a factor with a product of determinants is required.

## 2. Scales, operators and elementary estimates

Fix a large $T$, put $h=1/T$, and take $\bigl||\Im s|-T\bigr|\le C_0$ with real part in an arbitrary fixed compact interval. All constants may depend on that interval, $w,\varrho,C_0$. The convergent Euler product gives bounded logarithm on $\Re s\ge2$ and it will suffice to treat bounded intervals. Write
$$
 I=[-1,1],\quad K=\Lambda(\Gamma_w)\cap(-1,1),\quad
 \Omega_h=K+D(0,h),\quad {\cal H}_h=A^2(\Omega_h;V)
$$
using ordinary area. The standard facts here are $1/2<\delta<1$, $0\in K$, and the following two inputs from NPS:
$$
 |\Omega_r|\ll r^{2-\delta},\qquad
 Z(s,\varrho)=\det(I-L_s),\quad
 L_s=\sum_{n\ne0} L_{n,s},\quad
 L_{n,s}f(z)=(\phi_n'(z))^s U_n f(\phi_n(z)),                  \tag{2}
$$
where the determinant identity holds initially for $\Re s>1/2$, $r>0$ is small,
$\phi_n(z)=-1/(nw+z)$ and $U_n=\varrho(T_w)^{-n}\varrho(S)^{-1}$. The logarithms of derivatives are real on $I$. The point $0$ is the image under $S$ of the parabolic fixed point. Each branch sends $K$ into $K$ by invariance and maps $I$ strictly inside itself. The area bound implies a covering by $O(1+r^{-\delta})$ disks of radius $r$ centered in $K$, by packing at half radius.

Use operator words in written order, with their argument maps composed in reverse order. Let $d_u=\max_I\phi_u'$ for a word $u$, and set $d_\varnothing=1$. All generators contract a fixed convex complex neighborhood of $I$ into itself with Lipschitz constant $q<1$. Indeed $w-1>1$. The derivative of each lifted log derivative is uniformly bounded there. Summing the chain rule with factors $q^j$ shows that all word log derivatives have uniformly bounded derivative. Consequently on $I$ the derivative lies between $c d_u$ and $d_u$, and on $\Omega_h$ its lifted argument is $O(h)$. Word weights are bounded in norm by $C d_u^{\Re s}$ independently of word length, by unitarity. A nonempty word sends $\Omega_h$ into $\Omega_{qh}$.

For compact operators on Hilbert space write $s_j(B)$ for singular values in decreasing order starting at one, $\|\cdot\|_1,\|\cdot\|_2$ for trace and Hilbert–Schmidt norms and $\|\cdot\|$ for operator norm. Put
$$
 {\cal D}(B)=\sum_j\log(1+s_j(B)).
$$
We use standard Hilbert-space facts, the singular-value minimax principle, the trace ideal product inequality and the Fredholm determinant bound $\log|\det(I-B)|\le {\cal D}(B)$. In particular
$$
 {\cal D}\left(\sum_j B_j\right)\le\sum_j {\cal D}(B_j/b_j)
   \quad (b_j>0,\ \textstyle\sum b_j\le1)                       \tag{3}
$$
for finite sums. For threshold $v>0$ truncate each $B_j$ to the singular values $>b_jv$. The remaining sum has norm at most $v$. This bounds the count above $v$ by the sum of the individual counts. Integrate against $dv/(1+v)$ to prove (3). If $s_{1+kR}(B)\le A 2^{-k}$ for integers $k\ge0$, then
$$
 {\cal D}(B)\ll R(1+\log(1+A))^2,\qquad
 \sum_{j>kR}s_j(B)\le 2RA\,2^{-k}.                            \tag{4}
$$
These follow by blocks of length $R$, splitting the first sum at $\lceil\log_2(1+A)\rceil$.

## 3. A scale estimate before the cusp tail

For a single digit $1\le |n|\le \sqrt T$ we claim
$$
 s_{1+k R_n}(L_{n,s})\le C |n|^{2-2\Re s}2^{-k},\qquad
 R_n\ll 1+T^\delta |n|^{-2\delta}.                             \tag{5}
$$
Take $r=c_0 h$ with $4c_0<1-q$. Place a maximal $r$-separated set in the image $\phi_n(\Omega_h)$. Disks of radius $r$ cover it, and doubled disks have bounded overlap and lie in $\Omega_h$. Since the branch is $O(|n|^{-2})$-Lipschitz, the cover of $K$ at radius $h |n|^2$, enlarged for $\Omega_h$, maps to disks of radius $O(h)$. Packing bounds the number of centers by the right side for $R_n$, with room for the factor $\dim V$.

Impose vanishing of the first $k$ Taylor coefficients of $f$ at these centers, costing at most $kR_n$ linear conditions. On each radius-$r$ disk its $L^2$ norm is then at most $2^{-k}$ times its norm on the doubled disk by monomial orthogonality. Summing squares using bounded overlap gives the same estimate up to a constant on the image. The change of variables back to $\Omega_h$ costs at most $C|n|^2$ in norm, since the inverse complex derivative has this bound. This proves (5) without a power of $T$ in the prefactor.

We record also a coarser word estimate valid for any nonempty $u$. For $P_u=\prod_{j=1}^{|u|}|n_j|$ the bound $|n|w-1\ge |n|$ gives $d_u\le P_u^{-2}$. The covering argument at scale $h/d_u$ in the source gives
$$
 R_u\ll 1+T^\delta d_u^\delta,\qquad
 s_{1+kR_u}(L_{u,s})\ll T^{\delta/2} d_u^{\Re s} 2^{-k}.          \tag{6}
$$
Here one can use disks of radius $r$ and quadruple disks with the same centers. The pointwise estimate on the inner disk for a function satisfying the vanishing conditions is $C h^{-1}2^{-k}\|f\|$ by the disk mean value inequality after the norm estimate on the doubled disk. Use $|\Omega_h|^{1/2}\ll h^{1-\delta/2}$ to conclude. If $h/d_u\ge1$, a constant number of disks suffices by bounded distortion. All $R$'s in these statements can be rounded up.

## 4. Continuation confined to the remote branches

Let $B_s$ be the part with $|n|>\sqrt T$. We prove, on the same fixed strips at large height, holomorphy in trace class and
$$
 s_{1+kR_*}(B_s)\le C T^C 2^{-k},\qquad R_*\ll \sqrt T .        \tag{7}
$$
For $\sqrt T<|n|\le N=\lceil C_1T\rceil$, all images are in $\Omega_{qh}$ with $|\Re z|\le C/\sqrt T$. A common cover by $O(\sqrt T)$ disks as above gives the pointwise bound used in (6) for every term. Absolute summation over these finitely many digits costs at most a polynomial in $T$.

Choose $C_1$ so large that for $|n|>N$, $|\phi_n(z)|\le h/16$ on $\Omega_h$. Expand $f$ at zero to degrees $0,\ldots,J-1$ with $J+2\inf\Re s>1$. Each Taylor coefficient is a bounded functional of norm $O_J(h^{-1-j})$. For degree $j$ the coefficient sum in the operator consists, up to fixed matrices, signs and powers of $w$, of functions
$$
 \sum_{\ell>N} \lambda^\ell(\ell\pm z/w)^{-2s-j},\quad |\lambda|=1.
$$
This follows by diagonalizing the translation matrix for each sign. For $\lambda=1$ apply Euler–Maclaurin summation. The integral has denominator $2s+j-1$, and with an even number $d\ge2$ of derivatives in the remainder, where $2\inf\Re s+j+d>1$, the remainder is bounded by a constant times
$$
 (1+|s|)^d\int_N^\infty x^{-2\Re s-j-d}\,dx .
$$
Indeed the exponential from the argument is $\exp(O(|\Im s|h/x))=O(1)$. Endpoint terms have polynomial bounds as well. For $\lambda\ne1$, multiply by $1-\lambda$ and subtract the shifted series. This leaves an endpoint term and a sum with one backward difference. Repeat $d$ times, taking $N>d+1$. The same derivative bound integrated on unit cubes makes the final sum absolutely convergent. The constants may depend on the fixed twist. This provides continuation with a polynomial bound for the finite-rank part, and any possible poles are on the real axis.

The remainder after removing the $J$ terms is $O_J(h^{-1}(|\phi_n(z)|/h)^J\|f\|)$ by Taylor expansion. If the first $k+J$ coefficients vanish, it gains a factor $O(2^{-k})$, and the continued finite-rank part vanishes. To see this, bound the Taylor coefficients on $|z|=h/2$ by the mean value inequality and sum the geometric tail at $|\phi_n(z)|\le h/16$. The resulting sum over $|n|>N$ converges at polynomial cost in $T$. These additional conditions cost $(k+J)\dim V$. For $k\ge1$ they fit into $kR_*$ after increasing the constant. For $k=0$ use the unrestricted polynomial estimate. Trace-norm holomorphy follows as well. For each digit remainder, the same vanishing estimate at zero, with codimension $(k+J)\dim V$, bounds its trace norm by $C_J h^{-1-J}|\Omega_h|^{1/2}|n|^{-2\Re s-J}$ times a locally bounded factor. This is summable locally uniformly. The Taylor coefficient expansions for individual far digits converge locally in trace norm, and each of the finitely many closer digits is trace-class holomorphic by the disk approximation (one can project onto the orthogonal complement of each fixed vanishing subspace). These arguments continue (2) from the original half-plane to any such high rectangle with $h$ fixed.

Take $b_*=1/2$ and $b_n=c|n|^{-2}$ with sum at most $1/2$ over nonzero integers. By (3)–(7),
$$
 \log|Z(s,\varrho)|\ll
   T^\delta \sum_{n\ge1} n^{-2\delta}(1+\log n)^2
        +\sqrt T(1+\log T)^2 \ll T^\delta .
$$
In (5) the term $1$ in the rank is absorbed since $|n|\le\sqrt T$. Both final comparisons use **strictly** $2\delta>1$. Constants need not stay bounded as $w$ varies. This proves (1).

## 5. An improvement for every fixed real part above half the dimension

Fix $\delta/2<\alpha<\min(\sigma_0,1/2)$ when $\sigma_0>\delta/2$. First bound the number of zeta zeros in suitable fixed disks with left edge to the right of $\alpha$. Then transfer the saving to the size of $Z$ itself.

### 5.1. A sum over equal lengths

Distinct word intervals $\phi_u(I),\phi_v(I)$ at equal depth have gap at least $c\max(d_u,d_v)$. For one digit, the interval with absolute index $n>0$ has length $2/((nw)^2-1)$ and the gap to the next on the same side is $(w-2)/((nw+1)((n+1)w-1))$. This gives the assertion for all digit pairs, including opposite signs. Remove the common outer composition of two words, use the digit gap and then reapply that composition with bounded distortion. Additional inner intervals can only shrink.

All intervals meet $K$ at the image of $0$. Thus among words of length $m$ at most $C r^{-\delta}$ have $d_u\ge r$ by the covering estimate. Since $d_u\le q^m$, integrating the counts gives, for $p>\delta$,
$$
 \sum_{|u|=m} d_u^p\le C_p q^{m(p-\delta)}.                     \tag{8}
$$
The equal-length restriction matters. No comparison of overlapping cylinders of different lengths is needed.

### 5.2. Low rank outside the separated family

Let $b=1/8$, $0<\nu<2\delta-1$, $D_\nu=2\sum_{j\ge1}j^{-2\delta+\nu}$. Choose $\kappa>0$ so small that
$$
 2b+2\kappa\log(w+1)<1,\qquad
 \kappa\log D_\nu < b\nu/2 .
$$
Use $m=\lfloor\kappa\log T\rfloor$, $N_0=\lfloor T^b\rfloor$ and $A=\sum_{0<|n|\le N_0}L_{n,s}$. In this subsection $\alpha\le\Re s\le S'$ for any fixed $S'$ and $\bigl||\Im s|-T\bigr|\le C_0$. The choices of $b,\nu,\kappa$ are independent of $S',C_0$.

Let $G$ be the sum of the products of length $m$ with $P_u\le T^b$. We claim that for some $\epsilon_1>0$,
$$
 L_s^m=G+F+E,\qquad
 \operatorname{rank} F\ll T^{\delta-\epsilon_1},\quad
 \log(2+\|F\|)\ll(\log T)^2,\quad \|E\|_1\le 1 .               \tag{9}
$$
All approximations in (9) are pointwise at the given $s$.

First split $L_s^m-A^m$ using the telescoping sum of
$A^j(L_s-A)L_s^{m-1-j}$ for $0\le j<m$. By (5), (7) the sum of the rank scales for $L_s-A$ is
$$
 O\big(T^\delta N_0^{1-2\delta}+\sqrt T\big).
$$
Second, in $A^m-G$ group the remaining words by the shortest written prefix $u$ with $P_u>T^b$. Its term is $L_{u,s} A^{m-|u|}$ with the product in that order. Here $T^b<P_u\le T^{2b}$, so $1\le T^\delta P_u^{-2\delta}$. By (6) the rank scales for the prefixes sum to at most
$$
 C T^{\delta-b\nu}\sum_{j=1}^m
      \sum_{|u|=j}P_u^{-2\delta+\nu}
 \le C T^{\delta-b\nu}\sum_{j=1}^m D_\nu^j
 \ll T^{\delta-b\nu/2}.                                      \tag{10}
$$
The upper sum has been extended to all words only after extracting $T^{-b\nu}$. In particular the number of prefixes is polynomially bounded.

The operators $A,L_s$ have polynomial norm by (5) and (7), so all surrounding powers cost at most $\exp(C(\log T)^2)$. For each indicated piece of $L_s-A$ and each prefix retain $kR$ singular vectors with $k=\lceil C'(\log T)^2\rceil$ for a sufficiently large fixed $C'$. Bounds (4)–(7) give combined discarded trace norm at most one even after multiplication, by increasing $C'$. The rank losses from $k$ and the telescoping length can be absorbed by decreasing the positive exponent saving in (9). The retained norm bound follows by summation. This proves the claim.

### 5.3. The good family and the determinant of the power

For each good word
$$
 d_u\ge (w+1)^{-2m} P_u^{-2}\ge T^{-2b-2\kappa\log(w+1)} .
$$
The ratio to $h$ tends to infinity. Take $r_0>1$ fixed with $q r_0<1$. For $z\in\Omega_{r_0 h}$ the points $\phi_u(z)$ lie in $\Omega_{q r_0h}$ within $O(h)$ of the real word intervals. Disks of a fixed sufficiently small radius times $h$ about these points are disjoint and contained in $\Omega_h$. By the mean value inequality, unitarity, Cauchy–Schwarz and (8), the evaluation $f\mapsto (G f)(z)$ has squared norm bounded by
$$
 C h^{-2}\sum_{\rm good} d_u^{2\alpha}
 \le C h^{-2} q^{m(2\alpha-\delta)}.
$$
Its squared Hilbert–Schmidt norm is at most $\dim V$ times this by the finite-dimensional target. Integrating in $z$ shows that $G:\mathcal H_h\to\mathcal H_{r_0h}$ has squared Hilbert–Schmidt norm $O(T^\delta q^{m(2\alpha-\delta)})$. The restriction $\mathcal H_{r_0h}\to\mathcal H_h$ has squared Hilbert–Schmidt norm $O(T^\delta)$ by the same evaluation argument on disks of radius $(r_0-1)h/2$. Composition gives
$$
 \|G\|_1\ll T^\delta q^{m(2\alpha-\delta)/2}.
$$
With (9) and (3) this yields a positive $\epsilon_2$ such that
$$
 \log|\det(I-L_s^m)|\le C T^{\delta-\epsilon_2}.                 \tag{11}
$$
The trace norm of the exceptional finite-rank part need not be small. Its contribution is at most its rank times $\log(1+3\|F\|)$.

### 5.4. Passing from zeros to growth

Take $S>3$ large, fixed, and $s_*=S\pm iT$ for either sign. At the center $\|L_{s_*}^m\|_1=o(1)$. Indeed for a single word the same two-space factorization without any separation gives $\|L_{u,s_*}\|_1\le C_S T^\delta d_u^S$. The sum is bounded by $C'_S T^\delta q^{m(S-\delta)}$ using (8). Choose $S$ sufficiently large in terms of $\kappa,q,\delta$. The expansion at this center converges absolutely. The determinant in (11) therefore tends to one there.

We may take $\sigma_0<2$, since the remaining case follows directly. Choose fixed radii
$$
 0<r< S-\sigma_0 < R_1<R_2<R_3<R_4<S-\alpha,\qquad S-2r>2 .
$$
Use (11) with $S'=S+R_4$, $C_0=R_4$. Throughout this disk the determinant in (11) is holomorphic with $h,m$ held fixed. Its zeros include all those of $Z$ with at least their multiplicities, since
$$
 \det(I-L_s^m)=\det(I-L_s)\det(I+L_s+\cdots+L_s^{m-1}).
$$
Jensen's formula with the bound at the center gives $O(T^{\delta-\epsilon_2})$ zeros of $Z$ in the disk of radius $R_3$.

Choose any radius $R$ between $(R_2+R_3)/2$ and $R_3$ without zeros on its circle. Divide $Z$ by the disk Blaschke product $B$ for its zeros inside, repeated according to multiplicity. In the centered coordinate $z=s-s_*$ a factor for zero $u$ has modulus $R|z-u|/|R^2-\bar u z|$. By (1) and the maximum principle the holomorphic logarithm $g=\log(Z/B)$ has $\Re g\le C T^\delta$ on this disk. For $|z|\le r$ each Blaschke modulus is bounded below by a fixed positive number, since $\Re(s_*+u)<2$ and $S-2r>2$. The Euler product and the zero count give $|\Re g|\le C T^{\delta-\epsilon_2}$ there, reducing $\epsilon_2$ if necessary. Normalize the imaginary part at zero to have magnitude at most $\pi$.

Borel–Carathéodory now bounds $|g|$ by $O(T^{\delta-\epsilon_2})$ on radius $r/2$ and by $O(T^\delta)$ on radius $R_2$, with constants uniform in the chosen $R$. Hadamard's three-circles inequality applies to $g$ itself. On radius $R_1$ the exponent becomes $\delta-\epsilon_2\log(R_2/R_1)/\log(2R_2/r)<\delta$. Since $\log|Z|=\Re g+\log|B|\le\Re g$, this covers the segment $\sigma_0\le\Re s\le 2$ at height $\pm T$, and the rest follows from the Euler product. This proves the power saving.
