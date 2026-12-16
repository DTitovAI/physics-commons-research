# A sharp ninth level for unions of ellipses and rectangles, and five exclusions

Write $\Lambda_j(U)=|U|\lambda_j(U)$ for the scale-free planar Dirichlet spectrum with multiplicity. Let $D$ be the unit disk. A component can be any nondegenerate open ellipse or rectangle, of any orientation, eccentricity and size. Allow finite or countably many disjoint components of finite total area.

**Restricted minimum.** In this class the minimum of $\Lambda_9$ is $3\Lambda_3(D)$, attained only by three equal disks (up to placement and common scale). It is between 138 and 138.375.

**Exclusion.** The following bounds show that a global minimizer cannot belong to this class at any of the five requested indices. The right column gives strict upper bounds by explicit trial domains outside the class.

| index | class lower | unrestricted upper |
|---:|---:|---:|
|9|138|132.30|
|13|193|188.46|
|15|219|209.605|
|16|232|227.77342|
|20|286.5|285.3438|

The argument even covers domains whose components fit inside such figures with sufficiently small total wasted area. If the sum of the enclosing areas, counted separately, is at most $1+\epsilon$ times the total actual area, divide the middle column by $1+\epsilon$. For example at 15 one may waste 4% and still exclude an optimizer. This follows by taking a disjoint abstract sum of the enclosures and using domain monotonicity. There is no requirement that their physical placements stay disjoint.

## A. Disk algebra

All disk integrals in the matrices below use area divided by $\pi$. For $n\ge0$, $m=-n,-n+2,\ldots,n$ put $a=(n+m)/2$, $b=(n-m)/2$, and
$$
 Z_n^m=\sum_{i=0}^{\min(a,b)}(-1)^i{n-i\choose i}{n-2i\choose b-i}z^{a-i}\bar z^{b-i}.
$$
These are the complex Zernike polynomials. Their boundary value is $e^{im\theta}$, they are mutually orthogonal and their squared norm is $1/(n+1)$. Indeed, for $m\ge0$ factor out $z^m$. The remaining polynomial in $t=|z|^2$ is
$$P_b(t)=\frac{1}{b!t^m}\frac{d^b}{dt^b}\big[t^{b+m}(t-1)^b\big].$$
Expansion gives the sum above and $P_b(1)=1$. Integrating by parts $b$ times gives orthogonality to lower powers in weight $t^m$ and squared norm $\binom{2b+m}{b}\int_0^1 t^{b+m}(1-t)^b dt=1/(n+1)$. Use conjugation for negative orders.

Set $f_{nm}=Z_n^m-Z_{n+2}^m$. Subtraction and differentiation give
$$
 \partial_z f_{nm}=-(n+2)Z_{n+1}^{m-1},\qquad
 \partial_{\bar z} f_{nm}=-(n+2)Z_{n+1}^{m+1}.
$$
For example, the coefficient of $z^{a-i}\bar z^{b+1-i}$ after the first derivative comes from index $i-1$ of the first sum and $i$ of the second, with common factor $a+1-i$. Combining the factorials gives $-(n+2)(-1)^i(n+1-i)!/[i!(a-i)!(b+1-i)!]$.

Finite spans of these zero-trace functions are dense in $H^1_0(D)$. At cutoff $d$ they span $(1-|z|^2)$ times all polynomials of degree at most $d$ by their independent highest terms, dimension and boundary vanishing. For a smooth compactly supported function divide by $1-|z|^2$ and approximate that smooth function with its first derivatives by polynomials, for instance using tensor Bernstein approximation on a containing square after smooth extension. Then use density of smooth compactly supported functions.

## B. Lower certificates for one component

An ellipse of semiaxes $\sqrt{s},1/\sqrt{s}$, $s\ge1$, has area $\pi$. Pulling back its energy gives $A/s+sB$, where $A,B$ are the disk derivative forms in $x,y$. For $l\le s\le u$ use the lower form $A/u+lB$. In the complex basis the stiffness has only same-degree entries. For a fixed degree $n$, $A$ has diagonal $2(n+2)$ and neighboring entries $n+2$ at order difference two. For $B$ reverse the off-diagonal sign. The derivative identities above prove these formulas. The mass matrix $M$ has diagonal $1/(n+1)+1/(n+3)$ and entries $-1/(n+3)$ linking $n$ to $n+2$ at fixed $m$.

Given a desired normalized lower bound $L_j$, put $t=L_j/\pi_-$ with $\pi_-=3.14159265<\pi$. It suffices to show that $A/u+lB-tM$ has fewer than $j$ negative directions. A strictly negative finite-dimensional subspace can be approximated by finite expansions, by density. At each crossing $n\le d<n+2$ bound $|v_{nm}-v_{n+2,m}|^2$ by $2|v_{nm}|^2+2|v_{n+2,m}|^2$ in the mass. This increases the mass, splitting it into two blocks. In the low block add $1/(n+3)$ to the diagonal at each cut. In the high block applying the same inequality on all remaining links bounds the mass per coefficient by $2/(n+1)+2/(n+3)$. Since $A/u+lB\ge (A+B)/u$, the high block is positive for
$$4(d+3)/u>t(2/(d+2)+2/(d+4)).$$
The left side grows and the right side decreases as the degree increases. This is checked for each interval.

For the low block split even and odd degrees and reflection $m\mapsto-m$. At positive orders use $f_{nm}+\sigma f_{n,-m}$ for $\sigma=\pm1$. Keep order zero only for $\sigma=1$ with its original normalization. The mass doubles at positive orders, the diagonal of $A$ there becomes $2(n+2)(2+\sigma {\bf1}_{m=1})$, with the opposite adjustment for $B$. Neighboring entries of $A$ become $2(n+2)$, including links to zero. These are precisely pattern() in lower.py.

The verifier lower.py certifies the negative index by symmetric elimination using intervals with integer endpoints at scale $2^{176}$. A pivot enclosing zero never counts as a pass. Each quotient is rounded outward over all four corners, then the product and subtraction are rounded outward. Completing one square at a time proves the inertia count. Dyadic subdivision covers the entire interval $[1,10]$. An unresolved subinterval at the depth limit aborts the test. No optimizer, point sampling or floating-point eigensolver is trusted.

For $s\ge10$ the enclosing rectangle has normalized lower comparison levels $\pi^3(a^2/s+b^2s)/4$ with normalization by the ellipse area, $a,b\ge1$. For $b\ge2$ the parenthesis is at least 40. For $b=1$ the $j$th term has minimum over $s\ge10$ at $\max(10,j)$. For a unit-area rectangle the exact levels are $\pi^2(a^2/s+b^2s)$ with aspect ratio $s\ge1$. When counting below threshold it suffices to count indices $a,b\le j$, since any omitted mode below it forces $j$ included modes below it by monotonicity. Bound each level from below on $[l,u]$ by replacing the two denominators or factors as for ellipses. At $s\ge30$ the first level suffices.

The resulting simultaneous single-component bounds at $j=1,\ldots,20$ are
$$
(18,38,46,65,80,94,112,124,139,152,165,175,195,209,219,232,240.5,266,274,291).
$$
The same certificate gives $\Lambda_3\ge46.13$ on rectangles and on ellipses with $s\ge21/20$. See lower.txt for the covering counts.

## C. Upper certificates

For each entry of witness.json the data are $[k,p,d,T,c,V]$. On the disk take the polynomial map $F(0)=0$, $F'(z)=g(z)=\sum_{j=0}^L c_j z^{pj}$. The real part of $g$ is positive on the closed disk. Indeed upper.py forms the Chebyshev polynomial $\sum c_j T_j(2u-1)$ for $u=(1+\cos(p\theta))/2$ and verifies strict positivity of its Bernstein coefficients on a subdivision of $[0,1]$. The coefficient of $u^j$ contributes $\binom{i}{j}/\binom{L}{j}$ times that coefficient to Bernstein entry $i\ge j$. Subdivision uses exact midpoint averaging. The harmonic minimum principle extends positivity to the interior. Integrating the derivative along a straight segment shows injectivity.

The area is $\pi q$ where $q=\sum c_j^2/(pj+1)$. Dirichlet energy pulls back unchanged under this conformal map, while mass gains the multiplier $|g|^2$. A witness vector $[r,v]$ gives integer coefficients in the $f_{nm}$ basis through $n=d$ in lexicographic order, omitting $m\not\equiv r\pmod p$. The energy form $K$ has weights $4(n+2)$ from Section A. For the mass $M_g$, expand $g f$ in monomials. The inner product of $z^a\bar z^b$ with $z^c\bar z^d$ vanishes unless $a-b=c-d$, when it is $1/(a+d+1)$. The verifier clears denominators and checks positivity of
$$ T M_g-3.14159266\,qK $$
on the listed $k$ vectors by positive leading principal minors using fraction-free elimination. The upper rational for $\pi$ and the lower one in Section B can be verified by the alternating series in Machin's identity, as in audit.py. Positivity implies independence and $\Lambda_k<T$ by min-max. Complex trial spaces give the same ordered levels as real ones.

In addition to the direct bounds at 9, 13 and 15 the witnesses give $\Lambda_1(D)<18.16842$, $\Lambda_3(D)<46.125$ and a domain with $\Lambda_{10}<142.6719$. For 16 combine the 15-domain and a disk, scaling their areas in proportion to their respective upper bounds. For 20 take two identical 10-domains. This proves the last two entries. The trial vectors are simply checkable integers, independent of how they were found.

## D. Unions and exactness at nine

For any disjoint union allocate its first $k$ eigenvalues to components, resolving ties arbitrarily. If component $i$ contributes $j_i>0$, its $j_i$th eigenvalue is at most the common cutoff. Multiplying by its area and summing proves the class lower bound by min-plus convolution $M_0=0$, $M_k=\min_{1\le i\le k}(M_{k-i}+L_i)$. The proof works with infinitely many components since only finitely many receive positive allocations, and the first-level lower bound prevents infinitely many components below a finite cutoff.

For an exact result at nine we now sharpen the third entry to $\ell=\Lambda_3(D)$. The witnesses for the disk include a radial vector below 18.169 and two vectors of pure absolute order one below 46.125, checked in audit.py. Rotational separation and the bound $\Lambda_4(D)\ge65$ imply that the spectral space below 46.13 consists of the radial ground state and one order-one doublet. Indeed angular sectors are invariant, the witnesses force these dimensions, and there is room for no other mode. The radial state is first by the lower bound at level two. Use normalized real doublet functions $v_x=R(r)\cos\theta$, $v_y=R(r)\sin\theta$.

For $1<s\le21/20$, restrict to the codimension-two space perpendicular in mass to the radial ground state and $v_x$. Write $f=av_y+w$, $w$ perpendicular to the ground state and doublet. Let $E=A+B$ and $\mu=\ell/\pi$. For $v_y$, the $y$ and $x$ energies are $3\mu/4$ and $\mu/4$. Indeed integrate the squares of $R'\sin^2\theta+(R/r)\cos^2\theta$ and $(R'-R/r)\sin\theta\cos\theta$. The mixed radial integral $\int RR'\,dr$ vanishes by the endpoint values. With $h=(s-1/s)/2$ and $\delta=1/s-46.13/65$ this gives
$$
(A/s+sB)[f]-\mu\|f\|^2
\ge (h/2)\mu |a|^2 + \delta E[w]-2h\sqrt\mu |a|\sqrt{E[w]} .
$$
Here the mixed term of $E$ vanishes, and that of $B-A$ is bounded by energy Cauchy–Schwarz. Since $0<h<0.05$ and $\delta>0.24$, the right side is positive definite with a strictly positive gap for each fixed $s>1$. The codimension form of min-max proves the strict third-level inequality. The other ratios and rectangles were covered in Section B. For the additional comparison at $s\ge 10$ and $j=3$, $\pi_-^3(10+9/10)/4>46.13$ as well.

For a quick verification of the last step, any partition of 9 with a part at least four costs at least $\min_{4\le i\le9}(L_i+M_{9-i})=139$. If every part is at most three and there are at most two threes, the cost is at least $2\cdot46+3\cdot18=146$ since the cost per remaining unit is at least 18. Among partitions of 9 the only one with sum of the displayed single-component bounds below 139 is $3+3+3$. Since $3\ell<138.375$, any minimizer must have exactly these allocations, equality in each third-level bound, no unused area and equal cutoff frequencies. This forces three disks with equal areas. Conversely these disks realize $3\ell$. This completes the restricted optimization and all five exclusions.
