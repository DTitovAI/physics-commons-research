# Canonical local density approximation at the grand-canonical error scale

## 1. Claim, conventions and dependencies

For $q\in\mathbb N$, in three dimensions with repulsion $1/|x-y|$ and kinetic operator $-\Delta/2$, write $T$ and $P$ for kinetic and pair expectations. Use
$$
 D(v)=\tfrac12\iint v(x)v(y)|x-y|^{-1}\,dx\,dy,\qquad
 E=T+P-D(v)
$$
for a state of density $v$ (for a mixture subtract **after** averaging). Write $E_{\rm gc}(v)$ for the grand-canonical infimum of $E$. Let $f$ be the corresponding uniform gas energy per volume. All density integrals are in space with spin summed out. Put
$$
 W(r)=r+r^2,\quad w(r)=r^{4/3}+r^{5/3},\quad
 G_j=\int|\nabla\sqrt\rho|^j,\quad
 B=h\int W(\rho)+h^{-1}G_2+h^{-15}G_4 .
$$

**Theorem.** For every nonnegative $\rho\in L^1\cap L^2$ with $G_2+G_4<\infty$ and integral $N\in\mathbb N$, for both the pure and mixed fixed-$N$ functionals $F$ of [PC-5578](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5578),
$$
 |F[\rho]-D(\rho)-\int f(\rho)|\le
 \varepsilon\int W(\rho)+C_q(1+\varepsilon)\varepsilon^{-1}G_2+
 C_q\varepsilon^{-15}G_4,\qquad \varepsilon>0 .
$$

Here and below $C$ may change and depend on $q$ and fixed universal choices. The order of the functionals is grand canonical, canonical mixed, canonical pure, from lowest to highest. The lower bound follows from [Lewin, Lieb and Seiringer (LLS), Theorem 2](https://arxiv.org/abs/1903.04046), $p=4,\theta=1/2$. We prove the pure upper bound with error $CB$ for all $0<h\le h_0(q)$, independently of $N$. Taking $h=\min(h_0,\varepsilon/C')$ with $C'$ sufficiently large gives precisely the assertion. The LLS kinetic coefficient one is converted to ours by using $\widetilde\rho(y)=\rho(y/2)/8$. With $y=2x$, the coefficient-one energy on $\widetilde\rho$ is half our energy on $\rho$, including direct subtraction. Thus multiply the LLS estimate for $\widetilde\rho$ by two, with $f(a)=16 e_{\rm UEG}^{\rm LLS}(a/8)$. Only fixed constants and fixed length factors change.

The three auxiliary proofs are part of this proof.

* [Pure fallback](pure.md) gives a pure fixed-count state of any prescribed integer-mass density $v$ with $E\le C\int(w(v)+|\nabla\sqrt v|^2)$.
* [Coupling](coupling.md) turns a product of cell ensembles with integer total mean into a canonical mixture at the same density. Its small terminal region can depend on all the random choices.
* [Compression](compression.md) replaces that mixture by polynomially many components with controlled density and energy errors. It includes the separate treatment of the two smoothing scales.

The design uses the two-branch and spatial-label ideas of [Willy Nilsson, PC-5579, §§1,3,5](https://github.com/WillyNilsson/open-math-agents/tree/1022bf824d86fb9190f625342e971f34ca250253/PC5579). There the cells can be identical and a fixed type denominator is allowed before the thermodynamic limit. Here we require uniform costs for unequal cells, with no limit taken at fixed accuracy. In particular we will use neither that result as a lemma nor an unbounded supply of free label particles.

## 2. Which regions need an accurate trial?

Use the continuous representative of $\sqrt\rho$. Let $M=\sup\rho$. Morrey's inequality on balls, applied around a point of nearly maximum density, gives
$$
 M^7\le C N G_4^3,\qquad B\ge c h^{-11} M^{7/4}. \tag{1}
$$
Indeed $\sqrt\rho$ stays comparable to its value $\sqrt a$ on a ball of radius $c a^2/G_4$, so $N\ge c a^7/G_4^3$. Use $N\le B/h$, $G_4\le B h^{15}$. The zero case is immediate. By LLS Proposition 5, $|f(r)|\le Cw(r)$ and $|f(r)-f(s)|\le C(\max(r,s)^{1/3}+\max(r,s)^{2/3})|r-s|$.

Tile by cubes of side $L=h^{-5/2}$. Write $a_Q=\sup_Q\rho$. Call a cube good if
$$
 h^3\le a_Q\le h^{-3},\qquad \inf_Q\rho\ge a_Q/2 .
$$
There are finitely many good cubes, say $K$, each with mass at least $c h^{-9/2}$. The integral of $w(\rho)$ off these cubes is at most $CB$. For the low and the comparable high cubes use $w\le ChW$. On a noncomparable cube Morrey gives $a_Q^2\le CL\int_Q|\nabla\sqrt\rho|^4$. Use $w(r)\le C(hr+h^{-2}r^2)$ and $h^{-2}L^4=h^{-12}$.

We can also discard any union $S$ of at most $h^{-2}$ good cubes at cost $CB$. Indeed
$$
 \int_S\rho^{4/3}\le C|S|^{4/9} N^{2/3}G_4^{1/3},\qquad
 \int_S\rho^{5/3}\le C|S|^{8/9} N^{1/3}G_4^{2/3}.
$$
Interpolate the mass and the volume estimates using (1), or use $\int_S\rho^b\le (NM^{b-1})^{1-\lambda}(|S|M^b)^\lambda$ with the displayed volume powers. Young's inequality costs $ChN+C(h^{-2}|S|^{4/3}+h^{-1/2}|S|^{4/3})G_4$ and $|S|\le h^{-19/2}$. If $K\le h^{-2}$ the pure fallback finishes the proof. Henceforth $K>h^{-2}$, $M\ge h^3$ and $B\ge c K h^{-7/2}$.

Let $X=K/h$. Reserve $m+1$ good cubes, chosen with smallest $\int_Q W$, with $m=3\lceil c_0\log_2 X\rceil$ for a fixed sufficiently large constant from compression. For sufficiently small $h$, $m+1\le hK$ uniformly in $K>h^{-2}$. Thus the integral of $w$ over the reserved cubes is at most $CB$. Call the remaining good cubes active.

## 3. Core walls and charge balance

In each active cube put a smooth squared core cutoff $b_i$ equal to one at distances at least $5h$ from the boundary, zero within $4h$, using products of squared sine ramps. Let $d_i$ equal one within $h$ of the boundary, zero beyond $2h$, using one minus a similar product. Throughout, squared cutoffs $b$ obey
$$
 0\le b\le1,\qquad |\nabla b|^2\le C b(1-b)/h^2 .
$$
The remainder initially has density $d_i\rho$ inside and $\rho$ outside the active cubes. Choose $\lambda_i\ge1$ so $\int_{Q_i}(\lambda_i b_i+d_i)\rho=\int_{Q_i}\rho$. Comparability gives $\lambda_i=1+O(h/L)$. Reduce one $\lambda_i$ if needed to make $n=\sum_i\int v_i$ integral by rounding down, $v_i=\lambda_i b_i\rho$. This changes it by at most $C h^{9/2}$. The missing mass $s\in[0,1)$ is assigned to the remainder in §6.

Before this rounding the direct cost of the total change is bounded by
$$
 D\left(\sum_i(\lambda_i b_i+d_i-1)\rho\,{\bf1}_{Q_i}\right)
 \le C h^2\sum_i a_i^2 L^3\le Ch B . \tag{2}
$$
Here $a_i=a_{Q_i}$. To see this, test in a cube against $\phi$ minus its cube mean. The interior multiplier costs at most $C(h/L)a_i L^{3/2} L\|\nabla\phi\|_2$. For a face layer of width $5h$, the integral of the absolute test is at most $Ch L^{3/2}\|\nabla\phi\|_2$ by the scaled trace estimate on parallel slices. The latter follows by integrating in the normal coordinate from an averaged slice, then using Poincaré. Sum by Cauchy–Schwarz and use Coulomb duality, $D(u)=2\pi\|u\|_{\dot H^{-1}}^2$. For any further signed change $e$ we can use
$$
 D(e)\le C\|e\|_1^{5/3}\|e\|_\infty^{1/3} \tag{3}
$$
by splitting the potential at one radius. In particular the rounding costs $O(h^{-1})$. All sums of a bounded number of changes are estimated by the Hilbert norm triangle inequality.

## 4. Energy on the cores

We need
$$
 \sum_i E_{\rm gc}(v_i)\le \int_{\rm active} f(\rho)+CB . \tag{4}
$$
Applying the global fourth-gradient bound to the new walls would be too costly. Instead apply LLS Proposition 1, (34), separately to each $v_i$ with the parameters of §4.7, small length $\ell\asymp h^{-3/2}$, smoothing width $\delta\asymp\sqrt h$ and fixed dilation interval around one. In the kinetic convention of LLS apply it to $(1/8)v_i(\cdot/2)$ and return by dilation. The localization remainder is at most $Ch\int v_i^2$. The shrunken smooth tetrahedral weights are bounded, have bounded overlap on enlarged supports, and sum to one after averaging. They have a common normalization factor $c_h=(1-O(h^2))^{-3}$ multiplying the mollified indicators.

For clarity the interior estimate being used is (75) of LLS, with $p=4,\theta=1/2$, followed by the summation in (76)–(77). On any enlarged support lying inside the plateau $b_i=1$, apply (75) to $c_h\lambda_i\rho$ in the corresponding units. The main integral is a mollified indicator times $f(c_h\lambda_i\rho)$, up to the fixed change of units. Its difference from the normalized weight times $f(\rho)$ costs $Ch^2\int w(\rho)$ after summation. Errors are bounded by
$$
 C\left(h\int W(\rho)+h^{-1}G_2+h^{-15}G_4\right)
 + C\sum_{\rm pieces}\int\rho |\nabla\sqrt{\chi}|^2
$$
where $\chi$ is the local weight. Enlarged sets here have bounded overlap even before averaging. The last term averaged over translations is at most $C(\ell\delta)^{-1}\int\rho$ by the square-root cutoff bound in LLS §4.7. The interior condition can simply be dropped in this nonnegative error.

All nonzero remaining pieces lie within $C\ell$ of a wall. Use the rough grand-canonical upper bound (LLS (29), or a quasi-free trial), $E_{\rm gc}(u)\le C\int (u^{5/3}+|\nabla\sqrt u|^2)$. For the missing bulk integral use $|f(\rho)|\le Cw(\rho)$. In cube $i$ this layer costs $C(\ell/L)L^3 w(a_i)$ apart from gradients. The gradients on the original density cost $CG_2$, those on the tetrahedral weights are as above, and the wall gradient costs $C\sum_i a_i L^2/h$. Both $\ell/L=O(h)$ and $(Lh)^{-1}=h^{3/2}$ suffice by comparability. We can use the full-space $\rho$ in the cutoff error, and integrate the gradients on the original density only inside each cube. This proves (4), including corners, without estimating a fourth power of the wall gradient.

Apply [the coupling lemma](coupling.md) to obtain a mixed fixed-$n$ state of density $v=\sum v_i$ with $E\le\int_{\rm active} f(\rho)+CB$. We can assume its unsubtracted energy is at most $X^{60}$ (shrinking $h_0$). Indeed $v$ has mass $\le X^{12}$ and maximum $\le Ch^{-3}$. The next reduction handles inputs whose gradient integrals could exceed any given polynomial in $X$.

**Large input gradients.** If $B\ge C_*\int w(\rho)$ with any fixed positive $C_*$ the pure fallback already suffices. More specifically, we can omit all active cores if $B\ge X^{30}$, since their entire $\int w$ is $\le C K L^3(h^{-4}+h^{-5})$ and the omitted set already costs $CB$. Thus take $B<X^{30}$ when using the compression bounds. Then $G_2+G_4\le 2X^{30}$ and (3) bounds $D(v)$ as required.

## 5. A finite list for the active region

By [compression](compression.md) there is an ensemble of at most $X^{c_0}$ pure $n$-body components, supported inside the cores enlarged by less than $h/2$, of density $v'$ and indirect-plus-kinetic energy at most $\int_{\rm active}f(\rho)+CB$. With $s_0=X^{-400}$ and a probability kernel $\eta_{s_0}$ supported in that ball,
$$
 \|v'-\eta_{s_0}*v\|_{C^1}\le X^{-100},\qquad
 \|v'-v\|_\infty\le X^{-60}. \tag{5}
$$
In particular $D(v'-v)\le ChB$. The error in (5) is tiny compared with $h\rho$ everywhere on the enlarged cores. No lower bound on $\rho$ elsewhere is needed.

## 6. Register and separation inside the prescribed density

Set $p=1-h$. We specify the density $u$ of branch A. On the active cubes take $v'+d_i\rho$. Elsewhere start with $\rho$. We describe the only other changes. They use $m$ one-electron sites to record the component and one two-electron site to separate the two branches. The following details make the costs uniform.

In each reserved cube of maximum $a$ choose a central patch with length unit $r=a^{-1/3}$ ($h\le r\le h^{-1}$). There $\rho$ is between $a/2$ and $a$. Put one isolated profile $\rho\chi^2$ of mass one in each of the first $m$ patches, and $(\rho/p)\chi^2$ of mass two in the last. Here $\chi$ is a smooth radial cutoff with a plateau, with complementary square root also smooth, obtained by scaling a fixed cosine ramp. Vary its radius to get the indicated mass, possible by continuity and comparability, with radius comparable to $r$. Choose a sufficiently thin fixed relative ramp so the plateau in the last patch contains mass at least $3/2$ for the isolated profile. After a vacant collar, return to $\rho$ via a squared sine ramp. Use a large enough fixed multiple of $r$ for the vacant region so that the net mass lost per patch is between one and a fixed constant. All cutoff derivatives are bounded by $C/r$.

Return each deficit and, in one patch, also the missing $s$ from §3, by adding $\eta\rho$ on a separate portion of the same reserved cube. Use a nonnegative smooth scaled bump of maximum $\le h/4$ and gradient $\le Ch/r$ on length $C r h^{-1/3}$. A sufficiently large fixed $C$ gives enough capacity, then tune the height. The patches fit since $r h^{-1/3}/L\to0$ uniformly. The total charge of all patch changes has $L^1$ norm $O(m+1)$ and maximum $O(h^{-3})$. Together with the rounding change, (3) costs at most $C h^{-1}(m+1)^{5/3}\le ChB$ by $B\ge cKh^{-7/2}$. Equations (2) and (5) give
$$
 \int u=N,\qquad D(u-\rho)\le ChB,\qquad 0\le pu\le\rho . \tag{6}
$$
The last assertion uses $\lambda_i\le 1+Ch^{7/2}$, (5), comparability and the disjointness of the supports in each active cube. Equality is allowed at the separation site.

Remove the active ensemble and all isolated sites from $u$. The remaining density has integer mass $N-n-m-2$ and disjoint support from those pieces. Its $w$ integral is $O(B)$ by §2 and the fraction $O(h/L)$ of each active cube. Its square-root Dirichlet integral is at most
$$
 C G_2+C\sum_{\rm active}a_i L^2/h+C(m+1)h^{-2}\le CB.
$$
The same bound covers the Dirichlet integrals of the isolated profiles. For a return bump the extra derivative cost is $O(h^2 r^{-2}h^{-1})$, and for a central patch it is $O(r^{-2})$. Use the pure fallback on the remaining density, including vacuum for zero mass.

## 7. Coherent encoding

On each of the $m$ one-electron sites with density $z$ use $\sqrt z$ and $\sqrt z e^{2\pi i F(x_1)}$, in one spin channel, where $F$ is the first-coordinate cumulative of $z$. They are orthogonal by the probability integral transform, and $\|F'\|_\infty\le C/r$. Encode the components of §5 by distinct binary strings, repeating each bit three times. Wedge each component with its site orbitals, the common remainder state and the following common two-electron determinant.

On the separation profile $z$ take a nonnegative $g$ supported strictly on its plateau, normalized in $L^2$, with $g^2\le (1-c)z$. Use $g=\sqrt z\,b/\|\sqrt z\,b\|_2$, with $b$ a smooth inner cutoff retaining more than $5/4$ mass. In this choice only the bound $\int|\nabla g|^2\le C\int|\nabla\sqrt z|^2+C/r^2$ is used. Let $k=\sqrt{z-g^2}$, of norm one, with the same gradient estimate. Give $k$ the phase constructed from the normalized first-coordinate cumulative of $gk$. Its denominator is bounded below by a fixed constant by the inner cutoff construction, so the phase derivative costs $O(1/r)$. Wedge $g$ with the phased $k$. The pair energy is bounded by $D(z)$. Every nonzero configuration of this determinant has an electron on the plateau.

Sum the wedges with coefficients equal to the square roots of the mixture weights. Distinct terms have zero matrix elements for all one- and two-body forms here, since at least one changed site is untouched. This follows by expanding the wedges using disjoint spatial regions and integrating in the untouched slot. The conclusion for gradients follows by locality of Sobolev derivatives. The resulting pure normalized state A has density $u$ and
$$
 E_A\le\int_{\rm active} f(\rho)+CB .
$$
Indeed the cross interactions of the regions equal their direct cross terms in the mean, because the site densities and remainder density are the same for every label. The total additional kinetic cost of the phases is $O((m+1)h^{-2})$.

## 8. Restoration and conclusion

Set $z=(\rho-pu)/h$. It has mass $N$ and is zero on the separation plateau. We claim
$$
 h\int\left(w(z)+|\nabla\sqrt z|^2\right)\le CB. \tag{7}
$$
Off the active cubes and label patches $z=\rho$. On the active plateaux farther than $6h$ from the walls, (5) gives $z\le C\rho$. On wall layers use $z\le\rho/h$ at cost $Ch^{-2/3}(h/L)\sum_i L^3 w(a_i)$. The central patches and their collars are of volume $O(r^3)$ each, costing $O(h^{-2/3}(1+h^{-2}))$ per patch. On the return bumps $z\le\rho$.

For the gradient we need $\int|\nabla\sqrt{\rho-pu}|^2$. On the unsmoothed ramps outside the cores write $u=\rho b$, using the appropriate multiplier. The derivative of $\sqrt{1-pb}$ costs $C/h$ on wall ramps and $C/r$ on central patches, including the complement of the separation cutoff. On return bumps it costs $C\sqrt h/r$ on volume $O(r^3/h)$. The estimates of §6 suffice. In a core and its $h/2$ enlargement let $\bar b=\eta_{s_0}*b_i$. Then
$$
 \rho-pv'\ge c a_i(h+1-\bar b).
$$
Indeed $(\eta_{s_0}*v_i)(x)$ differs from $\lambda_i\rho(x)\bar b(x)$ by at most $C h^{-3/2}G_4^{1/4}s_0^{1/4}$ by Morrey. Use (5), $G_4\le 2 X^{30}$ and $a_i\ge h^3$. In differentiating $v'$ use the first estimate of (5), then differentiate $v_i$ inside the convolution. Terms differentiating $\rho$ and the separate derivative of $\rho$ cost at most $Ch^{-1}G_2$ by Jensen, comparability and disjoint cubes. The differentiated cutoff term has squared magnitude at most $C a_i^2(1-\bar b)/h^2$ by Jensen, and occurs only in the enlarged wall layer. Its cost is at most $C\sum_i a_i L^2/h$. The $C^1$ error term costs at most $C X^{-200}h^{-4} K L^3$. This proves (7) and the necessary Sobolev regularity. At patch boundaries the factors match, and zero regions use the indicated square roots.

Use the pure fallback for $z$, giving state B with $h E_B\le CB$. All its configurations almost surely avoid the separation plateau. Hence A and B have disjoint nonzero sets in configuration space, including after antisymmetrization. Their kinetic cross term vanishes since a Sobolev gradient vanishes almost everywhere on the zero set. The pure superposition with coefficients $\sqrt p,\sqrt h$ has exactly density $\rho$ and exactly $N$ particles. Its energy after direct subtraction is
$$
 p E_A + h E_B + (p/h)D(u-\rho)
 \le \int f(\rho)+CB
$$
by (6), §2 and $h\int |f(\rho)|\le CB$. This proves the theorem.
