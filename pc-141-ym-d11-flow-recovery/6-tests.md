# VI. Bounded tests of all orders

We prove the rest of [Theorem B and sufficiency in C](proof.md). A test always returns one bounded normalized trace, even if its word has many repeated links. There is no division of the observed trace discrepancy by a small number.

## 1. A loop for each derivative

At mesh $a$, use a common integer stride $m\ge1$ and put $h=am$. Let $U_i^{[m]}$ be a straight $m$-link transporter. For each signed plane take the oriented $m$ by $m$ square as $C_{\varnothing}(x)$. Recursively put
$$
 C_{iI}(x)=U_i^{[m]}(x)\, C_I(x+mi)\,
            U_i^{[m]}(x)^{-1}\, C_I(x)^{-1}.
$$
The support for order $k$ is contained in the box of radius $(k+2)m$ about the base, and the length is at most $c_k m$ with $c_0=4,\ c_{k+1}=2+2c_k$. Inverses reverse the whole path. On any good tube of IV about the origin, for $h$ sufficiently small,
$$
 Z_I=(C_I-1)/h^{k+2}=X_I+O(h),\qquad X_I=D_I Q_{ij}. \tag{16}
$$
This holds in every fixed ordinary discrete spatial difference norm on smaller tubes. For clarity the norm through order $l$ takes the largest supremum of the absolute values of scaled ordinary differences through $l$. The estimate uses a fixed finite number of the higher bounds of IV for every given $I,l$.

Indeed $O(m)$ consecutive link factors have product $1+O(h)$ in those norms: each increment has all such norms $O(a)$ by IV, and expansion of the product and the shifted Leibniz rule bound the terms with $b\ge1$ increments by $\binom{O(m)}b C_l^b b^l a^b$ (enlarge constants for $l=0$). For the square, telescope the two monotone routes by unit swaps as in III, then multiply by the inverse of the second route. Each of the $m^2$ terms is $a^2$ times a translated $Q$ between products $1+O(h)$. The translates differ from $Q(x)$ by $O(h)$ using one extra derivative. This proves the base case. Exactly,
$$
 Z_{iI}=\left(\frac{T_i^m-1}{ma}Z_I\right) C_I^{-1},\qquad
 \frac{T_i^m-1}{ma}=\frac1m\sum_{b=0}^{m-1} T_i^b D_i .
$$
This operator loses just one derivative uniformly on smaller tubes since $D_i$ is an ordinary difference plus a bounded smooth coefficient times a shift. The average of $T_i^b D_i X_I$ differs from $D_i X_I$ by $O(h)$ in each such norm by telescoping and one more derivative. Applying the induction with the extra orders proves (16). In particular the remainder does not accumulate a factor $1/h$ per recursion.

For rational $u$, take
$$
 C_I^{\,\lfloor u/h^{k+2}\rfloor}.
$$
Along a good converging sequence with $h\to0$ this tends to $\exp(u X_I^{\rm lim})$, by the logarithm near identity and (16). The limiting $X_I$ are imaginary by the scalar identity of I and its fixed differences. The convergence to the exponential of the imaginary part of the current jet is uniform on a fixed good set up to an error tending to zero. Each power costs at most
$$
 c_k m(1+|u|h^{-k-2})
$$
steps with no enlargement of support. All factors below are based at the origin.

## 2. The countable family and separation

Take all finite ordered lists of these powered words with arbitrary rational parameters and signed planes and derivatives. Take all integers $b$ larger than the maximum of $k+2$ over the list, and use $m=\lfloor R_N/b\rfloor$ throughout a list. For the finitely many meshes with zero stride take the trivial loop. This defines the family in B. Along a jet-law subsequence, expectations of the corresponding traces tend to the means of
$$
 \mathrm{sc}\left(\prod_\alpha \exp(u_\alpha X_{I_\alpha}^{\rm lim})\right). \tag{17}
$$
To pass to expectations, choose a good tube at probability $1-\epsilon$, use the uniform approximation there and boundedness elsewhere, and send $\epsilon$ to zero.

These means determine the entire limiting orbit law. Products of real traces reduce to sums using
$$
 \mathrm{sc}(U)\,\mathrm{sc}(V)=
   (\mathrm{sc}(UV)+\mathrm{sc}(UV^{-1}))/2.
$$
Thus they determine every mixed moment of the countably many bounded scalar functions (17), hence their joint law by polynomial approximation on finite cubes. Using common stride in each longer list is permitted. Pointwise these functions separate orbits. Continuity extends rational parameters to real ones. Mixed derivatives at zero of two- and three-factor functions recover the negatives of all dot products and oriented triple products, using imaginary quaternion multiplication. Gram data give an isometry of spans. In full rank the triples fix orientation, and below full rank one can extend to a proper rotation using an unused direction. Every proper rotation is realized by quaternion conjugation. The same argument works for countably many vectors by fixing a basis in their span. For measurability one can restrict to compact orbit sets exhausting arbitrarily high probability for both candidate laws. On their finite unions a continuous separating map into the countable cube has continuous inverse on its image. Its full pushforward law then determines the original law. No moment interchange with derivatives of random unbounded variables has been used.

It follows that 2 implies 1 by tightness and uniqueness. Conversely 1 implies 2 by (16)–(17). By V we have 1 implies 4, and 4 immediately implies 3.

## 3. A fixed rational neighborhood

For 3 implies 1, compare any two jet subsequences. Choose a list and fix a sufficiently small positive rational side $h$ so that all the coordinate words fit in the given neighborhood. Use integer powers fixed at $\lfloor u/h^{k+2}\rfloor$ for that polygon. On the mesh use stride nearest to $h/a$. If the chosen rounding of the full polygon differs, the expectation error tends to zero for fixed $h$ by IV and V, applied to both approximations on the same configurations. This conclusion uses deterministic comparison after subselection on the good set, even without prior convergence of either law. All lengths here can depend on the fixed $h$.

By 3 the limiting expectations agree for this polygon. With the good bounds of IV **fixed first** on a neighborhood of the origin, the difference between its trace and the corresponding expression (17) evaluated on the mesh jets has limsup error at most $C h$ on the good event. This is (16) and the logarithm estimate, taking $a\to0$ first so the rounded side tends to $h$. The cost outside that event is at most $2\epsilon$. Let rational $h$ decrease to zero and then let $\epsilon$ decrease to zero. All the means (17) agree, proving 1 by separation. This proves B.

## 4. A shared length budget

For a fixed list of maximum order $k$, the step cost at the stride in §2 is
$$
 O_{\rm list,b}\!\left(\frac{N^2}{R_N}\,r_N^{-k}\right)
$$
when $R_N\to\infty$, $r_N\to0$. Thus (C) eventually admits every list, including each fixed concatenation. Compare two jointly selected subsequences with converging orbit marginals. The uniform discrepancy hypothesis forces equality of all limiting means (17), hence equality of orbit laws. Part V then gives equality of all corresponding finite loop-vector laws on such common subsequences. This proves sufficiency without assuming existence of an unconditional continuum limit.

[VII. Necessity](7-obstruction.md)
