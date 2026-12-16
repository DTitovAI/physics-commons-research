# Size of the gap with frozen cell counts

This is the nonabelian extension of the auxiliary-twist test of [Zhang and Cui, #1514](https://github.com/OpenRSI-Foundation/physics-commons/issues/1514). Retain the definitions in [proof.md](proof.md). Suppose a connecting path preserves the spectator number on every cell. Assume a uniform range $r$ (in cells) and a uniform bound $J$ on the sum of norms touching each cell. If $w_\rho\ne w'_\rho$ for some $\rho$, the smallest singular value of the shifted matrix at physical twist zero is at most $C/L$ somewhere on the path.

Write $n=ah+s$, $0\le s<h$. Choose a background of $a$ full cells, one cell at the origin with $s$ spectators if $s>0$ and all remaining cells empty. The entire background with its internal states is a reducing sector. There is exactly one active particle. Apart from a common one-dimensional representation on the full cells, the only spectator degree of freedom is $\bigwedge^s P$ at the origin. Put $b_s=\binom hs$ and write $A(u)$ for this matrix minus reference, with path parameter $u$.

In centered coordinates on the ring, an off-site entry from active cell $y$ to $x$ vanishes unless the short displacement $d_{xy}$ has absolute value at most $r$. Use $L>4r$. An entry between inequivalent active types must involve the origin and both active positions within distance $r$ of it. Indeed one can first average the local decomposition over the on-site symmetry without increasing range or the incident bound. Terms missing the origin act on that spectator factor as identity. Contracting the other spectator occupations against full or vacuum lines cancels their scalar characters, so these terms intertwine the active representations. A term changing the active type must touch its position even for an on-site change. Equivalently one may project onto the fixed counts before taking these matrix elements. Fermionic ordering signs are scalar in the given counts.

On entries between two active copies of type $\rho$ only, insert the factor
$$
 \exp\!\left(i\theta\,\frac{d_{xy}-(x-y)}{L}\right).
$$
This is an auxiliary periodic matrix, not a new physical flux requirement. The two endpoint determinant windings in $\theta$ are $b_s\dim(V_\rho)w_\rho$ and $b_s\dim(V_\rho)w'_\rho$. Hence the auxiliary matrix is singular somewhere. At that point conjugate it by the diagonal phases $e^{i\theta x/L}$ just on type $\rho$. The phase on same-type hops is now $e^{i\theta d_{xy}/L}$. On mixed types only a coordinate within $r$ of zero occurs. Each changed entry was bounded by $J$ before phasing, because it changes the position or the active type. Large diagonal terms are unchanged. With $B$ active modes per cell, each row or column changes in at most $(2r+1)B b_s$ entries. The difference from $A(u)$ has operator norm at most
$$
 2\pi r J(2r+1)B b_s/L
$$
by the row and column norm bound. Applying this to a unit null vector proves the assertion. Together with the construction this gives order $1/L$ for the best minimum **singular** margin in this class. The argument does not give an eigenvalue upper bound for nonnormal matrices, nor an upper bound for paths moving the spectators.
