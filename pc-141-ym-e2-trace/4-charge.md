# Part IV. Finite stress data with genuine translation generators

## 1. Statement

[Part III](3-resolution.md) deliberately uses pure improvements. Here we keep the actual translation charge. Prescribe **any finite list** of readings of connected stress Schwinger functions at separated points, of any finite orders. Allow tensor components, derivatives, and integration against smooth tests compactly supported off all coincidence diagonals. One may include ordinary moments at finitely many point configurations by including all their connected subcorrelations. Ratios of matched entries with nonzero denominators are then also matched. The proof uses the integer multiplicity construction of [my earlier YM-E5 control](https://github.com/DTitovAI/physics-commons-research/blob/a52f43490fed144f90c3a9fafe848a8954d0ee16/pc-141-ym-e5-short-time/3-control.md), replacing a special rank calculation for two components by an argument in the full derivative span.

* For canonical free stresses there is **one common table** of all the prescribed readings realized at every trace edge $2m$ with $0\le m\le b$, for any fixed $b>0$. The finite number of fields can be kept the same throughout the family, and the full Hamiltonian edge is $m$. These comparisons do not impose the trace asymptotic (10).
* Suppose a base theory with a genuine stress tensor, ultraviolet coefficient (10), and **positive trace edge** $M_*$ is given. There is then **one common table** in an enlarged class with the very same leading coefficient (10) and genuine stress generators, realized at every positive trace edge $2m$ with $0<m\le b$ for any fixed $0<2b<M_*$. There is no strictly positive lower bound for that table in this class. No gapless member of this second family is asserted.

The second statement is conditional, and the table is constructed. We do not prescribe its numerical values. Extra spectator fields change the theory. Neither statement implies the same ambiguity within the fixed field content, coupling and insertion labels of the Wilson construction.

## 2. Stresses

Use independent real Klein–Gordon fields of mass $m$ with signature $+---$ and the Wick tensor
$$
 T_{\mu\nu}^{(m,\xi)}=:\partial_\mu\phi\,\partial_\nu\phi:
 -\tfrac12\eta_{\mu\nu}:\big((\partial\phi)^2-m^2\phi^2\big):
 +\xi(\eta_{\mu\nu}\Box-\partial_\mu\partial_\nu):\phi^2: .
$$
The field equation implies conservation and
$$
 \Theta=(3\xi-1/2)\Box:\phi^2:+m^2:\phi^2: .
$$
The canonical charge is the translation generator. Indeed the spatial integral of the energy and momentum densities gives the second-quantized free energy and momentum by the plane-wave expansion. For local insertions the charge commutator can be cut off outside the causal shadow of the insertions by locality, with a smooth time average of integral one. Equivalently for the Euclidean flux identity, insert the tensor into a Wick contraction. On a propagator meeting the tensor, $(-\Delta+m^2)D_m=\delta$ collapses one line when taking the divergence, while the derivative on the other line differentiates the remaining contraction at that insertion. The two attachments give the derivative of the product by the Leibniz rule. For derivative fields differentiate the external coordinates, keeping the cutoff constant near the chosen point. For Wick products first take the point-split versions with their internal contractions removed. A cutoff constant on that cluster implements simultaneous translation, which annihilates the internal subtraction kernels. Taking the separated limit yields the same Ward flux. These computations use the Euclidean sign for the tensor fixed by the Ward convention. The improvement contributes no compact flux by commuting derivatives on the cutoff, and no net momentum by spatial differentiation. Sums in independent sectors translate all factors.

At $\xi=0$ the two-particle trace amplitude is proportional to $s/2+m^2$ for total squared mass $s$, strictly positive for $s>4m^2$ including the case $m=0$. The trace edge is $2m$. For $\xi=1/6$ and $m>0$ the trace is $m^2:\phi^2:$, with the same edge. Its separated pair $2m^4D_m(r)^2=O_m(r^{-4})$ leaves (10) unchanged after adding finitely many such fields. The estimate follows by bounding the scalar kernel by its massless one. At $m=0$ the improved trace vanishes, explaining the missing endpoint in the second statement.

## 3. Matching all components without a rank hypothesis

At fixed $\xi$ let $v(m)$ be the real vector of single-field readings, splitting complex entries. It extends continuously to zero and is real analytic for $m>0$. This follows from Wick expansion, the heat kernel in Part III §4 and uniform separation of the supports. Connected readings of sums of independent tensors add since any connected contraction uses just one field. This argument applies to all specified orders.

Let $U=\operatorname{span}\{v'(x):x>b\}$. Every annihilator of $U$ pairs to a constant with $v(x)$ for $x>b$, hence for all $x>0$ by analyticity and at zero by continuity. In particular all $v(b)-v(m)$ lie in $U$ and form a bounded set for $0\le m\le b$.

Choose $d=\dim U$ heavy masses $x_i>b$ with derivatives forming a basis. The map into $U$ given by
$$
 (y_i)\longmapsto\sum_{i=1}^d(v(y_i)-v(x_i))
$$
has invertible differential at $(x_i)$, so its image for $y_i>b$ contains a neighborhood of zero in $U$. For a **single sufficiently large integer** $k$ it contains $(v(b)-v(m))/k$ for all $0\le m\le b$. Thus
$$
 v(b)+k\sum_i v(x_i) = v(m)+k\sum_i v(y_i(m)).
$$
When $d=0$ the equality holds with empty sums. Take exactly these independent copies. The light field sets the edge. In the second assertion use the improved stress and add the same independent base sector to both sides. This proves both claims. The first statement gives an actual zero edge with a genuine charge, while the second tests quantitative inference with the leading UV coefficient retained.
