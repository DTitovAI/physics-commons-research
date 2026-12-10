# Sharp noise thresholds at maximal two-level negativity

Use the notation of the [main proof](README.md). For any rank-four projector $P$ on two qutrits,
$$
0\le \eta_2(P)\le \tfrac12 .
$$
Indeed, the partial transpose of a pure state of Schmidt rank at most two has at most one negative eigenvalue, $-ab$, where $a,b$ are Schmidt coefficients and $ab\le1/2$. Taking its trace against $0\le P\le I$ gives the bound.

Equality has a useful geometric description. Pick a minimizing vector and use its local Schmidt bases. Its two coefficients must be equal. Write $A,B$ for the local two-level spaces (conjugate the second space when passing through the partial transpose) and $S=A\otimes B$. The transposed test projector has eigenvalues $-1/2,1/2,1/2,1/2$ on $S$ and zero elsewhere. Saturation forces $P$ to contain its negative unit eigenvector and to kill the three positive eigenvectors. Thus
$$
P=q+L,\qquad
q\text{ a maximally entangled rank-one projector on } S,\qquad
L\text{ a rank-three projector on }S^\perp .
$$
Conversely every such $P$ has $\eta_2(P)=1/2$, by a maximally entangled test vector on $S$. Put $d=|a_\perp b_\perp\rangle$, where $a_\perp,b_\perp$ are unit vectors in the missing local dimensions.

**Theorem.** If $Ld=d$, the sharp uniform separability range of $I+tP$ within this class is $0\le t\le (1+\sqrt{17})/4$. If $Ld=0$, the sharp uniform range is $0\le t\le\sqrt2$. In both cases there are projectors outside every simultaneous diagonal sign basis. The condition means that there exists a maximizing pair of two-level spaces with the specified property. The theorem concerns separability of the given orientation.

## Four-dimensional local sectors

Let $U=A\otimes b_\perp$ and $V=a_\perp\otimes B$, so $S^\perp=U\oplus V\oplus\mathbb C d$. Write $\delta=1$ or $0$ for the eigenvalue of $L$ on $d$. Its restriction to $U\oplus V$ is a projection $M$ of rank $3-\delta$. Write its two diagonal blocks as $H,J$ and its off-diagonal block as $C$. In suitable local bases $u_i$ on $A$ and $v_i$ on $B$, $H,J,C$ are diagonal as blocks from the corresponding two-dimensional spaces, with entries $h_i,j_i,s_i$ and $0\le s_i\le1/2$. For a direct proof use
$$
CC^\dagger=H(I-H),\quad C^\dagger C=J(I-J),\quad JC^\dagger=C^\dagger(I-H).
$$
Diagonalize $H$. Its eigenvectors $x$ with $0<h<1$ pair with $C^\dagger x/\sqrt{h(1-h)}$, orthonormal eigenvectors of $J$ of eigenvalue $1-h$. Complete the unpaired parts with eigenbases in the two kernels.

Put $g_i=|u_i v_i\rangle$, $r_i=|u_i b_\perp\rangle$ and $c_i=|a_\perp v_i\rangle$. The coherence $t s_i$ joins $r_i,c_i$. On the local $2\otimes2$ space containing $g_i,r_i,c_i,d$, assign the actual diagonals $1+t h_i,1+t j_i$ at $r_i,c_i$ and assign nonnegative $x_i,y_i$ at $g_i,d$. Keep the coherence $ts_i$ between $r_i,c_i$. The resulting operator is positive because its middle principal block is a compression of $I+tM$. It is PPT whenever $x_i y_i\ge t^2 s_i^2$. In the indicated local bases the partial transpose sends this coherence to $g_i,d$. Thus each piece is separable. The remainder on $S$ is $I_S+tq-\sum_i x_i |g_i\rangle\langle g_i|$. Any unallocated diagonal on $d$ is a product term. [Two-qubit PPT theorem](https://arxiv.org/abs/quant-ph/9605038)

For $\delta=1$ put $k=t/2$ and take $x_i=1-k$, $y_i=t^2s_i^2/(1-k)$. The partial transpose of $q$ on $S$ has eigenvalues $\pm1/2$. Consequently the remainder on $S$ is positive and PPT, since the two subtracted product projectors are orthogonal both before and after partial transpose. There is enough diagonal on $d$ when
$$
\sum_i y_i\le\frac{t^2}{2-t}\le1+t.
$$
This is exactly $2t^2-t-2\le0$ for $t<2$. The remainder on $S$ is also a two-qubit separable operator.

For $\delta=0$ the rank-three projector on $U\oplus V$ has the form $M=I-ww^\dagger$. Its off-diagonal block has rank at most one. If it vanishes, the two uncoupled rows can be supplied directly. Otherwise only one $g$ is needed. Set $x=1-k^2$. On $S$, $q^\Gamma=F/2$ where $F$ is a Hermitian involution with nonnegative expectation on every product vector. Put $Y=I_S+kF$. For the product vector $g'$ obtained from $g$ by conjugating Bob's coordinate,
$$
\langle g'|Y^{-1}|g'\rangle
=\frac{1-k\langle g'|F|g'\rangle}{1-k^2}
\le\frac1{1-k^2}.
$$
The rank-one subtraction criterion gives $Y-x|g'\rangle\langle g'|\succeq0$. The untransposed remainder is positive since $x\le1$. Assign $y=t^2s_1^2/x\le k^2/(1-k^2)\le1$ for $t\le\sqrt2$, using the full unit budget on $d$. The uncoupled local diagonals are product terms.

## Sharpness and genuinely asymmetric members

Choose local levels $0,1,2$, write $d=|22\rangle$ and let $q$ be the singlet projector on levels $0,1$. For $\delta=1$, take $P$ to be the projector onto the qutrit antisymmetric subspace plus $dd^\dagger$. This is the known sharp APPT endpoint orientation. The partial transpose of $I+tP$ on $(|00\rangle+|11\rangle)/\sqrt2,\ |22\rangle$ has determinant $(1-t/2)(1+t)-t^2/2=1+t/2-t^2$, negative beyond $t_*$. For $\delta=0$, take $M=I_{U\oplus V}-ww^\dagger$ with $w=(|02\rangle+|20\rangle)/\sqrt2$. The principal block of the partial transpose on $00,11,22$ has unit diagonal, off-diagonals $-t/2$ from $00$ to each of the other two, and zero between $11,22$. Its least eigenvalue is $1-t/\sqrt2$. These examples supply entanglement at every $t$ above the respective threshold. [APPT endpoint](https://arxiv.org/abs/1405.5853) · [Previous sign-family sharpness](https://github.com/OpenRSI-Foundation/physics-commons/issues/430)

For asymmetric members choose instead the Bell vector on $S$ with coefficient matrix $\bigl(\begin{smallmatrix}3&4\\-4&3\end{smallmatrix}\bigr)/(5\sqrt2)$. In the $\delta=1$ branch take $M$ spanned by $(3|02\rangle+4|20\rangle)/5$ and $(4|12\rangle+3|21\rangle)/5$. In the $\delta=0$ branch omit $(3|02\rangle+4|20\rangle)/5$ from $U\oplus V$. The verifier checks a nonzero local commutator in each case. Thus applying local basis changes to the old sign family cannot account for the theorem.

For $0<\langle d|L|d\rangle<1$ the coherences with $d$ require a different allocation. The [general two-row construction](mixed.md) covers this entire remaining interval and also allows arbitrary pure $q$ on the local two-by-two sector.
