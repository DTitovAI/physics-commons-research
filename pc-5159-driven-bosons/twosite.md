# Obstruction to a pure exponential bound from the first period

Consider the open dimer $L=N=2$. The odd doublon state decouples. In the ordered even basis $|1,1\rangle,(|2,0\rangle+|0,2\rangle)/\sqrt2$ put
$$
 A=\begin{pmatrix}0&-2J_0\\-2J_0&U\end{pmatrix},\qquad
 B=\begin{pmatrix}0&-2\delta J\\-2\delta J&0\end{pmatrix}.
$$
The Hamiltonian is $A+B\cos(2\pi v)$ with $v=t/T$. Set $a=2\pi$, $d_0=\sqrt{U^2+16J_0^2}$, and write $W=e^{iTA}U_F$ for the interaction-picture propagator in this block.

Expanding the interaction-picture insertion gives $B+iTv[A,B]-T^2 v^2[A,[A,B]]/2+O(T^3)$. The cosine has zero moments of degrees zero and one, and second moment $2/a^2$. On $0<w<v<1$ the integrals against $\cos(av)\cos(aw)$ of $v$ and $w$ are $-1/(4a^2)$ and $1/(4a^2)$, by integrating the inner cosine and using symmetry. The all-$B$ terms vanish because the period integral vanishes. Hence the ordered exponential gives
$$
 W=1+\frac{iT^3}{a^2}C+O(T^4),\qquad
 C=[A,[A,B]]+\tfrac14[[A,B],B].
$$
In the displayed basis
$$
 [A,C]_{12}=2U\delta J\,(U^2+16J_0^2-4J_0\delta J)=:b .
$$
The magnitude of that entry of a real antisymmetric two-by-two matrix is invariant under real orthogonal conjugation. Thus $|C_{+-}|=|b|/d_0$ in the real eigenbasis. Let $w_->w_+$ be the two individual Gibbs probabilities normalized in the whole three-state sector, with $w_\pm=e^{-\beta(U\pm d_0)/2}/(e^{-\beta U}+2e^{-\beta U/2}\cosh(\beta d_0/2))$. The two transition probabilities agree by unitarity. The energy increment per site after a single period is
$$
 \frac{(w_- - w_+) b^2}{2 d_0(2\pi)^4}\,T^6+O(T^7).
$$
Its coefficient is positive whenever $0<|\delta J|<J_0<U/10$ and $\beta>0$. This refutes a volume-uniform pure exponential estimate for the bare increment (or rate) required to start at step one. It says nothing adverse about an exponential window with a power-law endpoint allowance. Finite-size reversible oscillations can create a one-step increment without long-time absorption.
