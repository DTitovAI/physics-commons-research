# The weak coupling limit of the priced telegraph pulse problem

Denis Titov · PC-91498 · proposed partial result

## 1. Result and range

Use the notation of [the problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91498). Put $c=\sqrt{1-\eta^2}$ and $\kappa=c^2v^2/2$. Write
$$
 P=(1-p)/\kappa,\qquad Q=(1-q)/\kappa.
$$

**Theorem 1.** Fix any compact subset of $(0,1)^2$ for $(P,Q)$. There is a $v_0>0$ such that for all $0<v<v_0$, all $0<\eta<1$ and all these prices, the optimum is a single pair $(a_*,b_*)$, unique. Every finite positive word satisfies
$$
 N G_* - (\log\rho(U)-pX-qY)
 \ \ge\ C\kappa\sum_{j=1}^N [H(a_j-a_*)+H(b_j-b_*)],\qquad
 H(t)=\min(t^2,|t|),
 \tag{1}
$$
where $G_*$ is that pair's advantage and $C>0$ is uniform. There is no lower dwell cutoff, upper period cutoff or dependence of $v_0$ on $N$. Equivalently one can use any compact set of prices in units of $1-\alpha$, decreasing $v_0$ if necessary. Indeed $(1-\alpha)/\kappa=1+O(v^2)$ uniformly, by expanding the real part of the square root at zero. The remainder after the quadratic term has a factor $1-\eta^2$ by analyticity and vanishing at $\eta=\pm1$. Thus the prices in the theorem are admissible.

**Theorem 2.** For $\eta=9/10,\ P=3/10,\ Q=1/10$ and all sufficiently small positive $v$, no two fixed positive Hermitian norms give a sharp bound by separately maximizing each priced dwell norm as in §6 of [Zhang and Cui](https://github.com/DelicateNorman/telegraph-pulse-pairs/blob/f6dc13157d28ef6eeb7eca372c6a7f74032a4af3/proof.pdf). This excludes arbitrary choices of the two forms for that argument.

The cited note proves the comparison near equal rates, at symmetric switching and around specific asymmetric examples. Theorem 1 allows any fixed interior fractional imbalance in the weak coupling limit. Theorem 2 separates the conclusion from one possible certificate. General finite coupling remains open here.

## 2. A scalar state with a uniform analytic perturbation

An orthogonal basis change diagonalizes the real part of the generator and takes the signed generator to
$$
 A_y=\begin{pmatrix}1+i\eta vy&icvy\\ icvy&-1-i\eta vy\end{pmatrix},
 \qquad y=+1,-1.
$$
Choose the sign of the second basis vector accordingly. Write the second component divided by the first as $icv w/2$. The differential equation and the first component's logarithmic derivative become
$$
 \dot w=2(y-w)-2i\eta v y w+\kappa y w^2,\qquad
 \dot u_1/u_1=1+i\eta v y-\kappa y w.                  \tag{2}
$$
For complex $|v|\le 1/10$, the disk $|w|\le2$ is forward invariant and distances contract by at least the factor $e^{-t}$ in time $t$. On its boundary the outward radial derivative is at most $-2+4|v|+2|v|^2<0$. The difference equation has coefficient of real part at most $-2+2|v|+2|v|^2<-1$. These bounds also hold on a slightly enlarged disk. Hence each positive cyclic word has a unique periodic trajectory there, holomorphic in $v$ by iteration or the implicit function theorem. For real $v$ the first component grows in modulus on this trajectory, since $1-2\kappa>0$. The resulting eigenvalue dominates by determinant one.

For a list of times $t=(a_1,b_1,\ldots,a_N,b_N)$ put
$$
 F_v(t)=-\int y w\,dt_{\rm clock},\qquad
 J_v(t)=PX+QY+\Re F_v(t).
$$
The integral runs round the periodic trajectory. The actual advantage is $\kappa J_v$. Conjugation sends real $v$ to $-v$, so the real part in this expression extracts the even Taylor coefficients.

## 3. A global scalar deficit

First set $v=0$ in the scaled model. The state $x=w$ is real and lies strictly between $-1$ and $1$ on a periodic trajectory with both signs. Denote the value before the $j$th plus dwell by $l_j$ and after it by $u_j$. Allow auxiliary prices $P',Q'$ in a fixed compact subset of $(0,1)^2$. Write $J_0'$ for the objective using them. Define
$$
 f(x)=\frac{P'-x}{2(1-x)}+\frac{Q'+x}{2(1+x)}
 =\frac{P'+Q'+(P'-Q')x-2x^2}{2(1-x^2)} .
$$
There are two simple roots $-1<L<0<R<1$. The function is positive between them. Changing variables separately on both types of arcs and reindexing lower endpoints in the cyclic sum gives both identities
$$
 J_0'=\sum_j \int_{l_j}^{u_j} f(x)\,dx
     =\sum_j \int_{l_{j+1}}^{u_j} f(x)\,dx .
$$
The optimal single interval is $[L,R]$ with gain $D=\int_L^R f$. The times are
$$
 a_0=\tfrac12\log\frac{1-L}{1-R},\qquad
 b_0=\tfrac12\log\frac{1+R}{1+L}.                         \tag{3}
$$

For any $l<u$ in the state interval, each of the two quantities
$$
 H\left(\tfrac12\log\tfrac{1-l}{1-u}-a_0\right),\qquad
 H\left(\tfrac12\log\tfrac{1+u}{1+l}-b_0\right)
$$
is bounded above by a uniform constant times the loss $D-\int_l^u f$. Near $(L,R)$ the loss is a positive definite quadratic to leading order, and the two time functions have bounded derivatives. Away from this neighborhood the loss is uniformly positive because it is the integral of $|f|$ over the symmetric difference with $[L,R]$. More explicitly a sequence with vanishing loss must cover every compact subinterval of the positive region up to a vanishing length and include vanishing length of each adjacent compact negative interval. This forces endpoint convergence, also along converging price subsequences. For unbounded times, near $+1$ the negative part dominates a constant times $1/(1-x)$, and near $-1$ it dominates a constant times $1/(1+x)$. Integrals of the corresponding time densities outside those neighborhoods are bounded. This proves the assertion uniformly. Averaging the two cyclic identities yields
$$
 ND-J_0'(t)\ge C_0\sum_j[H(a_j-a_0)+H(b_j-b_0)].         \tag{4}
$$
## 4. Uniform perturbation of the deficit

For a reference list $t^*$ repeating any pair from a compact subset of $(0,\infty)^2$ put $\Delta_i=t_i-t_i^*$. We claim that
$$
 \left|F_v(t)-F_v(t^*)-\nabla F_v(t^*)\cdot\Delta\right|
 \le C_1 \sum_i H(\Delta_i),\qquad |v|\le1/10.           \tag{5}
$$
The estimate is for complex $v$, with a constant independent of the list length.

For each sign use the endpoint map $T_i(w,t_i)$ in (2) and the arc integral $B_i(w,t_i)$ defining $F_v$. On bounded time intervals all first and second derivatives are bounded on the disk by the flow equation and its variational equations. For arbitrary time, $|B_i|\le2t_i$ and the endpoint stays bounded. At the reference trajectory use subscripts $w,t$ for derivatives. There is a bounded two-periodic list of complex numbers $\lambda_i$ solving
$$
 \lambda_i=B_{i,w}+\lambda_{i+1}T_{i,w},
$$
because $|T_{i,w}|\le e^{-t_i^*}$ and reference times are bounded below. No conjugation is used for this holomorphic derivative.

Let $e_i$ be the difference of the actual and reference input states. Call a step good if $|\Delta_i|\le d_0$, where $d_0$ is the smaller of 1 and half the uniform lower bound on the reference times. For good steps,
$$
 |e_{i+1}|\le e^{-d_0}|e_i|+C_2|\Delta_i|.
$$
Squaring gives a coefficient strictly below one on $|e_i|^2$ with a larger constant on $\Delta_i^2$. A bad step has $|e_{i+1}|\le4$ and $H(\Delta_i)\ge d_0^2$. Summing cyclically proves $\sum|e_i|^2\le C_3\sum H(\Delta_i)$.

Subtract from the actual sum of arc integrals the reference sum, adding the telescoping terms $\lambda_{i+1}e_{i+1}-\lambda_i e_i$. On good steps the coefficient of $e_i$ cancels, leaving $(B_{i,t}+\lambda_{i+1}T_{i,t})\Delta_i$ with remainder bounded by $C_4(|e_i|^2+\Delta_i^2)$. On bad steps the corresponding remainder is bounded by $C_5(1+|\Delta_i|)\le C_6 H(\Delta_i)$. The linear coefficients are the gradient, as follows by taking all increments sufficiently small. For a direct bound, use the squared estimate on the good steps in the telescoping sum, with no subdivision of the bad steps. This proves (5). In particular the two gradient entries repeat and equal the single-pair derivatives.

Cauchy's coefficient estimate for (5), followed by averaging $v$ and $-v$, now bounds the same linearization remainder for $\Re F_v-F_0$ by $C_7 v^2\sum H(\Delta_i)$ for real $|v|\le1/20$. This extra factor is needed for lists arbitrarily close to repetition.

## 5. Aligning the contacts

For the original $P,Q$ take the positive stationary pair of the scaled perturbed objective near (3). It exists uniformly for small $v$ and differs from (3) by $O(v^2)$. Indeed (4) gives negative definite Hessian for a single pair, the flow is smooth in the times near the reference and the periodic fixed point has derivative denominator bounded away from zero. Apply the implicit function theorem and compactness, including $0\le\eta\le1$ in the scaled equation.

Take this perturbed pair as the reference $(a_*,b_*)$. In the scalar model choose $P',Q'$ so that its periodic endpoints are exactly the two roots. This is possible since the sum and difference are prescribed by $P'+Q'=-2LR$ and $P'-Q'=2(L+R)$ and the endpoints vary smoothly. The new prices differ by $O(v^2)$ and stay in a compact interior set. At repetition both objectives have vanishing gradients for every $N$. Their difference consists of linear price terms and $\Re F_v-F_0$. By (5) with the extra factor, their deficits differ by at most $C_7v^2\sum H(\Delta_i)$. Choose $v_0$ with $C_7v_0^2<C_0/2$. Equation (4) proves (1). In particular,
$$
 G_*/\kappa=(R-L)-(1-P)a_0-(1-Q)b_0+O(v^2)
$$
using the original roots and times from (3). This follows by integrating the scalar equation, or by integrating $f$.

## 6. An obstruction for all pairs of fixed Hermitian norms

Suppose a sharp certificate exists. Write $J=e^{a_* A_+}, K=e^{b_* A_-}$ and $x=(1,r)^T$, $y=(1,s)^T$ for the input and switched eigenlines, so $Jx$ is proportional to $y$ and $Ky$ to $x$. The matrices in these coordinates are complex symmetric. Thus $y^T$ is a left eigenvector of $KJ$, and $x^T$ of $JK$. The eigenvalue is simple and $d=|x^T y|>0$.

Normalize the two forms $M_1,M_2$ to determinant one by separate positive scalings, which do not change the sum of their priced log norm suprema. Denote the two suprema by $d_1,d_2$ with $d_1+d_2=G_*$. Equality on the expanding orbit makes $x$ a maximizing vector for $KJ$ in form $M_1$, with induced norm equal to the eigenvalue modulus. The singular vector equation gives $M_1x$ proportional to $\bar y$, and likewise $M_2y$ proportional to $\bar x$. At dwell zero, by continuity and determinant one, both log norms are the same number $h$ with
$$
 \tfrac12\operatorname{tr}(M_1^{-1}M_2)=\cosh(2h),\qquad 2h\le d_1+d_2.
$$
Every such first form has the representation
$$
 M_1=m\bar y y^T+\frac{1}{md^2}(-\bar r,1)^T(-r,1),
 \qquad m>0.
$$
Indeed take $m=x^*M_1x/d^2$, subtract the first term and use the kernel and determinant. Interchange $x,y$ and $r,s$ for $M_2$ with scalar $n$. Expanding the trace gives
$$
 \frac{n}{m}\frac{|x^Tx|^2}{d^2}+
 \frac{m}{n}\frac{|y^Ty|^2}{d^2}+
 (mn+1/(mnd^4))|s-r|^2 .
$$
Applying AM–GM twice, with $z=(s-r)/(1+rs)$, yields
$$
 \cosh G_*\ge |1+z^2|+|z|^2\ge 1+2(\Re z)^2,
 \qquad |\Re z|\le\sinh(G_*/2).                        \tag{6}
$$

Write $w=x_{\rm sc}+iv h_{\rm sc}+O(v^2)$ on the selected orbit, with $x_{\rm sc}$ the scalar solution at the original times. The time shifts are $O(v^2)$, and (2) gives $\dot h_{\rm sc}=-2h_{\rm sc}-2\eta y x_{\rm sc}$. With $E=e^{-2a_0}, D_b=e^{-2b_0}$, integration on the two arcs gives the upper minus lower endpoint difference
$$
 \Delta h=2\eta\frac{(1-R)a_0(1-D_b)-(1+L)b_0(1-E)}{1-ED_b}.
$$
For example on the plus arc the endpoint is $E h_{\rm in}-\eta(1-E)+2\eta(1-R)a_0$. Hence $\Re z=-cv^2\Delta h/2+O(v^3)$. Dividing (6) by $cv^2/2$ and taking the limit forces
$$
 |\Delta h|\le\frac c2 [(R-L)-(1-P)a_0-(1-Q)b_0].
$$
For the parameters in Theorem 2, $L=-2/5,\ R=1/2,\ E=5/14,\ D_b=2/5$. The left side exceeds $0.046$ while the right is below $0.028$. The strict separation is certified in [check.py](check.py) by a rational logarithm series. This contradiction along any sequence $v\downarrow0$ proves Theorem 2.

The smallness threshold in Theorem 1 is existential. The proof uses uniform contraction and a perturbation of the scalar deficit. It gives neither a certificate for arbitrary $v$ nor a counterexample to the proposed comparison there.
