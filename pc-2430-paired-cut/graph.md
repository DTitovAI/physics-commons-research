# From the paired estimate to an invariant graph

Continue with [the preparation, cut and estimate (6)](proof.md). Let $P$ select $|k|^2<L$ and $Q=I-P$. Write $B=\nu A^\beta$. All modes in an eigenspace lie on the same side. Use the weighted trajectory and forcing norms

$$
 \|w\|_{\mathcal X}^2=\int_{\mathbb R}e^{2\theta t}\|D^{1/2}w(t)\|^2\,dt,\qquad
 \|g\|_{\mathcal Y}^2=\int_{\mathbb R}e^{2\theta t}\|D^{-1/2}g(t)\|^2\,dt .
$$

These are Hilbert spaces of weighted square integrable functions with values in $H^\beta,H^{-\beta}$ respectively. On a half-line use the restricted norm, denoted by an additional subscript. A source on the negative half-line is extended by zero when needed.

## Linear inverse

For $g\in\mathcal Y$ solve $(\partial_t+B)w=g$ by

$$
 (\mathcal T g)(t)=
 \int_{-\infty}^t e^{-B(t-s)} Qg(s)\,ds
 -\int_t^\infty e^{-B(t-s)} Pg(s)\,ds . \tag{7}
$$

Work coefficientwise. After multiplication by $e^{\theta t}$ the high kernel is $e^{-D_k t}$ on $t>0$, the low kernel $-e^{D_k t}$ on $t<0$, each zero on the other side. Their $L^1$ norms are $1/D_k$ and their $L^2$ norms $1/\sqrt{2D_k}$. Scalar Young and Cauchy–Schwarz followed by summation give

$$
 \|\mathcal T g\|_{\mathcal X}\le\|g\|_{\mathcal Y},\qquad
 \sup_t e^{\theta t}\|(\mathcal T g)(t)\|\le\|g\|_{\mathcal Y}/\sqrt2 . \tag{8}
$$

The weighted output is continuous in $H$ by approximation with finite-mode smooth sources and the second estimate. Homogeneous solutions in $\mathcal X$ vanish by the two opposite growth directions. On $t\le0$ a homogeneous solution with finite restricted norm has only low modes and norm $\|p\|/\sqrt2$ for terminal value $p\in PH$. These calculations also justify all uses of (7) with distributional forcing.

## The graph

For $p\in PH$ solve, on $t\le0$,

$$
 w(t)= e^{-Bt}p+
 \mathcal T\big[{\bf1}_{s<0}(f-N(w(s)))\big]\!(t). \tag{9}
$$

The fixed term in the forcing belongs to $\mathcal Y$ since $\theta>0$. By (6) and $N(0)=0$, the right hand side maps $\mathcal X_-$ to itself and contracts by $q$. The unique fixed point $w_p$ has a continuous trace, $Pw_p(0)=p$, and is a solution on each finite subinterval. The coefficient formulas imply the usual mild equation there since $N$ is bounded in $H^{-1}$. Conversely any backward solution with finite restricted norm and this terminal projection solves (9), by subtracting the particular solution and using the homogeneous characterization.

Let $\Phi(p)=Qw_p(0)$. First compare two fixed points in $\mathcal X_-$, then apply the trace estimate to the difference of their integrals. This gives

$$
 \|w_p-w_{p'}\|_{\mathcal X_-}\le
 \frac{\|p-p'\|}{\sqrt2(1-q)},\qquad
 \operatorname{Lip}(\Phi)\le\lambda:=\frac{q}{2(1-q)} . \tag{10}
$$

A trajectory on $\mathcal M=\{p+\Phi(p)\}$ extends backward by (9) and forward by global well-posedness. Any finite translation of it still belongs to $\mathcal X_-$ on the translated past. In the forward direction the extra finite piece has finite energy in $H^\beta$. Hence every translate has its trace on the graph. Backward translation also supplies a preimage for each positive time, so $S(t)\mathcal M=\mathcal M$. Complete $H$-bounded prepared trajectories belong to this graph: the energy inequality for the linear equation with bounded $H^{-1}$ right hand side bounds their integrated $H^\beta$ norms on each unit interval, and the weights sum on the negative past.

## Tracking from an arbitrary initial velocity

Let $u$ be the prepared forward trajectory with initial value $u_0$. Use $w=w_{Pu_0}$ on the negative half-line and put $a=u_0-w(0)=Qu_0-\Phi(Pu_0)\in QH$. Seek $y\in\mathcal X$ by

$$
 y=b+\mathcal T G(y),\qquad b(t)=-{\bf1}_{t>0}e^{-Bt}a,
$$

$$
 G(y)(t)=
 \begin{cases}
 N(w(t))-N(w(t)+y(t)), &t<0,\\
 N(u(t))-N(u(t)+y(t)), &t>0 .
 \end{cases}
$$

Here $\|b\|_{\mathcal X}=\|a\|/\sqrt2$. The differences have norm at most $q\|y\|_{\mathcal X}$ in $\mathcal Y$ and the map has the same Lipschitz constant, even though $u$ need not be weighted-integrable on the future. Thus $\|y\|_{\mathcal X}\le\|a\|/(\sqrt2(1-q))$. The jump of $y$ at zero is $-a$, because the integral has continuous trace. Consequently $w+y$ on the past and $u+y$ on the future glue to a single solution $v$, lying on $\mathcal M$ by its past. For every $t\ge0$, including the right trace,

$$
 \|u(t)-v(t)\|\le(1+\lambda)e^{-\theta t}\|Qu_0-\Phi(Pu_0)\|. \tag{11}
$$

Indeed the positive high semigroup term costs at most $e^{-\theta t}\|a\|$, and (8) supplies the rest. The last norm in (11) is bounded by $\sqrt{1+\lambda^2}\operatorname{dist}(u_0,\mathcal M)$ by comparison with any graph point. It is also at most $\|u_0-v(0)\|$ times the same factor.

The prepared flow is dissipative: bounded $F$ and Poincaré give an absorbing $H$ ball by energy. Smoothing on unit intervals gives a bound in $H^\sigma$ for $0<\sigma<2\beta-1$, hence asymptotic compactness. The graph contains the global attractor, also directly by (11) on its complete trajectories. Original trajectories are tracked forward after entering the agreement set. No assertion that the whole graph is invariant for unmodified dynamics outside this set is needed.

## A quantitative use of the graph

On the graph the low coordinates satisfy the closed, globally Lipschitz finite system
$\dot p=-Bp+Pf-PN(p+\Phi(p))$.
The projected nonlinearity is Lipschitz because $PA^{1/2}$ is bounded. Starting (9) at zero, its successive past trajectories $w^{(j)}$ approximate $\Phi$ by high traces at zero. For $j\ge1$, (8) gives

$$
 \|Qw^{(j)}(0)-\Phi(p)\|\le
 \frac{q^j}{\sqrt2(1-q)}\|w^{(1)}\|_{\mathcal X_-}.
$$

This is an analytic iteration estimate. The integral on an infinite past and the spatial modes have not been discretized. It gives neither a practical dimension at small viscosity nor a closure from second moments alone.
