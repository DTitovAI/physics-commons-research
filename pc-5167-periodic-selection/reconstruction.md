# Recovery of two continuous waves from the initial profile

**Denis Titov · Independent researcher · PC-5167**

## 1. Result

Fix a smooth strictly hyperbolic system with two conserved components near a point. Consider continuous periodic weak solutions on a closed time strip which **conserve** all smooth entropy pairs on a common small state neighbourhood. No convexity is required of these pairs. There is at most one such solution for each continuous datum. A contraction in the level variable, with no time integration, determines it. The same construction gives an exact existence test in this conservative class.

This part assumes **neither** genuine nonlinearity **nor** linear degeneracy, and uses no curvature, bounded variation or Hölder continuity hypothesis. We prove the link to the viscous problem separately in [selection.md](selection.md). In particular conservation in this section is a substantive hypothesis.

Our construction uses the two singular entropy families of the kinetic method. See [Ancona, Marconi and Talamini](https://arxiv.org/pdf/2502.12840) for the kinetic formulation and its isentropic case. We give the calculation to specify the normalization. The extra step here is to invert all the mass coordinates simultaneously and detect crossings using only initial data.

## 2. Densities and their resolution

Write $w=(w_1,w_2)$ for Riemann coordinates, with speeds $\lambda_1<\lambda_2$, state $u=U(w)$ and $Df\,U_{w_i}=\lambda_i U_{w_i}$. Such coordinates are obtained by taking a first integral of the opposite smooth eigenvector field in the state plane. Work on a small rectangle $I_1\times I_2$ with $I_i=[l_i,r_i]$, inside a slightly larger chart. Write $l=(l_1,l_2)$. The label space is the disjoint union of the two intervals, with Lebesgue measure on each. Use $p=(i,a)$ and $j\ne i$.

For every $p$ choose a **positive** smooth density $R_p$ and flux $S_p$ with
$$
 R_p(w_i,l_j)=1,\qquad S_p(a,w_j)=\lambda_i(a,w_j)R_p(a,w_j).
 \tag{1}
$$
Here and below a pair of arguments displayed in the order $i,j$ is assigned to those coordinates. For a general entropy $P$ compatibility requires
$$
 P_{ij}=\frac{\partial_j\lambda_i}{\lambda_j-\lambda_i}P_i+
         \frac{\partial_i\lambda_j}{\lambda_i-\lambda_j}P_j,\qquad
 Q_i=\lambda_i P_i ,
$$
where subscripts on $P,Q$ are partial derivatives. Thus prescribe
$$
 R_p(a,w_j)=\exp\int_{l_j}^{w_j}
        \frac{\partial_j\lambda_i(a,s)}{\lambda_j(a,s)-\lambda_i(a,s)}\,ds .
$$
Solving the compatible entropy equation on this pair of lines and normalizing the flux at their corner gives (1). Existence, smooth dependence and uniform bounds follow by integrating the mixed-derivative equation in each direction for the two first derivatives. The resulting coupled integral operator has Lipschitz constant bounded by the rectangle diameter times a uniform coefficient bound, and differentiated equations give the higher derivatives. For example the cross derivatives are already known from the right hand side, and the two pure second derivatives solve linear Volterra equations. The lines can be translated before parameter differentiation. All bounds used below remain uniform as the rectangle shrinks, with $R_p$ uniformly close to one.

For every smooth entropy pair one has the resolution
$$
 (P,Q)(w)=(P,Q)(l)+
 \int k_P(p)\,\mathbf1_{\{w_i>a\}}(R_p,S_p)(w)\,dp,\qquad
 k_P(i,a)=P_i(a,l_j).
 \tag{2}
$$
Indeed differentiating the integrals gives the entropy identity even at the moving integration limits, precisely by (1). The density agrees on the two base edges by $R_p(w_i,l_j)=1$ and consequently throughout by uniqueness of the integral equation. The flux then agrees by its constant. This argument also proves that an integral with arbitrary smooth weights gives a smooth pair. All pairs extend to the slightly larger chart by using oriented integrations from the base edges. If the given states lie in a small ball one may take an enclosing rectangle and restrict these smooth tests to the ball.

Set
$$
 c_p=R_p(l),\quad d_p=S_p(l),\quad
 K_{pq}=k_{R_p}(q),\qquad
 \delta=\sup_p\int |K_{pq}|\,dq.
$$
Here $c_p=1$. Shrink the original chart so that $\delta<1/4$. This smallness depends only on the system. There is no factor involving the time horizon or the derivative of the data.

## 3. Initial integrals and the closed equation

Write $w^0=w(u_0)$ and define increasing bi-Lipschitz lifts and nondecreasing one-Lipschitz functions
$$
 B_p(x)=\int_0^x R_p(w^0(s))\,ds,\qquad
 G_p(y)=\int_0^y\mathbf1_{\{w_i^0(B_p^{-1}(s))>a\}}\,ds.
$$
For each spacetime point solve
$$
 \boxed{\quad Y_p(t,x)=c_p x-d_p t+\int K_{pq}G_q(Y_q(t,x))\,dq .\quad} \tag{3}
$$
The right side maps continuous functions of the label on the two intervals to continuous functions of the label. Under the integral the functions are jointly measurable, including at plateaux of $w^0$. Continuity in $p$ follows from the kernel. The contraction constant is at most $\delta$. Fixed-point iteration has sup error at most $\delta^n/(1-\delta)$ times the first change after $n$ iterations from any starting guess. Equation (2) integrated at time zero gives $Y_p(0,x)=B_p(x)$.

**Necessity.** For a continuous conservative solution, let $Y_p$ be the potentials with gradient $((Y_p)_t,(Y_p)_x)=(-S_p,R_p)$ normalized by $Y_p(0,0)=0$. Existence on the lift follows from zero divergence by integration on rectangles, with continuous extension to the endpoints. They are $C^1$ and increasing bi-Lipschitz in space. By the smooth-weight observation following (2), testing with arbitrary weights and taking a countable dense family of spacetime tests proves for almost every $p$ that
$$
 \partial_t(\chi_p R_p)+\partial_x(\chi_p S_p)=0,\qquad
 \chi_p=\mathbf1_{\{w_i(t,x)>a\}}.
$$
Testing with $\varphi(t,Y_p(t,x))$ changes the equation into time independence of $\chi_p$ in the $Y_p$ coordinate. The initial indicator is recovered for almost every level by continuity and dominated convergence, since non-null initial level sets are at most countable on a period. Thus the potential for this pair is $G_p(Y_p)$ with the same normalization. Its derivatives follow by the one-variable absolutely continuous chain rule and spatial bi-Lipschitz invertibility. Equation (2) for $(R_p,S_p)$ gives (3), first in derivatives and then by the normalization. In particular the potentials are fixed by the datum.

The potentials of all smooth pairs, including the two original conserved variables, are now determined by
$$
 \mathcal P_{P,Q}(t,x)=P(l)x-Q(l)t+\int k_P(q)G_q(Y_q(t,x))\,dq .
 \tag{4}
$$
Their spatial derivatives give the solution uniquely, first almost everywhere and then everywhere. We also have quantitative stability for initial data with the **same** system and rectangle. For example on any fixed compact set of $(t,x)$ the ranges of (3) lie in a common $[-L,L]$ by contraction and $G_q(0)=0$. For two data sets
$$
 \sup_p|\Delta Y_p|\le
 \frac{1}{1-\delta}\int\sup_p|K_{pq}|\,
        \sup_{|s|\le L}|\Delta G_q(s)|\,dq. \tag{5}
$$
The same estimate in (4) controls all measured integrals of conserved variables, using differences of potentials at the two endpoints. No derivative estimate for the recovered profile is asserted by (5).

## 4. Exact test for existence in the continuous conservative class

Equation (3) can always be solved, even if no such solution exists. Its output is Lipschitz in spacetime by contraction and strictly increasing onto in space. In fact for $h>0$ the sup norm of the spatial change is at most $h/(1-\delta)$ and each change is at least $h(1-2\delta)/(1-\delta)$. Set $M_p=B_p(1)$. Then
$$
 G_p(y+M_p)=G_p(y)+G_p(M_p),\qquad Y_p(t,x+1)=Y_p(t,x)+M_p
$$
by periodicity and the identity at zero time. Compute
$$
 X_i(t,s)=Y_{(i,a)}(t,\cdot)^{-1}(B_{(i,a)}(s)),\qquad a=w_i^0(s).
 \tag{6}
$$
These continuous lifts commute with translation by one. **The exact criterion is that for each time under consideration both $s\mapsto X_i(t,s)$ are strictly increasing.**

For necessity the indicator transport in Section 3 also holds with the opposite strict sign for almost every level. At an initial point with value $a$ approach it in level from each side by good levels $b$. Transport of the strict-sign neighbourhood of the initial point under $Y_{i,b}$ gives the corresponding closed inequality everywhere in its transported interior, by continuity. Pass to the limit in $b$. This gives $w_i(t,X_i(t,s))=w_i^0(s)$ even at exceptional levels. Two different levels cannot meet and equal levels cannot meet by strict increase of their common potential. This proves necessity, including for a profile constant on intervals.

For sufficiency let
$$
 w_i(t,x)=w_i^0(X_i(t,\cdot)^{-1}(x)).
$$
It is continuous by continuity and strict increase of the lifts. At fixed $(t,x)$ the continuous function
$$
 a\mapsto w_i^0(B_{(i,a)}^{-1}(Y_{(i,a)}(t,x)))-a
$$
has exactly one zero, $w_i(t,x)$, by (6) and injectivity. It is positive below and negative above that zero, by the endpoint signs. For simplicity take the initial range strictly inside the rectangle. Thus $G'_p(Y_p)=\chi_p(t,x)$ almost everywhere in $(p,t,x)$, using the lower spatial slope bound and Fubini. Differentiate (3) weakly in spacetime. The derivatives are given almost everywhere in the three variables by
$$
 Y_x=c+K(\chi Y_x),\qquad Y_t=-d+K(\chi Y_t).
$$
By (2) and contraction in the essential sup norm these equal $R(w)$ and $-S(w)$. The same computation on (4) gives gradient $(-Q(w),P(w))$ for every smooth pair, so the continuous reconstruction is a conservative solution with the prescribed initial trace. This argument also shows the reconstruction stays in the rectangle generated by the two initial invariant ranges.

## 5. A test over one finite time cycle for a global question

A continuous periodic conservative solution on the half-line has an extra constraint. Define
$$
 m_p=G_p(M_p)/M_p,\quad g_p(y)=G_p(y)-m_p y,\qquad
 D=(I-Km)^{-1}d,\quad V_p=D_p/M_p
$$
with $m$ acting by multiplication. The $g_p$ are bounded periodic functions of period $M_p$. Since $M=c+KmM$, (3) implies
$$
 Y_p(t,x)=M_p x-D_p t+O(1)
$$
uniformly in all variables, by applying $(I-Km)^{-1}$ to the bounded remainder. Consequently each label in (6) travels at mean speed $V_{(i,w_i^0(s))}$. Two labels of the same family initially less than one period apart remain ordered at distance at most one, so these speeds must coincide for all levels in the attained interval of each family. Denote the two common values by $V_1,V_2$. As the chart shrinks, $V_{(i,a)}$ is uniformly close to the reference speed $\lambda_i$, by (1), $c=1$ and the small kernel norm. Hence $V_2>V_1$.

Conversely, **if the common-speed check passes, testing (6) just for**
$$
 0\le t\le T_*=(V_2-V_1)^{-1}
$$
**suffices for all times**. Indeed set $h=V_1 T_*$ and $L_p=M_p h-D_p T_*$. On attained levels in the two families these shifts are respectively zero and $-M_p$. On unattained levels $G_p$ is linear with slope $m_p$. In all cases
$$
 G_p(y+L_p)=G_p(y)+m_p L_p.
$$
Since $L=ch-dT_*+KmL$, contraction in (3) gives $Y_p(t+T_*,x+h)=Y_p(t,x)+L_p$. Therefore $X_1(t+T_*,s)=X_1(t,s)+h$ and $X_2(t+T_*,s)=X_2(t,s)+h+1$. Strict order on one cycle repeats. The recovered state is periodic up to the common spatial translation. The test concerns all labels and times in a compact interval, not just a finite sample of them.

The common-speed check, the one-cycle test and sufficiency are for entropy-conserving motion. The deduction for a continuous subsequential viscosity limit is a uniqueness implication only. In particular the cycle test does not assert that a given conservative solution is attained by viscosity. $\square$
