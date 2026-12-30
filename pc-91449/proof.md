# Critical return of a step through one slow exclusion bond

Denis Titov · PC-91449

## Result

Use exactly the continuous-time symmetric exclusion process of [proposal #14122](https://github.com/OpenRSI-Foundation/physics-commons/issues/14122). In time $T=N^2$ the bond between $-1$ and $0$ rings at rate $\gamma=\Gamma/N$, fixed throughout the run, all other nearest-neighbor bonds at rate one. Initially the negative half-line is occupied and the rest vacant. Write $Z_N=e^{\gamma T}$ times the probability of return to this step.

Let $p_v(x)=\exp(-x^2/(4v))/\sqrt{\pi v}$ for $v>0,x\ge0$. Let $\mathcal K$ on $(0,1)$ have kernel $p_{|u-v|}(0)$, with eigenvalues $\lambda=\lambda_1>\lambda_2\ge\cdots\ge0$. Put $g=\Gamma_c=1/\lambda$. Normalize the positive leading eigenfunction $\phi$ by $\int_0^1\phi^2=1$. It is symmetric about $1/2$. Define

$$
 F_s(x)=\int_0^s p_v(x)\phi(s-v)\,dv,\qquad
 F=F_s,\quad G=F_{1-s}.
$$

Define

$$
 V(s)=2\int_0^\infty F(x)^2 G'(x)^2\,dx
       +2g\{F(0)G(0)^3+F(0)^2G(0)^2\},\qquad
 B=\int_0^1 V(s)\,ds .
 \tag{1}
$$

Here the prime denotes a space derivative. We have $0<B<\infty$ by positivity, Gaussian tails and $\int_0^\infty |\partial_x p_v(x)|\,dv=1$ for $x>0$.

The constant from the unrestricted comparison is as follows. Let $q_u(i)$ be the transition probability from zero to $i$ at time $u$ for the continuous-time walk on the nonnegative integers with rate one along each available bond. Put $q_u=q_u(0)$ and

$$
 D_0=2\int_0^1 q_u^2\,du+2\int_1^\infty(q_u^2-1/(\pi u))\,du-2/\pi,\qquad
 C_*=\exp\left(\frac{g^2D_0}{2}-\frac32+
              \sum_{j\ge2}\sum_{k\ge3}\frac{(g\lambda_j)^k}{k}\right).
$$

My answer is the following limit, locally uniform even for complex $\xi$ by analytic continuation of the finite-size functions.

$$
 \boxed{\displaystyle
 \lim_{N\to\infty}N^{-1/2-2g^2/\pi}\, Z_N(g+\xi/\sqrt N)
 =\frac{C_*}{g}\int_0^\infty
          \exp\left(\frac{\xi r}{g^2}-B r^2\right)\,dr .}
 \tag{2}
$$

### Attribution and approach

Xinglang Zhang and Zhiqing Cui in their [analysis accompanying the question](https://github.com/DelicateNorman/slow-bond-return/blob/6f7334c61247bdbf09197b13521386069b4d1bb8/proof.pdf), §§2–7, derive the Gaussian comparison, the unrestricted normalization $C_*$ and local boundedness for the window. I use these results and give the details relevant here, with the time coordinate rescaled. The local exclusion error in their (8) is central.

The new step is to keep one side of a time cut exact. The positive comparison on the other side yields both an evolution equation and an integrated bound for moving a particle in the exact-to-comparison ratio. This permits replacing contacts in the evolution equation by empirical averages even though the ratio can depend on the whole configuration. The random variable left by the empirical averages has an exponential law before exclusion. Exclusion multiplies this law by the Gaussian factor in (2).

For background on current large deviations see [Sharma et al.](https://arxiv.org/abs/2405.00654) and [Saha et al.](https://arxiv.org/abs/2605.26069). No large-deviation formula for current is assumed here.

## 1. Comparison at a cut

First take $\xi=-a$, with $a>0$ fixed. Time letters $s,t$ below are fractions of $T$, with $s+t=1$ at a cut. Write $a_s$ for the true law at time $sT$ multiplied by $e^{\gamma sT}$. Configurations are finite sets of holes $X$ on the left (site $-1-i$ indexed by $i$) and particles $Y$ on the right. Their common size is $n$. With $L_0$ the reflecting exclusion generators added together and $W$ swapping boundary bits $00\leftrightarrow11$ and fixing the other two possibilities, set $H=L_0+\gamma W$. Then $\partial_s a_s=T H a_s$ and $a_0$ is concentrated on the empty pair. The operator is symmetric.

Use commuting variables $x_i,y_i$. For the time interval $(0,sT)$ put

$$
 P_s(u,i)=q_u(i),\qquad Q_s(u,v)=q_{|u-v|},\qquad
 C_s=\gamma P_s^*(I-\gamma Q_s)^{-1}P_s,\qquad
 b_s=\exp\sum_{j\ge2}\gamma^j\operatorname{Tr}(Q_s^j)/j .
$$

Set $B_s=b_s\exp(x^T C_s y)$, and write $A_s=[B_s]$ for its array of square-free coefficients. Thus $A_s(X,Y)=b_s\operatorname{per} C_s[X,Y]$. Write $\langle\ ,\ \rangle$ for the ordinary sum of products on sets, and $\langle\ ,\ \rangle_!$ for the full coefficient pairing with weight $\alpha!\beta!$ on indices $(\alpha,\beta)$, allowing all multiplicities. In particular a square-free factor eliminates every repeated index of its own species.

We recall three identities and bounds.

* Rows and columns of $C_s$ decrease entrywise with distance. With $M_i=\sum_j C_s(i,j)$, uniformly for $s\le1-\epsilon$,

$$
 M_i\le C_\epsilon e^{-i/N},\qquad
 0\le M_i-M_{i+1}\le C_\epsilon N^{-1}e^{-i/N},
 \qquad C_s(0,0)\le C_\epsilon (1+\log N)/N .
 \tag{3}
$$

Also $\sup_i M_i\le C\sqrt{s}$ for $s\le1/2$.

* The comparison satisfies $\partial_s A_s=T(H A_s+R_s)$ with $0\le R_s\le [B_s U_s]$, so $0\le a_s\le A_s$. Put $x=x_0,y=y_0$ in boundary factors only, $u_i=(C_s y)_i$, $v_i=(C_s x)_i$, $u=u_0,v=v_0,c=C_s(0,0)$. Then
$$
\begin{split}
 U_s={}&\sum_{i\ge0}\left[x_ix_{i+1}(u_i-u_{i+1})^2+
 y_i y_{i+1}(v_i-v_{i+1})^2\right]\\
 &+\gamma\{x(2cu+u^2v)+y(2cv+uv^2)+2xy(c+uv)\}.
\end{split}
\tag{4}
$$
The exact excess of $[B_s U_s]$ over $R_s$ is
$$
 \gamma[B_s xy (u^2v^2+4cuv+2c^2)] .
 \tag{5}
$$

* For $s+t=1$, define $S_s=C_s(I-C_t C_s)^{-1}$. For a monomial $x_I y_J$ with lists of length $r$,
$$
 \frac{\langle B_s,B_t x_I y_J\rangle_!}{b_1}
    =\operatorname{per} S_s[I,J],\qquad
 S_s=\gamma P_s^*[(I-\gamma Q_1)^{-1}]_{ss}P_s.
 \tag{6}
$$
In the second identity the past time interval is parametrized backwards from the cut. The empty permanent is one.

Here are details behind the formulas. The walk is a full-line walk folded about $-1/2$. Its boundary probability equals $\int_{-2}^2 e^{-u z^2}\sqrt{1-z^2/4}\,dz/\pi$, hence is at most $1/\sqrt{\pi u}$ and equals this plus $O(u^{-3/2})$ at infinity. Differences $q_u(i)-q_u(i+1)$ are nonnegative by the heat equation for the differences. Their integrals up to time $sT$ equal $\Pr_0(X_{sT}>i)$ for the reflecting walk, bounded by $C e^{-i/N}$ by full-line exponential moments. Summing in $i$ bounds $\int_0^{sT} q_u(i)\,du$ by $CN e^{-i/N}$.

In macroscopic coordinates $Q_1/N$ is unitarily equivalent to $K_N$ with kernel $Nq_{N^2|u-v|}$. Its distance in norm to $\mathcal K$ is $O(1/N)$ by the row integral of the absolute difference. Both kernels are positive semidefinite by exponential mixture, compact by diagonal truncation, with simple leading eigenvalue by strict positivity. Their squares have kernels bounded by $C(1+|\log |u-v||)$, by splitting the convolution at twice the distance. Thus the squares map $L^2$ boundedly to $L^\infty$ uniformly. In particular the normalized top eigenfunctions $\phi_N$ are uniformly bounded and converge in $L^2$ to $\phi$. The positive $\phi$ is continuous up to the endpoints by translation continuity of the integrable kernel applied to a bounded function. The symmetry follows by simplicity. For $s\le1-\epsilon$ the restricted norm times $\Gamma$ is at most $\sqrt{1-\epsilon}$, so the time resolvent applied to one is bounded uniformly by expanding two terms and using the square estimate. These facts give (3) by summation, with the diagonal estimate from $\int_0^T q_u^2\,du=O(1+\log N)$.

For (4), in microscopic time the covariance satisfies
$$
 \dot C=D C+C D+\gamma(I+C)e_0 e_0^T(I+C),\qquad
 \dot b/b=\gamma C(0,0)
$$
with $D$ the reflecting generator. These follow by reversing the time arguments in the series for $C$ and differentiating the exterior heat factors and the integration limits. A boundary hit in the series separates its two adjacent strings, including empty strings. The trace series gives the scalar equation by cyclic symmetry. Equivalently the unrestricted derivative acts by the two free walk operators $(D x)\cdot\partial_x,(D y)\cdot\partial_y$ and $\gamma(xy+x\partial_x+y\partial_y+\partial_x\partial_y)$. On a doubly occupied neighboring pair of the same species the discrepancy is exactly the squared difference in (4). For boundary coefficients $b_{ij}$ in $x,y$, the additions to the true action divided by $\gamma$ at $00,10,01,11$ are $0,2b_{21},2b_{12},2b_{11}+4b_{22}$. The right side of (4) includes $4b_{22}$ twice, giving (5) on expanding the exponential. Positivity follows directly from these entries.

For (6), the off-diagonal time block is $P_s P_t^*$ by the walk semigroup. Schur complementation gives the inverse block and
$b_1/(b_s b_t)=\det(I-C_t C_s)^{-1}$. In the latter identity the linear traces cancel between the full time interval and its diagonal blocks. Equivalently use the regularized determinant defined by the trace series above. Pairing against $B_s/b_s$ is complex Gaussian integration with covariance $C_s$, since the factorials count all matchings. The exponential in $B_t$ changes the covariance to $S_s$ and contributes the determinant. These identities follow first for finite truncations by Gaussian integration and block elimination, then by Hilbert-Schmidt convergence of the time blocks and trace-norm convergence of spatial covariances. The full time resolvent is positive definite with a strict gap for each sufficiently large $N$ at $\xi=-a$. Polynomial insertions also follow by monotone summation of the coefficients.
## 2. Cut profiles and the random amplitude

Until the end-point estimates, take $s,t$ bounded away from zero. All statements of convergence on those cuts also hold along any sequence $s_N\to s\in(0,1)$ with the corresponding profiles. Let $\mathcal K_t$ denote the restricted time operator on $(0,t)$. Put
$$
 c_t(x,y)=g\langle p_\cdot(x),(I-g\mathcal K_t)^{-1} p_\cdot(y)\rangle,\qquad
 \alpha=\frac{g}{\lambda a}.
$$
At an axis use the integral version by monotone limits, allowing a singularity at the corner. Define $F,G$ as in (1). Then
$$
 G=c_t F,\quad F=c_s G,\quad
 m(s)=\int_0^\infty F G>0,\quad
 m'(s)=g(G(0)^2-F(0)^2).
 \tag{7}
$$
Indeed restricting $\phi=g\mathcal K\phi$ to the future interval leaves the past source $g\int p_v(x)F(x)\,dx$ by the heat semigroup. Applying the future resolvent then integrating with $p_v(y)$ gives the first equality. Interchange past and future for the second. Also
$$
 m(s)=\int_0^s\!\int_s^1 \phi(u)\phi(v)p_{v-u}(0)\,dv\,du.
$$
Differentiating the cut gives $\phi(s)(G(0)-F(0))$ since the common corner has integrated size $O(|ds|^{3/2})$. Use $\phi(s)=g(F(0)+G(0))$.

The discrete limits needed below are
$$
 \sqrt N\,S_s(i,j)\longrightarrow\alpha F(x)F(y),\qquad
 N C_t(i,j)\longrightarrow c_t(x,y)
 \quad (i/N\to x,\ j/N\to y).
 \tag{8}
$$
The second limit excludes $(0,0)$. Also $\sqrt N\,S_s$ is entrywise bounded even at end cuts. On bounded spatial rectangles $N C_t(i,j)$ is bounded below by a positive constant. For $x>0$,
$$
 N\sum_j [C_t(i,j)-C_t(i+1,j)] F(j/N)\longrightarrow -G'(x).
 \tag{9}
$$

Here are justifications including control near the axis. Write $p^N_v(i)=Nq_{N^2v}(i)$. It is bounded by $(\pi v)^{-1/2}$, converges to $p_v(x)$ for fixed $v>0$, and for $i/N$ bounded away from zero the convergence is uniform down to $v=0$ on compact time intervals. For detail, Fourier inversion for the full-line walk has factor $\exp[-2N^2v(1-\cos\theta)]$. Scale $\theta$ by $1/N$ and use Gaussian domination for $v$ bounded away from zero, then fold. To control small $v$ for $i\ge\eta N$, monotonicity bounds $N q_{N^2v}(i)$ by $C_\eta$ times the probability of distance at least $\eta N/2$, which tends to zero uniformly as $v\downarrow0$ by the second moment.

The scaled expression for $N C_t$ is $\Gamma\langle p^N_\cdot(i),(I-\Gamma K_{N,t})^{-1}p^N_\cdot(j)\rangle$. For the argument away from zero we may use uniform convergence and the bounded-function inverse from (3), with convergence of kernels in absolute row integral. This proves the second limit, using the integrable majorant on the other argument. Changing the interval endpoint by $o(1)$ changes the kernel integral by $o(1)$ uniformly, or one may rescale the interval to unit length. The direct inner product on a time interval away from zero gives the lower bound. For $S_s$ use (6). The top projection contributes
$$
 \frac{\Gamma}{\sqrt N(1-\Gamma\|K_N\|)}
 \left(\int_0^s p^N_v(i)\phi_N(s-v)\,dv\right)
 \left(\int_0^s p^N_v(j)\phi_N(s-v)\,dv\right)
$$
to $\sqrt N S_s$. The remainder is $O((1+\log N)/\sqrt N)$ uniformly by the spectral gap on the complement and the column norm. The integrals converge by boundedness near time zero and $L^2$ convergence elsewhere. This proves (8).

For (9) the time source is $\sum_j q_{N^2v}(j)F(j/N)$, which converges uniformly to $\int p_v(y)F(y)\,dy$ including the initial value $F(0)$ by uniform continuity and the second moment at small times. Apply the time resolvent. The positive measures $N(p^N_v(i)-p^N_v(i+1))\,dv$ converge on $[0,t]$ to $-\partial_x p_v(x)\,dv$ for $x>0$, since their cumulative functions are the walk tails above $i$ by §1, converging to $\int_x^\infty p_v(y)\,dy$. This proves (9). In (3) and (9) sums restricted to $j>KN$ have the same bounds on row sums and row differences with an extra factor $C e^{-K}$, by applying the bounded resolvent to the walk tail. For $i\ge\eta N$ one has $\sup_j [C_t(i,j)-C_t(i+1,j)]=o(1/N)$ uniformly on compact scaled ranges by (8) and this tail estimate.

### Full pairing as a probability

Let $\nu_s$ be the probability on multiplicities given by the full pairing in (6) divided by $b_1$. Include a latent multiset of edges from the expansion of the **future** exponential. An edge $(i,j)$ contributes $C_t(i,j)x_i y_j$. If it occurs $l$ times its coefficient includes $1/l!$. Let $\mathcal M_N$ be this edge counting measure at $(i/N,j/N)$ divided by $\sqrt N$. Its total mass is $n/\sqrt N$, $n$ now counting with multiplicity. Then
$$
 \mathcal M_N \ \Longrightarrow\
 R\,F(x)c_t(x,y)F(y)\,dx\,dy,\qquad R\sim{\rm Exp}(\text{mean }\alpha).
 \tag{10}
$$

We will need a weighted version. Insert $x_I y_J$ in $B_t$ for lists of length $r$ and multiply the full pairing by $N^{r/2}/b_1$. Keep the same definition of the edge measure, excluding the inserted marks. This gives a finite measure, with limiting law in (10) multiplied by
$$
 R^r\prod_{\ell=1}^r F(x_\ell)F(y_\ell),
 \qquad x_\ell=\lim I_\ell/N,\quad y_\ell=\lim J_\ell/N .
 \tag{11}
$$
Convergence includes all fixed moments of counts divided by $\sqrt N$, on rectangles with boundary of zero limiting area and on the full quadrant.

To verify, mark $q$ additional ordered distinct edge occurrences. For specified indices the factorial moment, before normalizing the observed counts by $\sqrt N$, is
$$
 N^{r/2}\prod_{l=1}^q C_t(i_l,j_l)\,
  \operatorname{per} S_s[I\sqcup(i_l),J\sqcup(j_l)] .
$$
This follows by removing the selected factors from the exponential, with all factorials retained. Apply (8) and sum, dividing by $N^{q/2}$. The permanent contributes the factor $(q+r)!\alpha^{q+r}$ after scaling out its rows, exactly $E R^{q+r}$. The Riemann sums with weights $C_t(i,j)/N$ are tight by (3) and symmetric tail bounds. Rows or columns in a strip of scaled width $\eta$ have total weight $O(\eta+1/N)$ there. This handles the singular corner. Repeated occurrences in ordinary moments give lower orders. These estimates also bound every fixed moment uniformly. Moment determinacy follows from the exponential moment near zero of the limiting total mass with the polynomial bias (11), applied to each finite list of counts. This proves the assertions, including them for moving compact marks by passage to subsequences.

## 3. The true factor and its dissipation

On square-free configurations put $f_s=a_s/A_s$ for $s>0$ and set it to zero on repeats. Thus $0\le f_s\le1$. The mixed law is $\mu_s=f_s\nu_s$ on multiplicities, of mass at most one. Write $w_s=A_s A_t/b_1$ on sets. The following estimate is important because a bounded arbitrary factor in (10) could select configurations containing an adjacent pair.

$$
 \int_{\epsilon}^{1-\epsilon}\sum_{z,z'} w_s(z) H(z,z')
       \frac{A_s(z')}{A_s(z)}(f_s(z')-f_s(z))^2\,ds\le N^{-2}.
 \tag{12}
$$

The sum is over directed nontrivial transitions on sets. Indeed differentiate $\sum_z a_s^2 A_t/(A_s b_1)$. Using (4) and symmetry, the derivative divided by $T$ is the negative of the sum in (12), minus
$\sum_z f_s^2(R_s A_t+A_s R_t)/b_1$.
This second term is nonnegative before subtraction. The differentiated quantity is between zero and one. The algebra follows by expanding $2f_s H(A_s f_s)-f_s^2 H A_s$ against $A_t$, then moving $H$ from $A_t$ to $A_s f_s^2$. For fixed $N$ all these sums and differentiations are justified on compact cuts by (6), (3), finite count moments, and the polynomial bound (4). In particular the outgoing off-diagonal sums cost $O(n+1)$ at fixed $N$, and incoming ones are bounded in the same integrated pairing by symmetry. One may integrate the nonnegative squared differences by exhaustion.

## 4. Replacement of individual contacts

We need at most **two fixed sites in total**. Let $r=1,2$. Consider a sum of monomials $P=x_I y_J$ with lists of length $r$, all in $[0,KN]$ and distinct within each species. At most two of the $2r$ slots are fixed, independently of time. The remaining $l$ slots are summed with nonnegative weights $w_{IJ}(s)\le C N^{-l}$. The diffuse sites stay at least $\eta_0 N$ to the right of any fixed site of their own species if that species has both types. This last separation will only be needed with a fixed site at zero. A family with all slots diffuse is allowed.

For a bounded continuous test $\psi(s,z)$ put $z_N=n/\sqrt N$, $r_N=z_N/m(s)$. We claim that
$$
 \begin{split}
 &\frac{N^{r/2}}{b_1}\sum_{I,J} w_{IJ}(s)
       \langle a_s,\,[B_t P]\,\psi(s,z_N)\rangle\\
 &\quad=\left(\sum_{I,J}w_{IJ}(s)
     \prod_{\ell=1}^r F(I_\ell/N)F(J_\ell/N)\right)
        \int \psi(s,z_N)\,r_N^r\,d\mu_s+o(1).
 \end{split}
 \tag{13}
$$
The error tends to zero in $L^1(ds)$ on $[\epsilon,1-\epsilon]$, uniformly in the fixed positions and weights subject to the stated constants. We can thus take further convex combinations with time-independent coefficients or integrate against coefficients bounded by such summable envelopes. In particular we do not move a fixed site as a function of time inside (12).

**Moving a mark.** On allowed bases (two sets $z$ avoiding the inserted marks of their respective species) the weight before the bounded factor $f_s\psi$ in the left side is
$$
 w(z;I,J)=N^{r/2} A_t(z) A_s(z+I,J)/b_1,
$$
where $z+I,J$ means the configuration obtained by inserting both lists. Its total is bounded by (6). Move one $x$ mark from $i$ to $i+1$, avoiding other $x$ marks. Exchange those two positions in the base too. This is a bijection on allowed bases. If $i+1$ is vacant in the base, the base is unchanged and $A_s$ decreases. If occupied, the full configuration is unchanged and $A_t$ increases. For clarity, the weights in this moving argument are for a single list before multiplication by $w_{IJ}$. For the first case, the sum of decreases is at most the difference of the two unrestricted marked masses $N^{r/2}\operatorname{per} S_s[I,J]$. Indeed the factorial pairing with a marked monomial evaluates derivatives of $B_s$ with respect to the marks. Replacing one derivative by the difference between consecutive rows gives a coefficientwise nonnegative array by the permanent formula, including repeated base indices. Keeping only the allowed vacant moves gives the claimed bound. Hence this part telescopes over a move of $h$ steps to the right. For $h\le 6\delta N$ it has limsup tending to zero as $\delta\downarrow0$, by (8) and uniform continuity of the limiting profiles.

For the blocked case remove the blocking base particle. Its contribution to the change of the base coefficient is obtained from
$$
 B_t\sum_j(C_t(i,j)-C_t(i+1,j))y_j .
$$
The full configuration also has the extra $x_{i+1}$ beside the original marks. Extending the sum to the full pairing with this extra pair gives a bound $C N^{r/2} N^{-(r+1)/2}/N$ by (3), (6), (8). Thus the sum of absolute weight changes along such a move, summed over bases, vanishes in this double limit uniformly in the cut. The argument for $y$ is the same.

**Moving the factor.** First restrict to bases of size at most $D\sqrt N$ having at least $\rho\sqrt N$ edges with *both* ends in $[\eta N,KN]$ in every matching. The omitted initial weight can be made arbitrarily small uniformly on interior cuts by taking $D,K$ large and $\rho,\eta$ small, enlarging $K$ to contain the marks as well. Indeed in the full marked measure (11) the limiting base size divided by $\sqrt N$ is $R m(s)$ with no atom at zero. The expected scaled number of endpoints outside a large compact subinterval of $(0,\infty)$ is arbitrarily small by (3) and the moment calculation. If this number is less than half the size, every matching has at least half its edges in the interval. These bounds hold for square-free allowed bases by domination. In one move through a block each displaced base particle moves left by at most one, so the compact interval may simply be enlarged to $[\eta N/2,(K+1)N]$ along the move.

For every such base and all intermediate marks,
$$
 A_t(z+I,J)\ \ge\ c N^{-r/2} A_t(z).
 \tag{14}
$$
In each base matching choose $r$ ordered distinct compact edges $(i_l,j_l)$ and replace each by $(i_l,J_l),(I_l,j_l)$. This map is injective because the new edges at each marked pair recover the old one. Each replacement costs at most a factor $C N$ by the upper bound for $N C_t$ on the compact interval and the positive lower bound on bounded rectangles. There are at least $c N^{r/2}$ choices.

Follow each base through the bijections above. To compare endpoint expectations, take on each path the minimum of its weights along the move. The cost of replacing either endpoint weight by the minimum is bounded by the summed absolute changes already estimated. Bad starting bases cost only their initial mass times a bounded factor. On good paths, for a nonblocked step with old and new full configurations $z_1,z_2$, the minimum weight is at most
$$
 C N^r A_t(z_1) A_s(z_2)/b_1
$$
by using the new weight, the unchanged base, and (14) at the old position. The configuration at each step determines its base, and different steps use different physical bonds. Blocked steps leave $f_s$ unchanged.
Now sum over all **diffuse** marks before applying (12). Keep fixed the initial and final positions of the mark being moved, independently of the diffuse marks. For a given directed hop at a given configuration there are at most $(D\sqrt N+r)^l$ choices for the diffuse marks, since they are present in that configuration. Each choice determines the current base uniquely. Including $w_{IJ}$, the factor multiplying the directed conductance in (12) is at most
$$
 C N^r N^{-l}(D\sqrt N+r)^l\le C' N,
$$
because $2r-l\le2$. Applying Cauchy–Schwarz to the sum of absolute increments of $f_s$, weighted by the minimum path weights and $w_{IJ}$ and integrated over interior times, therefore costs at most
$$
 C\sqrt{h}\sqrt{N\,N^{-2}}.
$$
The first factor uses the bounded summed mass at each of the $h$ steps. The count test stays constant along a move. If successive moves involve different species, restart the good-base truncation at the beginning of each move. There are at most two moves. Take $h\le 6\delta N$, send $N$ to infinity and then $\delta$ to zero, holding the good-base cutoffs fixed until after this estimate. We did not assert the corresponding replacement for four fixed sites.

**After averaging.** Move fixed marks to the right by independent uniform integer displacements of order $\delta N$. If two fixed marks have the same species, move the rightmost first by between $4\delta N$ and $5\delta N$, then the leftmost by between $\delta N$ and $2\delta N$. For single marks use the latter displacement. Take $\delta<\eta_0/10$. No other mark of the same species is crossed. The preceding estimates apply successively for every choice of these displacements, keeping the other fixed marks fixed at each step. The new weights $\widetilde w_{IJ}$ are bounded by $C_\delta N^{-2r}$. The change on the proposed right side of (13) tends to zero in the double limit by continuity and the moment bounds.

For clarity, the fully averaged formula needs no convergence assumption on these weights. Under the full matching probability (10), set
$$
 U=N^{r/2}\!\!\sum_{\text{ordered distinct edge occurrences }(I_j,J_j)}
       \frac{\widetilde w_{IJ}}{\prod_j C_t(I_j,J_j)},\qquad
 A=\sum_{I,J}\widetilde w_{IJ}\prod_j F(I_j/N)F(J_j/N).
$$
The sum includes only tuples with nonzero weight. Removing those occurrences from the exponential proves that the averaged left side of (13) is $E_{\nu_s}[f_s\psi U]$ exactly. We have
$$
 E_{\nu_s}(U-A r_N^r)^2=o(1)
 \tag{15}
$$
at fixed $\delta$. If positions repeat across two lists, (6) still gives the full permanent with repeated rows or columns. Indeed the disjoint-occurrence terms in $E U^2$ cancel their $C_t$ factors, leaving $N^r$ times the double weighted sum of the $2r$-pair permanents of $S_s$. By (8) this is $(2r)!\alpha^{2r} A^2+o(1)$. A summand in $U$ is bounded by $C_\delta N^{-r/2}$ by the compact lower bound for $N C_t$. Terms sharing at least one occurrence in $U^2$ thus cost $O_\delta(N^{-r} E(1+n)^{2r-1})=o(1)$. For $E[U r_N^r]$ the marked formula (11) gives $(2r)!\alpha^{2r} A+o(1)$, since the count includes the $r$ marks and their scaled number vanishes. Finally $E r_N^{2r}\to(2r)!\alpha^{2r}$ by (10). All limits are uniform on interior cuts by the sequence formulation of (8)–(11). This proves (15) and hence (13), since $|f_s|\le1$.

## 5. Evolution of the mixed law

Let $\psi$ be a smooth count test with bounded derivatives and compact count support, or the constant one. Write $\psi_n=\psi(s,n/\sqrt N)$. Symmetry gives
$$
 \frac d{ds}\int\psi_n\,d\mu_s
 =\int\partial_s\psi_n\,d\mu_s+
 \frac{T}{b_1}\langle a_s,\gamma[W,\psi] A_t-\psi R_t\rangle ,
 \tag{16}
$$
with $\psi$ acting by multiplication. In particular the untested mass is decreasing. We evaluate the last two terms on compact interior intervals. In what follows $u_i,v_i,c$ in the polynomial expressions use **$C_t$**.

### Loss due to contacts

For $r$ pairs, each monomial of coefficient one costs at most $C_r N^{-r/2}$ by domination and (6). Thus the boundary terms containing $c$ in (4) after multiplication by $T$ cost $O((1+\log N)/\sqrt N)$. The excess in (5) costs $o(1)$ by the same bound, including its three-pair monomial. For the remaining boundary terms, $T\gamma=\Gamma N$ and $r=2$. Apply (13) with fixed sites at zero and the remaining marks distributed by row zero of $C_t$. One may first keep those diffuse sites in $[\eta N,KN]$, where their separate weights are $O_\eta(1/N)$ by (8). The discarded total row mass tends to zero with $\eta\downarrow0$ and $K\uparrow\infty$. At the lower end, the time source for a strip of width $\eta$ is bounded by $\min(1,C(\eta+1/N)/\sqrt v)$. Applying the resolvent and integrating against $p^N_v(0)$ gives a vanishing upper bound in the successive limits. Indeed the direct term uses dominated convergence. For the rest apply the kernel to this source, which tends to zero uniformly after one application by splitting off a small diagonal strip, and use the bounded resolvent. At infinity use (3). Repeated indices of the same species have zero square-free term and negligible weight after truncation. Since $\sum_j C_t(0,j)F(j/N)\to G(0)$, the boundary coefficient multiplying $\int\psi_n r_N^2\,d\mu_s$ is
$$
 2g F(0)G(0)^3 + 2g F(0)^2G(0)^2 .
$$

For the first bulk sum put $d_i(j)=N(C_t(i,j)-C_t(i+1,j))$. After scaling, the two fixed marks are $x_i,x_{i+1}$ and the two diffuse $y$ slots have factors $d_i(j)$, with outer weight $1/N$ for the sum over $i$. Indeed $T=N^2$ and the two-pair normalization in (13) is $N$. The bound $\sum_j d_i(j)\le C_\epsilon e^{-i/N}$ permits restriction to $\eta N\le i\le KN$ at vanishing cost in the successive limits. On this range the scaled measures $d_i(j)$ have uniformly vanishing mass near $j/N=0$ as the width tends to zero. To see it, apply the strip source just used to the measures $N(p^N_v(i)-p^N_v(i+1))\,dv$ from (9). Their mass near time zero vanishes uniformly for $i/N\ge\eta$ by the walk-tail identity. On a compact interval of $j/N$ away from zero we have $d_i(j)\le C/N$ by that same representation, since the individual source $q_{N^2 v}(j)$ is then uniformly $O(1/N)$. The tails are controlled after (9). Discarding $j=l$ in the two $y$ slots makes negligible difference for the limiting sum since $\sup_j d_i(j)=o(1)$ there. We can now use (13) with all indicated cutoffs fixed and send them away after taking the limit. Equation (9) gives
$$
 \frac1N\sum_i F(i/N) F((i+1)/N)
          \left(\sum_j d_i(j) F(j/N)\right)^2
 \ \longrightarrow\ \int_0^\infty F^2 G'^2.
$$
The second species adds the same quantity. Consequently in $L^1$ on compact time intervals
$$
 \frac{T}{b_1}\langle a_s,\psi R_t\rangle
   = V(s)\int\psi_n r_N^2\,d\mu_s+o(1).
 \tag{17}
$$

### Count transport

The commutator has a forward difference of $\psi_n$ at configurations with boundary bits $00$, and a backward difference at $11$. Use Taylor expansion with first term $\pm\partial_z\psi(s,z_N)/\sqrt N$. For $11$ the weight from the opposite side is $[xy B_t]$. For $00$ it is $[B_t(c+uv)]$ restricted to configurations with those bits vacant, by taking $\partial_x\partial_y B_t$. Both weights have pairing against $a_s$ divided by $b_1$ bounded by $O(N^{-1/2})$ by (3), (6). Hence the Taylor remainder after multiplying by $T\gamma$ vanishes. The $c$ term also vanishes after the first-order scaling.

The vacancy restriction on $[B_t uv]$ can now be dropped. For example the terms with $x$ present are bounded by pairing against $x\partial_x(B_t uv)$. Dividing the latter by $B_t$ gives $xu^2v+xuc$ since $\partial_x B_t=u B_t$ and $\partial_x v=c$. Here $x$ in the prefactor is $x_0$. By (6) its normalized pairing costs $O(1/N+c/\sqrt N)$, negligible after multiplying by $\sqrt N$. The same holds for $y$. Thus (13) for one pair, with the same row truncations as above, gives
$$
 \frac{T\gamma}{b_1}\langle a_s,[W,\psi] A_t\rangle
 =g(G(0)^2-F(0)^2)\int r_N\partial_z\psi(s,z_N)\,d\mu_s+o(1)
 \tag{18}
$$
in the same integrated sense. This sign also follows from (7) by checking the drift of the free count.
## 6. Initial and terminal cuts

For $0\le u\le1/2$,
$$
 \frac{T}{b_1}\langle R_u,A_{1-u}\rangle\le C_a.
 \tag{19}
$$
Indeed use (4) at the short side $u$, the all-cut bound on $S_{1-u}$ in (8) and (3) for $C_u$. Two pairs cost $O(1/N)$ in (6). The sum of squared row differences is $O(1/N)$, and the boundary terms have an extra $\gamma$. Terms with one pair have the extra factor $c=O((1+\log N)/N)$. This proves (19) with no inverse gap for the long side other than the isolated top mode.

Let $\mathcal S_u=\exp(uT H)$. Positivity and the comparison give $\mathcal S_u A_v\le A_{u+v}$ whenever $u+v\le1$. In particular for $s\le1/2$ Duhamel and (19) yield
$$
 b_1^{-1}\langle A_s-a_s,A_{1-s}\rangle
 =\frac T{b_1}\int_0^s\langle R_u,\mathcal S_{s-u} A_{1-s}\rangle\,du
 \le C_a s .
$$
The $\nu_s$ mass lost by restricting to sets at this cut also tends to zero uniformly as $s\downarrow0$. For instance the expected sum of second falling factorials of the $x$ multiplicities is bounded by
$$
 \sum_i \frac{\langle B_s x_i^2 ((C_s y)_i)^2,B_t\rangle_!}{b_1}
 \le \frac{C_a}{N}\sum_i M_i^2\le C_a\sqrt{s}
$$
by differentiating the past exponential, (6), (3) and the small-$s$ row bound. Treat $y$ in the same manner. Thus $\|\nu_s-\mu_s\|_{\rm TV}\le C_a\sqrt s$. At $s\ge1/2$ the other short-side estimate is
$$
 0\le \mu_s(1)- Z_N/b_1
 = b_1^{-1}\langle a_s,A_{1-s}-a_{1-s}\rangle\le C_a(1-s),
 \tag{20}
$$
using symmetry and $\langle a_s,a_{1-s}\rangle=Z_N$. In (20) $\mu_s(1)$ denotes mass.

Now fix $0<s_0<s_1<1$. Let $\chi$ be a smooth compactly supported function on the nonnegative axis. In (16) use
$$
 \psi(s,z)=\chi(z/m(s))\exp\left[-(z/m(s))^2\int_s^{s_1}V(v)\,dv\right].
$$
Equations (7), (17), (18) cancel every leading term, since
$\partial_s\psi+(z/m)m'\partial_z\psi=(z/m)^2 V(s)\psi$. These tests have the required continuous time derivative and bounded count derivatives on this interval. Therefore
$$
 \int\chi(r_N)\,d\mu_{s_1}
 =
 \int\chi(r_N)\exp\left[-r_N^2\int_{s_0}^{s_1}V\right]\,d\mu_{s_0}+o(1)
$$
with $r_N$ evaluated at each respective cut. One can remove the cutoff by (10) and domination at both fixed cuts. Replace the initial measure by $\nu_{s_0}$ at cost $O_a(\sqrt{s_0})$ for tests bounded by one. Use (10) there and (20) on the other side. Taking $N\to\infty$ first, then $s_0\downarrow0,s_1\uparrow1$, gives
$$
 Z_N/b_1\longrightarrow E\exp(-B R^2).
 \tag{21}
$$

**Check under reversal of the cut.** If both factors are restricted to single occupation at a cut, the logarithmic correction suggested by the leading contact density is $-R^2 J(s)$ with $J(s)=\int F^2 G^2$. Independently of this interpretation, the formulas obey exactly
$$
 J'(s)=V(s)-V(1-s),\qquad J(0)=J(1)=0 .
$$
Indeed $\partial_s F=\partial_x^2 F$, $\partial_s G=-\partial_x^2 G$ in the interior, and $F'(0+)=G'(0+)=-\phi(s)$ by the one-sided heat flux. Integrating by parts gives the bulk difference and the boundary term $2\phi(s)(F(0)G(0)^2-F(0)^2G(0))$. These computations also follow by first smoothing the continuous input $\phi$ symmetrically and then passing to the limit in the integrated identity using the integrable derivative bound in (1). This consistency check is separate from the derivation of (21).

## 7. Normalization and continuation

Here are details of the two unrestricted estimates from Zhang and Cui, §§6–7, to specify exactly which input is used. First,
$$
 \operatorname{Tr} K_N^2=2\int_0^{N^2}(1-u/N^2)q_u^2\,du
     =\frac4\pi\log N+D_0+o(1).
$$
For powers $j\ge3$ the traces tend to $\sum_i\lambda_i^j$. For the cube use domination by the cyclic product of three limiting kernels, integrable by the logarithmic square estimate. Equality of its integral with the spectral cubic trace follows by truncating the positive exponential mixture of $(\pi v)^{-1/2}$, then using monotone convergence for the integrals and eigenvalues. For the higher powers use Hilbert-Schmidt convergence of the squares by the same logarithmic bound. The terms off the top eigenvalue are summable uniformly with a geometric tail by the gap. For $\Gamma=g-a/\sqrt N$ the top-mode contribution starting at the cube is
$$
 -\log(1-\Gamma\|K_N\|)-\Gamma\|K_N\|-(\Gamma\|K_N\|)^2/2 .
$$
Consequently $N^{-1/2-2g^2/\pi} b_1\to C_*/(\lambda a)$. Substituting the exponential density of mean $\alpha=g/(\lambda a)$ into (21) proves (2) for all negative $\xi$.

For the extension, positivity of the perturbation series for $Z_N$ bounds the modulus on $|\xi|\le L$ by the value at $+L$. At this positive argument we only need the half-interval comparison $C=C_{1/2}$, $b=b_{1/2}$, which remains strictly subcritical on its time interval. We give the bound to avoid applying a full-interval resolvent beyond its pole.

At $\Gamma=1/\|K_N\|$ the full time operator $I-\gamma Q_1$ has a simple zero with a uniform gap above it. Normalize its two diagonal blocks to identity by bounded invertible congruence. The off-diagonal block in absolute sign becomes $\gamma (I-\gamma Q_{1/2})^{-1/2} P_{1/2} P_{1/2}^*(I-\gamma Q_{1/2})^{-1/2}$, with the nonzero spectrum of $C$. The congruence preserves a uniform gap above the simple kernel by the min-max principle. Thus $C$ has leading eigenvalue one there and a uniform gap below. The norm difference at $\Gamma=g+L/\sqrt N$ is $O_L(N^{-1/2})$ by the half-interval resolvent identity and $\|P_{1/2}\|_{\rm HS}^2=\int_0^{T/2}q_{2u}\,du=O(N)$. Also $\operatorname{Tr}C=O(1)$. The leading normalized vector $v$ has at least half its squared mass in $i<K N$ for a sufficiently large fixed $K$, by (3) and the row and column sum bound on the restricted matrix. Write the leading eigenvalue as $\sigma$.

At the midpoint, bound $Z_N=\sum a_{1/2}^2$ by the same sum with $A_{1/2}$. Retain the square-free condition only in $x$, summing the other variables with factorials. For a standard circular complex Gaussian in each input coordinate, monomials have squared norms given by those factorials. Hence
$$
 Z_N\le b^2 E\prod_{i\ge0}(1+|Z_i|^2),\qquad
 Z=\sigma z v+W',\qquad E ZZ^*=C^2 .
$$
Here $z$ is a standard circular complex Gaussian, $W'$ independent and orthogonal to $v$. With $X=|z|^2$, $w=\|W'\|^2$ one has $E e^{(1+c)w}=O_L(1)$ for some $c>0$ by the spectral gap and trace bound. By concavity of the logarithm on the first $\lceil KN\rceil=M$ sites, the logarithm of the product is at most
$$
 \sigma^2 X+w-\{Y-M\log(1+Y/M)\},\qquad Y=\sum_{i<M}|Z_i|^2.
$$
For $X\ge C_0 w$ with $C_0$ large, $Y\ge c_0 X$. The braces then dominate $c_1\min(X^2/N,X)$. Integrating against $e^{-X}$ costs $O_L(\sqrt N)e^w$ in this range. On $X<C_0w$ it costs at most $C_0 w\exp((1+O_L(N^{-1/2}))w)$. Finally $b^2=O_L(N^{2g^2/\pi})$ by the same trace expansion at length $N/\sqrt2$ and parameter $\Gamma/\sqrt2$, without a near-pole term.

This proves local boundedness. The finite-size functions are entire by the bounded perturbation $\gamma W$ at each fixed time. The integral in (2) is entire since $B>0$. The normal family theorem and the identity theorem therefore give (2) everywhere. In particular convergence holds for each real detuning with no subsequence choice.
