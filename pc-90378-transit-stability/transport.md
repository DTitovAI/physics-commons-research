# A decaying solution and correction at all finite orders

Refer to [geometry and outputs](proof.md) and [expansion (12)](expansion.md). Let $e_{s\tau}=s\tau$ and let $\ell$ be the row vector $(1,1,-1,-1)$, in the order of (6). Then $M_0$ has rank three with kernel spanned by $e$ and range $\ker\ell$. Let $J$ be the inverse from this range to $e^\perp$ preceded by orthogonal projection onto the range. This exists because zero row and column sums force the checkerboard pattern.

## 1. Why the common deformation and its sign matter

For positive frequency put $p(x,k)=\ell B(x,k)e$ and $C_0=\sqrt{\pi/8}$. At $x=a$ the two real square-root contributions per cell coincide, while the imaginary difference is $i C_0(\tau-s)r_{s\tau}/\sqrt{k}$. The shifted upper-right cell has $d_{++}(a)=D_*$. Thus
$$
 p(a,k)=iD_*(k-k^{-1/2}),\qquad -i p_k(a,1)=3D_*/2>0 .
 \tag{13}
$$
The derivative in $x$ of the real part receives no contribution from the phase shift and the derivatives of $L$ cancel at $a$. By (3)
$$
 \begin{aligned}
 \Re p_x(a,1)
 &=-\tfrac12 C_0\sum_{s,\tau}s\tau r_{s\tau}(Q_0+\tau\kappa)\\
 &=\tfrac12 C_0\big[\kappa(r_{-+}-r_{+-})
      -Q_0(2\sqrt{1.6}-r_{+-}-r_{-+})\big]>0 .
 \end{aligned} \tag{14}
$$
For a direct strict check put $b=2a\in(.035,.036)$, $g(t)=\sqrt t$. The difference $g(1.6+b)-g(1.6-b)$ exceeds $.035/1.3$. The second difference in parentheses is at most $b^2\sup_{[1.56,1.64]}|g''|<.036^2/7$, and $Q_0<114$. These bounds give the strict sign for $\kappa=4$. With the unmodified circle $\kappa=0$, strict concavity would give the opposite sign.

## 2. Scalar reduction

All series here are bookkeeping for finitely many coefficients. Work separately at each positive odd harmonic, imposing conjugacy on the negative ones. Write the input as $e b_k+v_k$ with scalar series $b_k$ and $v_k\in e^\perp$. Require the projections of the outputs on $\ker\ell$ to be zero. They determine $v_k$ at every order by applying $-J$ to terms other than $M_0 v_k$ at that order. Those terms involve strictly earlier input coefficients, since the linear correction starts at $h$ and every nonlinear term starts at $h^{16}$ or later. In particular
$$
 v_k=-h J B e b_k+O(h^2).
$$
Substitute in the remaining equation obtained by applying $\ell$. Since $\ell M_0=0$, its first terms are
$$
 h p(a,k)b_k+
 h^2\left[-i p_k(a,k)\partial_X+p_x(a,k)X+\gamma_k\right] b_k,\qquad
 \gamma_k=\ell(E-BJB)e .
 \tag{15}
$$
All matrices in $\gamma_k$ are evaluated as in (12). In (15) $p_k$ denotes differentiation in the real frequency variable. Further terms of order $h^m$, $m\ge3$, act on the scalar series by polynomial differential expressions in $X$, with possible harmonic coupling through the nonlinear terms. No divisions by small frequencies are required since all the sums in each product of an odd number of odd harmonics are nonzero.

For $k\ge3$ odd, divide the reduced equation by $h$. Its leading operator is multiplication by the nonzero constant $p(a,k)$. At $k=1$ divide by $h^2$ using (13). Its leading operator is
$$
 \mathcal L=A_*\partial_X+\beta X+\gamma_1,\qquad
 A_*=3D_*/2,\quad \beta=p_x(a,1).
$$
Both $A_*>0$ and $\Re\beta>0$. Therefore
$$
 G(X)=\exp[-(\beta X^2/2+\gamma_1 X)/A_*]
$$
is a Schwartz null function, with $G(0)=1$. Moreover every Schwartz function $f$ has a Schwartz preimage
$$
 b(X)=G(X)\int_0^X\frac{f(t)}{A_*G(t)}\,dt .
$$
For large $|X|$, on the half of the integration segment near zero the modulus of $G(X)/G(t)$ is bounded by $\exp(-cX^2)$ for some $c>0$. On the other half it is at most $\exp(-c|X||X-t|)$, by the real quadratic exponent. These estimates work on both tails and give rapid decay. The equation then gives rapid decay of all derivatives. In particular there is no solvability condition at the next order, even with a complex constant $\gamma_1$.

## 3. Finite truncation

Start with $b_{1,0}=G$ and $b_{k,0}=0$ for positive odd $k\ge3$, where the second index is the order of $h$. At order $j\ge1$ in the divided equations every forcing term depends only on scalar coefficients of indices less than $j$ in that second index. This follows from (15) including the elimination of $v_k$ before division. Use the preimage formula on the negative forcing for $k=1$ and constant division for the other harmonics. Only finitely many products of earlier harmonics enter each order. All coefficients obtained are Schwartz and have finite harmonic support at each order. Recover the complementary coefficients by the range equations. Negative frequencies satisfy the conjugate equations because the geometry and original outputs are real.

For example, compute the scalar series through order $N+2$, substitute it into the range recursion through that same order, and keep just this finite input with the fixed cutoff in (5). Every output coefficient of degree less than $N$ vanishes. Cutoff errors in these coefficients are negligible by Schwartz decay. The uniform remainders in [expansion.md](expansion.md) give $O(h^N)$ for the actual normalized outputs, choosing the Taylor lengths there after $N$ is fixed. No convergence of a formal series is used. This completes the construction in [proof.md](proof.md).
