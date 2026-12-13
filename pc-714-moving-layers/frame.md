# 1. Following the moving phase

All norms on tori use probability measure. We take real unforced incompressible Navier–Stokes flow on the standard three-torus, $\nu=\kappa/N^2$, $1\le\kappa\le4$, $N$ a large integer. The two-phase example below motivates a construction with **three** slow coordinates and one auxiliary angle. The auxiliary angle is evaluated on physical space only after the construction.

## Why a change of variables is needed

For $u_0=(\delta\cos(y-(N+1)z),\cos(x+Nz),0)$ the coefficient of $\sin(x+y-z)$ in $-(u_0\cdot\nabla)u_0$ is $\delta(1,1,0)/2$. At $m=(1,1,-1)$ its projection is $\delta(1,1,2)/6$. With $N$ replacing $N+1$ the corresponding coefficient projects to zero. [An energy comparison](beat.md) establishes an obstruction for actual weak solutions, beyond that calculation at time zero.

For a smooth field of two angles $a=x+Nz,\ c=x+y-z$ write $u=M(c)+w(a,c)$ with zero $a$-average of $w$ and zero spatial mean. Write $k=(1,0,N)$. Then $m\cdot M=0$ by incompressibility. Averaging the conservative equation gives exactly
$$
 M_t=3\nu M_{cc}-P_m\partial_c\overline{(m\cdot w)w}.
$$
Here the bar is the average over $a$ and $P_m$ projects off $m$. Common translation by $(k\cdot M)\partial_a$ cancels on averaging an equal-point product by the product rule. The stress on the right remains unknown. We now treat the deformation and pressure behind that stress.

## Data and coordinates

Use $X=(x,y,z)$, $\theta\in\mathbb T$ and Fourier labels $(h,n)\in\mathbb Z^3\times\mathbb Z$. Norms of spatial frequencies are Euclidean. Let $L=\lfloor N/8\rfloor$ and $\Pi$ retain $|h|\le L$ without restricting $n$. At time zero let $V^0_{h,n}$ be the physical velocity coefficient at $h+Nne_3$ on this set. The labels are injective. Put all other profile coefficients equal to zero. For the theorem impose the following samplewise assumptions.

* The field is solenoidal. The physical remainder outside the selected bands has $L^2$ norm at most $B e^{-N/8}$. This remainder need not be regular.
* With blocks $r=0$ for $n=0$ and $r=1,2,4,\ldots$ for $r\le |n|<2r$, write $|U|_{h,r}$ for the Euclidean $\ell^2$ norm on that block at $h$. Assume
$$
 \sum_{h,r} e^{2|h|}\sqrt{1+|h|}\,|V^0|_{h,r}\le B. \tag{1}
$$

This sums block norms, a stronger tail condition than just square summability. A whole unit of energy can lie arbitrarily far out in one block. The zero block is an ordinary three-dimensional slow field with order-one vertical velocity allowed. At finite $N$ the main bands may include, for example, all the coordinate unit waves, $N$ and $N+1$. They require no nonidentity translation symmetry. The analytic bound still imposes strong scale separation.

We seek a profile $V=M+w$, $M=\overline V$ the $\theta$-average, evaluated at
$$
 \theta=N(z-F(X,t)),\quad q=\nabla F,\qquad
 F_t=\Pi[(e_3-q)\cdot M],\quad F(0)=0. \tag{2}
$$
All derivatives without a $\theta$ subscript act on $X$ holding the angle fixed. Define
$$
 D^0=\nabla+Ne_3\partial_\theta,\quad
 D=D^0-N\Pi(q\partial_\theta\,\cdot\,),\quad
 \Delta_0=D^0\cdot D^0,\quad \Delta_q=D\cdot D.
$$
Each component acts on the retained space. The uncompressed physical chain rule uses $\mathcal D=D^0-Nq\partial_\theta$. Under $D\cdot V=0$ we have $\operatorname{div} M=0$ and
$$
 N\Pi[(e_3-q)\cdot w]=A(V):=-\partial_\theta^{-1}\operatorname{div}w .
$$
The inverse has zero mean. Apart from discarded products, (2) removes the fast drift in the material derivative. The remaining advection is
$$
 G(V)=V\cdot\nabla V + A(V)\partial_\theta V
     =\operatorname{div}(V\otimes V)+\partial_\theta(A(V)V). \tag{3}
$$
For trial fields without the constraint use the first expression. The second holds as soon as $\operatorname{div}M=0$.

## Pressure on the retained space

Set $S=(-\Delta_0)^{-1/2}$ on nonconstant profiles and zero on constants, $J=DS$, $K=SD\cdot$, $H=KJ$, $\mathcal P=I-JH^{-1}K$. Inverses on scalars omit the joint constant. For $n\ne0$,
$$
 \tfrac78 N |n|\le |h+Nne_3|\le\tfrac98N|n|.
$$
For $n=0$ use the ordinary slow projection, retaining constants. In particular $N\partial_\theta S$ and $D^0S$ are bounded. The factors $J,K$ are constant multipliers plus products of those multipliers with $\Pi q$-multiplication, in the indicated order. At zero slope $H=-I$. The inverse for small slopes is a convergent Neumann series in the norms below. These formulas use bilinear dot products, also for complex continuations.

Define
$$
 \begin{aligned}
 b&=\nu(\Delta_q-\Delta_0)V-\Pi G(V),\\
 C&=\Pi\{q_t\cdot V+\nu[q\cdot\Delta_0V-\Delta_0(q\cdot V)]\},\\
 H_t^{\rm corr}&=S N\partial_\theta C,\\
 V_t&=\nu\Delta_0V+\mathcal P b+JH^{-1}H_t^{\rm corr},\qquad
 q_t=\nabla\Pi[(e_3-q)\cdot M]. \tag{4}
 \end{aligned}
$$
The superscript denotes a correction term, not a derivative of $H$. Substitute the displayed expression for $q_t$ in $C$. On the right, $D\cdot JH^{-1}=S^{-1}$ off the constant. Indeed
$$
 D\cdot\Delta_0 V=\Delta_0 D\cdot V
   -N\partial_\theta\Pi[q\cdot\Delta_0V-\Delta_0(q\cdot V)].
$$
The product rule in time now gives $(D\cdot V)_t=\nu\Delta_0 D\cdot V$. The constraint is exact since it holds initially. No commutation of two different compressed derivatives was assumed. With
$$
 p=S H^{-1}(K b-H_t^{\rm corr})
$$
we have $V_t-\nu\Delta_qV+\Pi G+Dp=0$. The mean obeys the exact projected slow equation
$$
 M_t=\nu\Delta M-\mathbb P_X\Pi\,\operatorname{div}\overline{V\otimes V}. \tag{5}
$$
In (5), $\mathbb P_X$ is the usual slow Leray projector. [Uniform estimates](bounds.md) justify (4). [Reconstruction](physical.md) treats every discarded term and removes the small divergence defect before comparison with a physical weak solution.
