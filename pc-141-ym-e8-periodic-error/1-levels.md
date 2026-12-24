# 1. Which error has to vanish?

Take a fixed group and a member of the specified lattice family. The spatial torus, spacing, action per step, coupling and all spatial boundary conditions stay fixed throughout each comparison. Write $M$ for the temporal period in lattice steps, $a$ for the spacing, $Ma\to L_k$ on refining the mesh $N$ at each fixed volume index $k$, and $L_k\to\infty$. All auxiliary changes of period add steps to the empty part of the cylinder.

## The cut

On the gauge-invariant slice take a positive self-adjoint compact transfer $S$, eigenvalues $\Lambda_0>\Lambda_1\ge\cdots>0$ counted with multiplicities, and $Z_l=\operatorname{Tr} S^l$. We require a simple top and finite traces at the positive gaps used below. Null modes drop out. The estimates use the raw transfer, with any **common** one-step normalization. No knowledge of $\Lambda_0$ enters the measured inputs.

For the compact Wilson setting the finite-slice argument is detailed in [#6341, sections](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/ba5938d7b70adecfe60c049269c734fa6e3a7fb9/pc-141-ym-e9-ordered-pairings/sections.md). In brief, one-step convolution on each link has a continuous positive-definite kernel by the positive character expansion of the exponential of a positive multiple of the real trace. Products, the two half spatial weights and gauge averaging give a positive operator on the invariant space. The strictly positive kernel gives a unique top vector. Integrating an empty step composes kernels, the temporal seam implements the gauge projection, and interchanging the two boundary slices with conjugation gives the adjoint for the reflected slab. A continuous positive kernel on the compact slice is trace class, also seen by factoring the kernel through its square-integrable feature map. The abstract statement only uses these properties. It assumes the same reflection and cut are available for every insertion in the application.

Let $A$ be the raw operator of a word on $r$ steps. It can itself be a product, including all prescribed intervening transfers. Include the specified half weights, orientations, component transformations under reflection, normalizing factors, subtractions and centering **inside** that word. The norm may grow with the regulator. Require a bounded operator at each regulator. Define
$$
 p_i=\Lambda_i^M/Z_M,\quad d_i=\langle i|A|i\rangle/\Lambda_i^r,\quad
 m=\operatorname{Tr}(S^{M-r}A)/Z_M,\quad b_i=d_i-m.
$$
Then $m=\sum p_i d_i$. The error, with sign, is $\delta=d_0-m=b_0$. In particular the ground reading of this word is $m+\delta$, even if the word itself contains thermal centering constants. Set $B=A-mS^r$ as an auxiliary subtraction. A separated measurement with integer $u>0$ and $v=M-2r-u>0$ gives
$$
 C=\operatorname{Tr}(S^v B^*S^u B)/Z_M
   = Z_M^{-1}\sum_{i,j}\Lambda_i^v\Lambda_j^u |B_{ji}|^2
   \ \ge\ \sum_i p_i |b_i|^2 . \tag{1}
$$
For $r=0$ the empty operator is the identity. The last sum is basis dependent in repeated eigenspaces, but the traced data and the bounds below are invariant. Any certified upper bound for this last sum also works. When the support is fixed in physical units, the gaps can be chosen separated in physical units on all sufficiently large tori. Extra data are required if the prescribed tests do not give (1).

The bound $|\delta|^2\le C(1/p_0-1)$ follows by subtracting the mean from the top indicator divided by $p_0$ and applying Cauchy-Schwarz. This is the starting estimate of [Yu and Qian, section 9](https://raw.githubusercontent.com/hmyuuu/OP/0a4e194404d911bc078cf221c05dbbe819e74731/problems/PC-141-YM-E8/proof.md). The next step retains signed information.

## A test that can fail

Consider the normalized transfer $T=\operatorname{diag}(1,x)$, $0<x<1$, and $D=TF-FT$ where $F$ swaps the two levels with real amplitude $c$. The reflected word $D^* T^u D$ has length $2+u$. Its ground and periodic readings for $M>2+2u$ are
$$
 g=c^2(1-x)^2x^u,\qquad y=g\,\frac{1+x^{M-2-2u}}{1+x^M}.
$$
Putting $h=2+2u$ gives $0\le y-g\le g h/(M-h)$ by $1-x^h\le-h\log x$ and $z e^{-z}\le1$ for $z\ge0$. Thus a bounded ground reading suffices when $h/M\to0$, with no gap uniformity.

Add one spectator eigenvalue $2^{-1/M}$ on which $F=0$, and take $x=1/2$, $u=c=1$. The numerator is unchanged. The denominator becomes $1+2^{-M}+1/2$. Hence $g=1/8$ and $y\to1/12$. These are bounded readings. This example can first be refined by splitting every displayed step into $N$ positive roots and using the same physical translations. The example survives the ordered limits. The word is a product of time differences, so zero diagonal of a **single** difference does not settle the comparison. This is a finite transfer control, with no claim about a Wilson counterexample.

[Exact checks](levels.py) · [Next, the finite certificate](2-filter.md)
