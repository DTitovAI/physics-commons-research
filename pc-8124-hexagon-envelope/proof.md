# A nonplanar wire with a genuine period-six caustic

**PC-8124.** There is a smooth embedded wire in $\mathbb R^3$, with positive curvature and single-valued billiard map, carrying a circle of chords of least period six, one from each point. Their lines envelope a smooth regular closed curve, with contact in the open chords. The wire is nonplanar.

We use the coplanarity condition proposed in [Bialy, Mironov and Tabachnikov, *Wire billiards, the first steps*, §8.1](https://arxiv.org/abs/1905.13617). Sections 5 and 6 there distinguish a genuine caustic from a striction curve and analyze a different harmonic family. Here an ellipse parameter makes the linearized **vertical** endpoint condition alternate sign. We solve the **horizontal** endpoint condition separately. All sign assertions below are analytic.

## 1. Symmetries and equations

Write $R(x,y,z)=(-x,-y,z)$, $S_0(x,y,z)=(-x,y,z)$ and $S_1(x,y,z)=(x,-y,z)$. Indices are modulo six. Move six vertices $X_i(t)$ with $X_{i+3}=R X_i$. Let $E_i=X_{i+1}-X_i$, $U_i=E_i/|E_i|$. Require
$$
 \dot X_i\cdot(U_{i-1}-U_i)=0,\qquad
 \det(\dot X_i,E_i,\dot X_{i+1})=0.                           \tag{1}
$$
Only $i=0,1,2$ are needed. These are reflection with signed tangential component preserved, and developability, respectively.

We solve on $0\le t\le1$ with positions satisfying
$$
 X_{-i}(0)=S_0 X_i(0),\qquad X_{2-i}(1)=S_1 X_i(1).            \tag{2}
$$
Our equation for the motion will be a smooth first-order ODE with reversible prescriptions near the ends. Reflection at the ends will therefore extend the solution smoothly by
$$
 X_{-i}(-t)=S_0 X_i(t),\qquad X_{2-i}(2-t)=S_1 X_i(t).
$$
Their composition implies $X_{i+2}(t+2)=R X_i(t)$, equivalently $X_i(t+2)=X_{i+1}(t)$. Thus $\gamma(t)=X_0(t)$ will have period 12, and advancing by 2 will follow the chords.

## 2. An explicit planar family

Take $A\ge1$, $H=A+1$ and
$$
 P(\theta)=(A\sin\theta,\cos\theta),\quad
 V(\theta)=|P'(\theta)|^2,\quad
 B(\theta)=(1-A^2)\sin\theta\cos\theta,\quad
 b(\theta)=\frac{\sqrt{H^2 V(\theta)-A^2}}{A}.
$$
Choose the next parameter $\eta=F(\theta)\in(\theta,\theta+\pi)$ by
$$
 H^2\sin^2\delta=V(m),\qquad \delta=(\eta-\theta)/2,\quad m=(\eta+\theta)/2.
                                                               \tag{3}
$$
In fact the forward and backward half-step cotangents are
$$
 a=\frac{Ab-B}{V},\qquad c=\frac{Ab+B}{V}.                      \tag{4}
$$
To see this, the forward equation is $Va^2+2Ba+|P|^2=H^2$, with a unique positive root since $H>|P|$ and $V|P|^2-B^2=A^2$. The backward equation reverses the sign of $B$. In particular
$$
 a+c=2Ab/V,\quad ac=1+2A/V,\quad b=(a+c)/(ac-1).
$$
For the left side minus the right side of (3), the derivative in $\eta$ at the root is $Va+B=Ab(\theta)$, and the negative derivative in $\theta$ is $Ab(\eta)$ by the backward equation. Hence
$$
 F'(\theta)=b(F(\theta))/b(\theta).
$$
Adding these two positive derivatives gives $A(b(\theta)+b(\eta))=2H^2 a/(1+a^2)$. But $(b+c)(1+a^2)=2H^2 a/A$, by the displayed identities and $(1+a^2)(1+c^2)=(ac-1)^2+(a+c)^2=4H^2/V$. Thus $b(\eta)=c$. At $\eta$ the backward cotangent is $a$, so the forward one is $b$, by the same identities. The triple $(a,b,c)$ cycles to $(b,c,a)$. Its three positive half-steps sum to $\pi/2$ since $abc=a+b+c$ (the sum is strictly between 0 and $3\pi/2$ and has cosine zero). Consequently $F^3(\theta)=\theta+\pi$.

In the coordinate $\int_0^\theta b(v)^{-1}dv$ the step is constant. Rescale this coordinate to make the step 2, write $\theta(t)$ for its inverse, and put $\theta_i(t)=\theta(t+2i)$ and $P_i=P(\theta_i)$. Thus the angular rates are positive, in the proportions $b:c:a$ for vertices $0,1,2$. Since $b$ is even and $\pi$-periodic, $\theta(-t)=-\theta(t)$, $\theta(t+6)=\theta(t)+\pi$ and $\theta(6-t)=\pi-\theta(t)$. This proves the required reflection identities for the base motion, with $\theta_1(1)=\pi/2$. At $t=1$ the step goes from $-\theta(1)$ to $\theta(1)$, so (3) gives
$$
 \sin\theta(1)=A/H,\qquad \tan\theta(1)=A/\sqrt{2A+1}.          \tag{5}
$$

The chord direction is $P'(m)/\sqrt{V(m)}$. The sine of its angle with either endpoint tangent at parameter $v$ is $A/(H\sqrt{V(v)})$, by (3). The cosines are positive by continuity from $A=1$ since these sines are strictly less than one. This proves reflection. The chord line has equation
$$
 (\sin m/A,\cos m)\cdot (x,y)=\cos\delta.
$$
It supports the inner ellipse with squared semiaxes $A^2-A^2/H^2$ and $1-A^2/H^2$, as follows by squaring its support value and using (3). Its contact is strictly inside the chord. The midpoint angle $m$ increases with positive derivative, so the normal and chord direction turn regularly, and the envelope is regular.

## 3. The vertical equation

For a first-order height $z_i$ write $w_i=\dot z_i/\dot\theta_i$, with $z_{i+3}=z_i$. At the planar motion the determinant equations linearize to
$$
 w_0+w_1=a(z_1-z_0),\qquad
 w_1+w_2=b(z_2-z_1),\qquad
 w_2+w_0=c(z_0-z_2).                                          \tag{6}
$$
Indeed $P(\eta)-P(\theta)=\tan\delta\,(P'(\theta)+P'(\eta))$, and the two planar derivatives are independent. Coplanarity requires the very same coefficients in the vertical coordinate. The odd cycle of sums in (6) is invertible. Planar variations give no linear term in these determinant equations.

Start with $(z_0,z_1,z_2)=(0,1,1)$, which satisfies the first symmetry. The other symmetry requires $z_2-z_0=0$ at $t=1$. We prove that this endpoint difference takes both signs as $A$ varies.

Set $X=z_1-z_0,\ Y=z_2-z_1$. Using $\theta=\theta_0$ as time, the three height derivatives are $w_0,(c/b)w_1,(a/b)w_2$. Solving (6) gives
$$
 \frac{d}{d\theta}\binom X Y=
 \begin{pmatrix}
  L &(b+c)^2/(2b)\\
  -(a+c)^2/(2b)&-L
 \end{pmatrix}\binom X Y,\qquad
 L=\tfrac12\big(c(a+c)/b-a+c\big).                             \tag{7}
$$
Now use $u=\tan\theta,\ D=1+u^2,\ W=A^2+u^2$ and put
$$
 x=\sqrt D X,\qquad y=-\frac{A}{2\sqrt D}Y .
$$
Then
$$
 \frac{d}{du}\binom x y =
 \begin{pmatrix}
 p&-q\\r&-p
 \end{pmatrix}\binom x y,\qquad
 p=\frac{Ac+u}{W},\quad q=\frac bA(1+c/b)^2,\quad
 r=\frac{A^3 b}{W^2}.                                         \tag{8}
$$
For example, $V=W/D$, $a-c=2(A^2-1)u/W$ and $(u+L)/D=p$. These formulas include the derivative of the scaling.

For $A\ge64$ and $0\le u\le A/\sqrt{2A+1}$ we have
$$
 u^2\le A/2,\qquad b^2D=A(A+2)+(2A+1)u^2/A^2\ge A^2 .
$$
Also $V\ge A/2\ge A^2/(2A+1)$, hence $b\ge\sqrt V$. Here $B\le0$ and rationalizing (4) gives
$$
 0<c=\frac{V+2A}{Ab-B}\le\frac{\sqrt V}A+\frac2{\sqrt V}\le3 .
$$
It follows that
$$
 \sqrt D q\ge1,\quad \sqrt D r\ge(1+1/(2A))^{-2},\quad
 0\le\sqrt D p\le4\sqrt{1+A/2}/A .
$$
The solution starting at $(1,0)$ never vanishes. Its continuous angle $\phi$ starting at zero satisfies
$$
 \frac{d\phi}{d\operatorname{arsinh}u}
 =\sqrt D\,\frac{r x^2-2p xy+q y^2}{x^2+y^2}
 \ \ge\ (1+1/(2A))^{-2}-4\sqrt{1+A/2}/A>1/2.                \tag{9}
$$
Thus the final lifted angle is a continuous unbounded function of $A$ on $[64,\infty)$, since the final $\operatorname{arsinh}u$ tends to infinity. Choose two finite parameters $A_-<A_+$ where that angle takes consecutive sufficiently large integer multiples of $\pi$ (in increasing order, by continuity). At either endpoint $y=0$, and
$$
 z_2(1)-z_0(1)=X(1)+Y(1)=\frac{x-2Dy/A}{\sqrt D}
$$
has opposite nonzero signs at the two parameters. Fix this compact interval of $A$ for the rest of the proof. No monotonicity in $A$ or simple zero is needed.

## 4. Solving the nonlinear endpoint conditions

Choose a smooth nonnegative bump $\chi$ of integral one, supported strictly inside $(0,1)$ near 1, as specified below. Set $v=(1,0,-1)$ with indices repeated modulo three. Use an angular control $\lambda$ and write
$$
 X_i(t)=\big(\rho_i(t)P_i(t+\lambda v_i\chi(t)),\,Z_i(t)\big),
 \quad \rho_{i+3}=\rho_i,\quad Z_{i+3}=Z_i.                     \tag{10}
$$
Prescribe $\rho_i(0)=1$ and $(Z_0,Z_1,Z_2)(0)=(0,\epsilon,\epsilon)$.

Near the planar solution, the six equations (1) for $i=0,1,2$ uniquely determine the six derivatives of $\rho,Z$ near their base values. Indeed the first three have diagonal radial derivative matrix with entries
$$
 d_i=P_i\cdot(U_{i-1}-U_i)>0
$$
at the base, using horizontal coordinates. The difference is a positive multiple of the outward normal by strict convexity and reflection, and the origin is interior. Their vertical derivative block is zero. The last three have invertible vertical derivative block by (6) and zero radial derivative block. This is an ordinary finite-dimensional implicit function theorem applied to velocities. The resulting smooth ODE and the solution from the prescribed data exist near the base on the whole interval, uniformly for $A$ in the compact interval, by smooth dependence and compactness. Local implicit branches here agree near the base by uniqueness. We take $\lambda$ small enough to preserve positive angular rates.

Only two position conditions remain at time 1, as the angles there are prescribed and symmetric:
$$
 F_h=\rho_0(1)-\rho_2(1)=0,\qquad F_v=Z_2(1)-Z_0(1)=0.          \tag{11}
$$

**Horizontal response.** At $\epsilon=\lambda=0$ linearize in $\lambda$, writing $s_i=\partial_\lambda\rho_i$. With $D_0=\operatorname{diag}(d_i)$ the reflection equations take the form
$$
 D_0\dot s+C(t)s+J(t)v\chi(t)=0,\qquad s(0)=0.                 \tag{12}
$$
Here $C$ is a smooth matrix of radial position terms. To see the control term exactly, let
$$
 {\cal P}(\tau)=\sum_{i=0}^2 |P_{i+1}(\tau_{i+1})-P_i(\tau_i)|,
 \qquad \tau_3=\tau_0,\qquad P_3=-P_0.
$$
This is half the perimeter. Its partial derivatives on the diagonal $(t,t,t)$ vanish by reflection. For radii one and zero heights the reflection left side at vertex $i$ is $\dot\tau_i\partial_i{\cal P}$, also at $i=0$ by the half-turn. Differentiation gives (12) with $J$ the Hessian on the diagonal. In particular no $\dot\chi$ term survives.

The row sums of $J$ vanish since the diagonal consists of critical points. Every off-diagonal entry is positive. For an edge, the mixed derivative of its length is
$$
 -\frac{\dot P_i\cdot(I-U_i U_i^{\mathsf T})\dot P_{i+1}}{|P_{i+1}-P_i|}>0,
$$
as the two forward tangents have nonzero opposite transverse components in the plane. This includes the edge to $P_3$. Hence $(Jv)_0<0$ and $(Jv)_2>0$.

Let $\Phi(1,t)$ be the solution matrix from $t$ to 1 for the homogeneous system (12). Then
$$
 \partial_\lambda F_h=-\int_0^1
 v^{\mathsf T}\Phi(1,t)D_0(t)^{-1}J(t)v\,\chi(t)\,dt .
$$
The factor including the minus sign is strictly positive at $t=1$. By compactness it remains positive on a common left neighborhood of 1 for all the chosen $A$. Fix the bump there, still zero in neighborhoods of both endpoints. Thus $\partial_\lambda F_h>0$ uniformly at the base. There is a smooth choice $\lambda(A,\epsilon)$ near zero solving $F_h=0$ for all sufficiently small $|\epsilon|$, with $\lambda(A,0)=0$. One can use a common small interval of $\lambda$ with strictly positive derivative, so the local solutions agree.

**Vertical response.** With $\epsilon=0$ the solution remains planar for all small $\lambda$ by uniqueness. Thus the $\lambda$ correction contributes zero to the first derivative of $F_v$ in $\epsilon$ at zero. Equivalently, in the determinant equations all first-order variations with only horizontal components vanish. The derivative after the horizontal correction is exactly the difference calculated in Section 3 with initial heights $(0,1,1)$. For every sufficiently small positive $\epsilon$, $F_v$ after correction has opposite signs at $A_-,A_+$. Continuity supplies a parameter between them with $F_v=0$. This solves the full equations. The construction specifies the wire by an initial-value problem and scalar root choices, without requiring an elementary parametrization.

## 5. The wire and its envelope

Near each endpoint the substituted angles in (10) agree with the base angles. The corresponding time reflection combined with the index and spatial reflection in (2) respects the angle prescription, the half-turn and equations (1). Under time and index reversal the incoming and outgoing unit chords switch and reverse, preserving the reflection equation, and the coplanarity equation still vanishes. The reflected velocities stay on the same local implicit branch by closeness to the base. Since reflected and original positions agree at the seam, uniqueness of the smooth ODE gives a smooth extension, including all derivatives. This proves the identities in Section 1.

The closed wire $\gamma$ is arbitrarily close in each fixed smooth norm to its corresponding parametrized ellipse as $\epsilon$ decreases, uniformly on the chosen compact family. It is embedded with positive curvature. For example the horizontal elliptical angle is strictly increasing through one turn and the horizontal radius is positive. It cannot be planar: the three pairs of opposite initial vertices have independent horizontal difference directions already in the first two pairs. A plane containing these directions would be horizontal, whereas the initial heights include both $0$ and $\epsilon$.

The billiard map is single-valued. One may apply the openness of nice wires in [Bialy, Mironov and Tabachnikov, Theorem 2](https://arxiv.org/abs/1905.13617). Here is a direct check. For a fixed starting point, the signed projection of the outgoing unit chord on the forward unit tangent strictly decreases from 1 to $-1$ as the endpoint makes a turn. Indeed, differentiating in endpoint arclength gives the inner product of the two unit tangents projected perpendicular to the chord, divided by chord length. On the ellipse this is strictly negative off the diagonal and remains so away from the diagonal by compactness. Near the diagonal, with signed arclength separation $h$, the projected tangents are $-h\gamma''/2+O(h^2)$ and $h\gamma''/2+O(h^2)$ using arclength derivatives. The sign persists by positive curvature and uniform smooth bounds. This proves uniqueness for the signed-component rule. Consequently the map sends the chord at $t$ to the one at $t+2$. The injective parametrization modulo 12 gives a circle of directed chords, one from each point, all of least period six.

Finally set $U=U_0$. Its derivative stays nonzero by the base calculation. Equation (1) makes $\dot X_0$ a combination of $U,\dot U$, since $\dot X_1-\dot X_0=\dot E_0$. Define
$$
 \ell=-\frac{\dot X_0\cdot\dot U}{|\dot U|^2},\qquad
 \Gamma=X_0+\ell U .
$$
Then $\dot\Gamma$ is parallel to $U$. In the planar family $\Gamma$ is the regular inner ellipse in Section 2 and $0<\ell<|E_0|$. Regularity and the strict inequalities persist for the smooth perturbations, again uniformly on the compact parameter interval. Thus this is a genuine curve envelope with contact inside every chord. The construction establishes one periodic invariant circle and makes no claim of global integrability.
