# A design robust to arbitrary loss of half of the rheometry pairs

Denis Titov · Independent researcher · PC-90386

## Statement and scope

For the [paired storage-modulus problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90386) I obtain
$$
          0.67545\le V_{1/2}<0.67814 .
$$
The new side is the lower bound. The upper bound is from Zhang and Cui, reproduced with a dual certificate below. I also obtain
$$
          0.67545\le V_{\rm inc}<0.67627 ,
$$
where the second optimization restricts the continuum design to nondecreasing densities in the explicitly specified $t$ coordinate. The latter upper bound only needs local bounds on three short strips for the relevant retained half. It supplies an obstruction to further improvements by this design method. The unrestricted width here is 0.00269, above the requested 0.001.

The reduction used is §§2–9 of the [pinned paper](https://github.com/DelicateNorman/maxwell-shift-resolution/blob/24f5dbac533ea4443ca1a19960b14c2056cead1b/proof.md) accompanying [proposal #3379](https://github.com/OpenRSI-Foundation/physics-commons/issues/3379). Their benchmark is $0.64000\le V_{1/2}<0.67814$. The continuum game, logarithmic kernel and split upper bound are theirs. The transport lemma, saturated-density estimates using mixtures of arcsine laws, and the restricted upper certificate are the proposed additions.

## 1. Coordinates and the continuum problem

For the first squared frequency $x\in[1,2]$ set
$$
 w(x)=\frac{2\sqrt{(x+1)/(x+16)}-1}{2\sqrt{(x+1)/(x+16)}+1},\qquad
 y=w(x)^2,\qquad t=1/\sqrt y .
$$
The nominal second reading is at reduced argument $16/x$. It has the opposite $w$. The actual laboratory pair is $x,2/x$. Put $I=[w(2)^2,w(1)^2]$ and $A_0=1/|w(1)|$, $B_0=1/|w(2)|$. Direct substitution gives
$$
 5.36931<A_0<5.36932,\qquad 9.89897<B_0<9.89898 .
$$

Use the following result of the cited reduction. The exponent is the supremum over probability laws $\rho$ on $I$ of
$$
 \inf_{\sigma\le\rho,\ \sigma(I)=1/2}
 \sup_{0\le\lambda\le\sigma,\ U_\lambda\le1\ {\rm on\ supp}\lambda}
 \int F(y)\,d\lambda(y),\qquad
 F(y)=-\log y,\quad U_\lambda(y)=\int\log\frac{1-yz}{|y-z|}\,d\lambda(z), \tag{1}
$$
where $\sigma$ is nonnegative. For quantiles with increments bounded below by a positive multiple of the parameter increment, a lower bound applies to actual midpoint designs. The paper derives this from the discrete subdesign condition $\sum_{j\ne i} L(y_i,y_j)\le n$ at every chosen point with $L$ the kernel in (1), up to $O(\log(2n)/n)$ in the exponent. In particular (1) already accounts for the positivity and common spectrum within each hypothesis. See [review.md](review.md) for checks on this input. The tolerance remains $e^{-n}$.

## 2. The design and windows

Let $a=5.36932,\ b=9.89897,\ D=b-a,\ w=D/2$ (here $w$ alone denotes a length). Take $Q(z)=z+0.00223(z-a)(b-z)$. Choose $t=Q(z)$ for $z$ uniform on $[a,b]$. For actual designs use $z_j=a+D(j-1/2)/n$ and invert $w(x_j)=-1/Q(z_j)$. The derivative of $Q$ lies between 0.989 and 1.011, so the design has a bounded density and the reversed order gives separated $y$ quantiles. In $t$ the density $1/(D Q'(Q^{-1}(t)))$ increases **on the chosen interval**. For a density nondecreasing on the entire physical interval use the endpoint variant described in §4.

We use the [compression lemma](compression.md). For each $c=a+w h$, $0\le h\le1$, it suffices to construct a positive measure dominated by $ds/D$ on $0\le s\le w$, using $t=Q(c+s)$. Its potential with the larger kernel $-\log|y-z|$ must be at most one and its objective at least 0.67545. The measures must depend continuously in density norm on the window. The lemma chooses the window after seeing the survivors and transports its measure. In particular this is a test against every submeasure of mass one half.

## 3. Enforcing the cap by an average of arcsine laws

Write $C=Q(c)$ and $D_1=Q(c+w)$. Define $L,R$ by linear interpolation at $h=j/10$ of the following integers divided by $100000$, in the order $j=0,\ldots,10$.

| |0|1|2|3|4|5|6|7|8|9|10|
|---|---|---|---|---|---|---|---|---|---|---|---|
|$L$|13506|12750|12075|11468|10921|10424|9973|9560|9182|8834|8513|
|$R$|5193|5047|4913|4789|4675|4569|4470|4377|4290|4208|4131|

For $0\le v\le1$ put $l=C+Lv^2$, $r=D_1-Rv^2$. On $[r^{-2},l^{-2}]$ use its arcsine probability, with density $1/(\pi\sqrt{(y-r^{-2})(l^{-2}-y)})$. Its logarithmic potential is bounded by $\log(4/(l^{-2}-r^{-2}))$ everywhere and constant at that value on its interval. Its mean $F$ is $-2\log((1/l+1/r)/2)$. These identities follow by writing the arcsine variable as midpoint plus half-length times $\cos\theta$ and integrating the logarithm (equivalently factor the quadratic in $e^{i\theta}$ and use the circle mean of $\log|e^{i\theta}-z|$).

Average these probabilities with $dv$ and divide by $U$, where
$$
 U=\int_0^1\log\frac4{l^{-2}-r^{-2}}\,dv,\qquad
 J=\int_0^1-2\log\frac{1/l+1/r}{2}\,dv .
$$
The potential is at most one, and the objective is $J/U$. The arcs have integrable square-root singularities. Their densities vary continuously in $L^1$ under continuous changes of endpoints, by almost everywhere convergence and equality of masses (integrate the minimum with the limiting density). This holds also after the smooth change to $s$ since its Jacobian stays positive. Integration over $v$ and division by $U$ preserve continuity.

For the cap, the unscaled arcsine density in $t$ is
$$
 \frac{2lr}{\pi t\sqrt{(t^2-l^2)(r^2-t^2)}}\quad (l<t<r).
$$
Put $A=C+L,\ B=D_1-R$. On the left strip $C<t\le A$, after removing $1/(\pi\sqrt{t-l})$, the squared remaining factor is at most $2B^2/(t(B^2-t^2))$. Indeed it increases with $l$ up to $t$ and decreases with $r$ down to its value at the largest $r$, so the upper estimate uses $r=B$. The maximum of the bound occurs at $t=C$ or $A$ since $t(B^2-t^2)$ is concave. Integrating $(t-C-Lv^2)^{-1/2}$ over the active $v$ gives $\pi/(2\sqrt L)$. On $B\le t<D_1$ remove $1/(\pi\sqrt{r-t})$ instead. Then $l\le A$, $r\le D_1$ and $t\ge B$ bound the squared factor by $(2D_1 A/B)^2/((B^2-A^2)(B+D_1))$, using that $r^2/(r+t)$ increases with $r$. Integration gives $\pi/(2\sqrt R)$. In $[A,B]$ each density is convex in $t$ since its log is a sum of negative logs of positive affine factors with positive coefficients. Apply the endpoint comparison for $v<1$ and integrate.

Thus the following are sufficient, since $dt/ds\le Q'(c)$ and the measure has been divided by $U$:
$$
 Z\max_{t=C,A}\frac{2B^2}{Lt(B^2-t^2)}\le1,\qquad
 Z\frac{(2D_1A/B)^2}{R(B^2-A^2)(B+D_1)}\le1,
 \qquad Z=\left(\frac{D Q'(c)}{2U}\right)^2 . \tag{2}
$$
The [certificate](certificate.md) verifies (2) and $J\ge0.67545\,U$ for every window.

## 4. The physical endpoints

Translate the whole design in the $t$ coordinate by $d=B_0-b$, where $0<d<10^{-5}$. Its density starts at zero below the initial support and then increases up to $B_0$. Pull any retained half back by translation. Apply the same construction, then translate its witness forward. Its objective cannot decrease. The logarithmic kernel increases by at most $4d/a$, by the factorization in compression.md (the distance in $t$ is unchanged and the negative log of the sum decreases). The witness has mass $1/U$. Thus after rescaling by $U/(U+4d/a)$ the potential is at most one and the objective is at least $J/(U+4d/a)$. The certificate gives $J-0.67545U>9\cdot10^{-6}$, enough for the asserted lower bound. The same shifted design can be used in the unrestricted problem.

## 5. What remains

The [certificate](certificate.md) also gives an upper bound by dual integration using the density of the surviving half on the two outer strips of a chosen interval. The monotone class obeys those density bounds. General designs can put much larger concentrations there. The unrestricted obstruction uses a different split with no density assumption. We have no argument that an optimal law can be assumed monotone.
