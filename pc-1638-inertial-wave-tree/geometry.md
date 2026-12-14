# A closed family of three-dimensional equal-helicity resonances

Write $w(k)=k_3/|k|$ for a nonzero real wavevector, $e_3$ for the vertical direction, and $h(k)$ for a unit eigenvector of $i k\times$ with eigenvalue $|k|$. We take $h(-k)=\overline{h(k)}$. This fixes positive spatial helicity on both members of a real pair. The projected Coriolis operator $-\mathbb P(e_3\times\cdot)$ has eigenvalue $i w(k)$ on this vector. We construct a finite binary tree of pairs. Each node below denotes its positive vertical representative, with its negative copy implicit.

## 1. One split

Take a parent $k$ of length $b$ with $0<w(k)=\mu\le1/20$. Use parameters
$$
       0.55<f<0.60,\qquad 0.70<t<0.80,\qquad g=1-f ,
$$
and define
$$
      \alpha=1-gt,\quad \beta=1+ft,\qquad
      |a|=\alpha b,\quad |c|=\beta b,\quad a+c=k,\qquad
      w(a)=f\mu,\quad w(c)=g\mu .                                    \tag{1}
$$
Here $a$ and $c$ are vectors, not just lengths. These identities are compatible because $f\alpha+g\beta=1$. The low and high legs are strictly separated from the parent in length, and their positive vertical components are each strictly smaller than the parent's. The low leg also has smaller horizontal modulus, and the high leg larger. There are no vertically invariant carriers.

For existence rotate the horizontal axes and divide by $b$ to put $k=(h,0,\mu)$ with $h=\sqrt{1-\mu^2}$. In these coordinates use
$$
 x_a=\frac{(1+\alpha^2-\beta^2)/2-\alpha f\mu^2}{h},
 \quad z_a=\alpha f\mu,\quad
 y_a=\sqrt{\alpha^2-z_a^2-x_a^2},\qquad c=k-a.                       \tag{2}
$$
The formula is real analytic even in a neighborhood of $0\le f\le1$, $|t|\le0.8$. Indeed at zero tilt the squared transverse altitude is
$((\alpha+\beta)^2-1)(1-t^2)/4\ge0.0396$. The squared ordinate at positive tilt is that altitude minus
$\mu^2(\alpha f-(1+\alpha^2-\beta^2)/2)^2/(1-\mu^2)$.
Here $|\alpha f|\le1.8$ and $|(1+\alpha^2-\beta^2)/2|\le1.8$ by the triangle inequality. The subtraction is below $0.033$. Either sign for the square root works. We use the extension only to check nonidentities.

## 2. Excluding every undesired resonance

For any finite depth, including a tree stopped along some paths, the parameters can be chosen independently at each split so that:

1. All lengths are distinct. Horizontal projections and vertical coordinates of the positive representatives are distinct even up to sign.
2. The only spatial pair sums of signed carriers that equal another signed carrier are the indicated triangle relations and their symmetries.
3. A pair of signed carriers $p,r$ with nonzero sum excites no exact inertial-wave resonance except these relations with positive helicity. In symbols, $w(p)+w(r)=\pm w(p+r)$ is excluded for every other pair. The zero sum has no source. For a repeated input the advection is zero. The intended output has nonzero frequency, so the opposite helicity is separated too.

Here is the induction, which is also useful for the averaging step with the full equations. Assume these choices have been made for the existing nodes. Choose an existing parent and use (2). Coincidences of new lengths, heights or horizontal vectors with old ones, or with one another, are proper analytic constraints by variation of $f,t$. The same applies to extra spatial relations. A new vector cannot be a fixed sum of two old ones. Of linear combinations of the two new ones only multiples of their sum are constant. A relation among the new vectors alone is impossible by noncollinearity. Equalities of nonzero scalar lengths are imposed only on distinct positive representatives.

To exclude a wrong resonance with an old signed vector $v$ in the parent coordinates, consider the necessary squared identity
$$
  (z_a+v_3)^2=(f\mu+w(v))^2|a+v|^2 .                                \tag{3}
$$
If it holds identically, at $f=0$ it forces $|a+v|^2=|v|^2$ since $v_3\ne0$. At $f=0$ the moving horizontal $a$ has length $r=1-t$, $x_a=r^2/(2h)$ and $y_a=r\sqrt{1-r^2/(4h^2)}$. The identity $r^2+2a\cdot v=0$ on an interval implies $v_y=0$ and $v_x=-h$ by linear independence of $r$ and $\sqrt{1-r^2/(4h^2)}$. The distinct horizontal projections leave only $v=-k$, the intended pair. For $c$ take $f=1$ and vary $1+t$ with the opposite transverse sign. For the unwanted difference $a-c=2a-k$, at $f=0$ the putative squared resonance gives $|2a-k|^2=1$, whereas it equals $1+2r^2$. Negating inputs or interchanging them gives the rest. Self-addition does not satisfy the equality since $w\ne0$.

The finitely many proper real analytic zero sets cannot fill the open parameter rectangle. Rational $f,t$ can even be used at each finite step by density of rational pairs in the open complement. This proves simultaneous avoidance. The construction needs only a positive detuning for each **fixed finite tree**. There is no lower bound uniform in the number of nodes.

## 3. The genuine helical coefficient

Expand the real physical velocity using $A_p h(p)$ and its conjugate on each pair. Pair energy is $|A_p|^2$ with normalized spatial integration and the factor $1/2$. Write
$$
             G=\overline{h(k)}\cdot(h(a)\times h(c)).
$$
Incompressible Euler advection after projection is $\mathbb P(v\times\operatorname{curl}v)$. Combining both orders of each pair gives, in the interaction frame, the resonant terms
$$
 \begin{aligned}
       \dot A_k&=bt\,G A_a A_c,\\
       \dot A_a&=-fbt\,\bar G A_k\bar A_c,\qquad
       \dot A_c=-gbt\,\bar G A_k\bar A_a .
 \end{aligned}                                                       \tag{4}
$$
In particular the common **outgoing** parent power is
$-2bt\operatorname{Re}(G\bar A_k A_a A_c)$ and the daughter fractions are exactly $f,g$. The same ratios that specify the frequencies in (1) specify the power division. This is the ordinary homochiral triad identity, used here to build a larger network.

For the angle $\vartheta$ between $a$ and $c$,
$$
          |G|=\frac{1+\alpha+\beta}{2\sqrt2}\sin\vartheta .
$$
Choose their plane normal $n$ and the local basis $(n\times\hat p+i n)/\sqrt2$. Expansion gives the formula, with phase changes harmless in the modulus. By the strict triangle bounds, $t |G|$ is bounded above and below by fixed positive numbers. Thus a nonzero, uniformly efficient coupling is available at every split in length-normalized units. The tree will choose the phases recursively, with no inconsistent cycle.
