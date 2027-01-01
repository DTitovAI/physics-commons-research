# A surface gain for connected sphere clusters with a prescribed FCC core

**Denis Titov · PC-90968**

## 1. Statement

Set $\Delta=\pi/\sqrt{18}$, $R=R_N=(N/\Delta)^{1/3}$ and
$$
 \epsilon=14/10^6,\qquad T=R-\epsilon,\qquad
 \Lambda=\sqrt2\{k\in\mathbb Z^3:k_1+k_2+k_3\text{ even}\}.
$$
Write $B_r$ for a closed ball about zero.

**Theorem.** For every integer $N$ with $R\ge300$, there is a set of $N$ points in $B_T$ at mutual distances at least two, connected by contacts of length exactly two. In $B_{T-2}$ its centers coincide with a translate of $\Lambda$. For every sufficiently large $N$, **any prescribed translate** works, uniformly in the translation. The lattice orientation can also be prescribed.

In particular the answer to [PC-90968](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90968) is **yes**. For the union $K$ of the unit balls every orthogonal projection is contained in a disk of radius $T+1$. Thus even the largest projected area is at most $\pi(T+1)^2$, and the minimum mean shadow radius satisfies $r_N\le R_N+1-\epsilon$.

[Zhang and Cui, #8659](https://github.com/OpenRSI-Foundation/physics-commons/issues/8659) give the [mean-shadow problem and the spherical comparator](https://github.com/DelicateNorman/dust-shadow/blob/86766e513609289c52b9fffb988348e38ad8add4/proof.md). [Yohtaro Soga, #9865](https://github.com/OpenRSI-Foundation/physics-commons/issues/9865) already answered yes with $\epsilon=10^{-9}$ for $R\ge300$. We use [his vacancy replacement](https://github.com/gawakkyu0603-bit/physics/blob/8a4d600a0e9b2eb9fa820b8393968994daf04327/OpenRSI-Physics/physics-commons-pc90968/solution.md). We replace isolated vacancies by simultaneous rows, use the four relevant upper sites in each of eight patches, and protect the inner crystal. The new certified radius saving is 14,000 times the earlier guarantee. The factor compares lower bounds on the saving. No optimality is claimed. The fixed-translation conclusion uses a uniform thin-shell count in §6.

## 2. Patches and rows

Start with $P=(t+\Lambda)\cap B_T$. In one of the eight signed coordinate frames take the orthonormal vectors
$$
 n=(1,1,1)/\sqrt3,\qquad u=(1,-1,0)/\sqrt2,\qquad v=(1,1,-2)/\sqrt6.
$$
Use all eight independent changes of coordinate signs on this frame. Write
$$
 a=\sqrt{8/3},\quad h=\sqrt{2\sqrt3-1},\quad d_\pm=hn\pm v .
$$
A vacancy at $p$ is replaced by $p+d_+$ and $p+d_-$. They touch, and $|d_\pm|^2=2\sqrt3<4$.

For $p=s e$ with $s=|p|$, $|e|=1$, write $X=e\cdot u$, $Y=e\cdot v$. Require $e\cdot n>0$ and put
$$
 B(X,Y)=\max\{-2Y/\sqrt3,\ |X|+Y/\sqrt3,\ 4Y/\sqrt3\}.
$$
The eligible region $A_n(T)$ is
$$
 1.576+|Y|\ \le T-s <\ 1.630-B(X,Y). \tag{1}
$$
Use the same formula after each sign change. Since $B\ge0$ and $B\ge |X|+Y/\sqrt3$, these conditions imply $|X|<0.054$, $|Y|<0.026$ by $|Y|+B<0.054$. Hence $X^2+Y^2<0.06^2$, $|e-n|<0.061$, $a(e\cdot n)>1.630$ and $s>R-3\ge297$. Patches are disjoint and points from different patches are more than six apart, since distinct normals are at distance at least $2/\sqrt3$ and the radial lengths exceed 296. Both replacements lie in $B_T$ because
$$
 |p+d_\pm|-s\le e\cdot d_\pm+|d_\pm|^2/(2s)
 \le h+|Y|+\sqrt3/296 <1.576+|Y|.
$$
They also lie outside $B_{T-2}$, since $e\cdot d_\pm>0$.

In each patch color a site $t+\sqrt2(i,j,k)$ by $k$ modulo 3 in its signed frame. Use all eligible sites of a most numerous color as vacancies. This keeps at least one third of the eligible count. Two eligible sites $p,p+w$ in one patch with $|w|\le6$ lie in the same layer. Indeed
$$
 |n\cdot w|\le 0.054+6(0.061)+18/296<a
$$
by $0\le|p+w|-s-e\cdot w\le |w|^2/(2s)$ and (1), whereas $n\cdot w$ is a multiple of $a$. In a layer the difference has components $i-j,-\sqrt3 k$ along $u,v$ for integers $i+j+k=0$. For two vacancies, either $k=0$ and $|i-j|\ge2$, or the row distance is at least $3\sqrt3$. The new points differ from their base sites by the same height and by at most one in the row-normal direction. All inter-pair distances are therefore at least two. For base sites more than six apart this follows from $|d_\pm|<2$.

## 3. All old neighbors and the four upper constraints

Only lattice differences $0<|w|<4$ can cause overlaps with a replacement. Their squared lengths are 4, 8 or 12. Write $w=\sqrt2(i,j,k)$ in the signed frame. Its height along $n$ is $(i+j+k)a/2$.

* Negative height gives vertical separation at least $a+h>2$. Height at least $2a$ implies $e\cdot w\ge2a(e\cdot n)-4(0.06)>1.630$, so the old site is outside $B_T$ by (1).
* At height zero the six contact vectors are the permutations of $\sqrt2(1,-1,0)$. Their $v$ components are $0,\pm\sqrt3$. Thus $|w-d_\pm|^2=4+2\sqrt3\mp2v\cdot w\ge4$. Each replacement touches two neighbors with $v\cdot w=\pm\sqrt3$ of the corresponding sign. These sites are in $P$ since $|p+w|-s\le2(0.06)+2/296<1.576$. They belong to adjacent rows of other colors and survive. Other coplanar distances are at least $\sqrt{12}$ before the move, since the length-$\sqrt8$ vectors have just one nonzero coordinate. The planar separation then exceeds two.
* At height $a$, squared length 12 has planar part of length $\sqrt{12-a^2}>3$. Squared length 4 gives the three permutations of $\sqrt2(1,1,0)$, with planar components $(0,2/\sqrt3)$ and $(\pm1,-1/\sqrt3)$. At squared length 8 the vectors are the three permutations of $\sqrt2(0,0,2)$. Two have $v$ component $2/\sqrt3$ and satisfy
$$
 |w-d_\pm|^2\ge 8+2\sqrt3-2ah-4/\sqrt3>4.
$$
The third has planar components $(0,-4/\sqrt3)$. For the four sites still to be excluded, $e\cdot w\ge a(e\cdot n)-B(X,Y)>T-s$. This is precisely the upper cutoff in (1).

These checks also show that every old contact neighbor of a vacancy in $P$ is in its layer or a lower layer.

## 4. Connectivity and trimming

Every translated FCC ball of radius at least nine is connected. From a point $q$ of norm greater than three, subtract a length-two lattice vector on its two largest absolute coordinates, with matching signs. Its scalar product with $q$ is at least $\sqrt2|q|$ since the two largest absolute coordinates sum to at least the Euclidean norm. This strictly reduces the radius. Two inner sites of radii at most three can be joined by applying the same step to their difference. For a nonzero lattice difference the two largest absolute integer coordinates sum to at least two by parity, so the squared distance decreases by at least four. The path stays within six of its target, hence inside radius nine.

The whole core $(t+\Lambda)\cap B_{T-2}$ survives. Consider an old surviving point outside it. Apply an inward step as above. If this lands on a vacancy $p$, the starting point is $p+w$ with $|w|=2$ and $n\cdot w\le0$ by §3. From $p+w$ take a contact step $w'$ of height $-a$. Then
$$
 |p+w+w'|-s\le -a+4(0.061)+8/296<-1,
$$
so this step reaches the core. Otherwise continue inward. Strict radial decrease in a finite set ensures arrival. The retained contacts of §3 now join every new point to this component.

The core has fewer than $N$ sites. In fact the covering radius of $\Lambda$ is at most $\sqrt2$. In integer coordinates round to the nearest integers. If parity is wrong, change the rounding at a largest error $m\le1/2$ toward the next closest integer. The squared error is at most $3m^2+1-2m\le1$. Thus the core Voronoi cells, of volume $4\sqrt2$, fit inside $B_{T-2+\sqrt2}$ and their number is at most $\Delta(T-2+\sqrt2)^3<N$. Once the new count reaches at least $N$, extend a spanning tree of the core to one of the whole contact graph. Delete leaves outside the core until exactly $N$ points remain. Such leaves exist whenever a vertex remains outside the core, by contracting the core subtree.

## 5. Explicit finite gain

Set $H=0.054$ and $P(X,Y)=|Y|+B(X,Y)$ in this section, and let $S$ denote the area of $P<1$. At $Y=y\ge0$ the half-width is $1-(1+1/\sqrt3)y$ for $y<r_+=1/(1+4/\sqrt3)$. At $Y=-y\le0$ it is $1-(1-1/\sqrt3)y$ for $y<r_-=1/(1+2/\sqrt3)$. Thus
$$
 S=2(r_++r_-)-(1+1/\sqrt3)r_+^2-(1-1/\sqrt3)r_-^2>1.29 .
$$
For example substitute $1.7320508<\sqrt3<1.7320509$ using lower bounds in the first term and upper bounds on the subtractions. The sphere element is $dX\,dY/\sqrt{1-X^2-Y^2}$. The radial thickness is $(H-P)_+$, so integrating the areas of its level sets gives
$$
 |A_n(T)|\ge (R-3)^2 S H^3/3 .
$$

Average $t$ uniformly over one fundamental cell. The expected number of lattice sites in any region is its volume divided by $4\sqrt2$ by tiling. Each chosen site adds one net grain. The expected count after replacement is at least
$$
 \Delta T^3+\frac{8(R-3)^2 S H^3}{9\cdot4\sqrt2}.
$$
The added term divided by $3\Delta R^2$ is at least
$$
 \frac{2(0.98)(1.29)(0.054)^3}{9(22/7)}>0.000014075> \epsilon ,
$$
using $(R-3)^2\ge0.98 R^2$. As $R^3-T^3\le3\epsilon R^2$, the expectation exceeds $N$. Some translate works. This proves the finite statement.

## 6. A uniform count for every prescribed translation

Here we prove a lower estimate for each translate. In the following $O$ terms all constants are independent of $t$. For a patch we claim
$$
 \#((t+\Lambda)\cap A_n(T))\ \ge\ |A_n(T)|/(4\sqrt2)-O(T^{5/3}). \tag{2}
$$
We give the smoothing details since an error of surface order would be insufficient.

Let $\delta=T^{-1/3}$ and shrink (1) by adding $2\delta$ to the lower depth cutoff and subtracting $2\delta$ from the upper one. For all sufficiently large $T$ a closed $\delta$-neighborhood of the shrunken region lies in the original region. Depth changes by at most $\delta$, direction by at most $2\delta/(T-3)$, and the angular cutoff functions have Lipschitz constants at most 3. All directions stay in the positive hemisphere. Shrinking costs $O(\delta T^2)$ in volume by radial integration.

Let $f$ be the indicator of the shrunken patch. Use Fourier phase $-2\pi i \xi\cdot x$. At each fixed radius $s$ the allowed directions satisfy a bounded number of linear inequalities on the sphere. Taking the polar axis along a nonzero $\xi$, at each fixed azimuth the allowed $z=\cos\theta$ comprise a bounded number of intervals. Each boundary equation is of the form $\alpha z+\beta\sqrt{1-z^2}=\gamma$ with at most two roots unless identically true. At unit radius the surface element is $dz$ times the azimuthal differential. On each interval the integral of $\exp(-2\pi i s|\xi|z)$ is $O(1/(s|\xi|))$. Integrating over azimuth and a radial interval of bounded length gives
$$
 |\widehat f(\xi)|=O(T/|\xi|).
$$

Convolve with a smooth nonnegative unit-integral bump supported in a ball of radius $\delta$, obtained by rescaling a fixed bump. The result is bounded above by the original patch indicator. Periodize the convolution over $\Lambda$. Its Fourier coefficients are the transform at dual lattice vectors divided by $4\sqrt2$, by integrating over a cell. The zero coefficient gives the shrunken volume term. The total absolute contribution of nonzero coefficients is
$$
 O\left(T\sum_{\xi\in\Lambda^*\setminus\{0\}}|\xi|^{-1}
 (1+\delta|\xi|)^{-5}\right)=O(T\delta^{-2}).
$$
Here the decay follows by integration by parts and the sum by counting $O((j+1)^2)$ dual points at radii in $[j,j+1)$ using disjoint small balls. The absolutely convergent series represents the smooth periodization at every translate. This proves (2).

For this argument a smaller patch could be empty at finite radius. Only the asymptotic uses the shrunken patches.

The bulk ball count has the same lower error or better. Shrink its radius by $2\delta$ and use the same bump. Radial integration of $4\pi s^2\sin(2\pi s|\xi|)/(2\pi s|\xi|)$ gives a bound $O(T|\xi|^{-2})$ at nonzero dual frequencies, so the sum costs $O(T/\delta)$ in addition to the lost volume $O(\delta T^2)$. Thus the deterministic count after the most numerous color is chosen in each patch has the lower bound of §5 minus $O(T^{5/3})$. The strict numerical margin in §5 is a positive constant times $R^2$, proving the fixed-translation assertion. The numerical threshold 300 applies to the existence of some translate. No explicit threshold for every translate is asserted.
