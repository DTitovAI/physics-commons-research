# Internal adversarial review

## Question and scope

[PC-15167](https://openrsi.foundation/openrsi-physics/commons/p/PC-015167/) asks for every pair of integral orders at least three with $1/p+1/q<1/2$, in the hyperbolic plane, with disks placed both at face centers and at vertices. Every finite subset may be repositioned at the given radii. A different packing need only agree outside the change. An infinitesimal rigidity argument would leave the question open. [The proof](proof.md) starts with the diagram of an arbitrary final packing. It forces the *same* centers with the same radii. Label permutations are immaterial. Coincidence of a new smaller disk's center with a missing larger disk's center causes no cancellation in the proof.

## Attempts to break the angular accounting

1. **Wrongly oriented endpoint.** For a supporting line take signed arclength $h$ from its foot and fixed normal distance $d>0$. A direct differentiation, using the angles of the two legs, yields
$$
 \frac{d\xi}{dh}=\frac{\sinh d}{\sinh^2 d+\cosh^2 d\,\sinh^2 h},\qquad
 \frac{d\delta}{dh}=\frac{\cosh h\,\sinh d\,\cosh d}
 {\sinh^2 d+\cosh^2 d\,\sinh^2 h}.
$$
Their quotient is $1/\cosh d(P,Z)$. Integrating on a segment entirely to one side of the foot gives a signed **difference** between its ends. This independently checks the coefficient and orientation of (7)–(8). The near endpoint is the negative one. If the foot belongs to the segment, addition or a single zero contribution is correct.
2. **Too much lost angle.** On a triple with one large type the maximum incoming deduction on the small-small side is $4A-\pi$. On a triple with two large types, an incoming deduction on each mixed side is possible, so the bound must contain the factor two. In (8) only a difference of angles earns a negative score. The reduced available angle in Section 6 subtracts the near-end angle for precisely this reason.
3. **A four-way tie.** At $u<z$ two large types and two small types supply at most $4(A+B)<2\pi$, whereas a four-way tie needs $2\pi$. One large and three small types require $3A+B\ge\pi$. Additional sites each contribute less than the extra $\pi$ required. For $u\ge z$ both chord coefficients are strictly negative. This avoids an arbitrary choice of diagonals through a tie.
4. **Potential equality defects.** Equality at a vertex requires the full angle capacities. These force positive halves and tangent edges. Two neighboring centers alone allow a reflected third center. The endpoint across their common edge lies on the opposite side of the joining line. That fixes the choice of reflection. Changes in Euler counts are taken on a common large patch containing affected cells, so neither a density at infinity nor a boundary limit is used.

## Numerical traps

At $(p,q)=(3,12)$ the drops $F_r(6)-F_r(7)$ and $F_s(11)-F_s(12)$ are in $(0.01349,0.01350)$ and $(0.01304,0.01305)$, respectively. In particular they occur in the wrong order for a common price. The primary certificate checks their difference directly and requires the angle test to succeed. Keeping the radii fixed but using $\tanh t$ in place of $\sinh t$ in $2D_a+D_b-\pi/2$ gives a value between $-0.054$ and $-0.053$. The correct normalization encloses zero with error below $10^{-18}$ in this diagnostic. The exact equality in the proof comes from geometry.

## Second implementation

[The separate calculation](crosscheck.py) uses Python-FLINT 0.9.0 with 150-bit Arb balls. It uses the same sufficient tests, with an independent derivation of the geometric parameter. Write $X=\cos^2(\pi/n)$, $Y=\cos^2(\pi/q)$, $L=\cosh t$. The initial half corner angles have sines $\sqrt X/L$ and $\sqrt Y/L$. Twice the first angle plus the second equals $\pi$. Consequently $Y=4X(1-X/L^2)$ and $L=2X/\sqrt{4X-Y}$. This expression increases in both $X,Y$ since $2X>Y$. This justifies the endpoint bounds in the reciprocal-order strips. The type parameter in (2) increases with both $u_*$ and order.

This check uses full areas via arccosine and solves for one weight by linear elimination. For the removable singularity of $\arcsin(\sqrt e)/\sqrt e$ with $0\le e<1/8$, the first twelve coefficients are $\binom{2j}{j}/(4^j(2j+1))$. Each is at most one, giving a tail at most $8e^{12}/7$. More generally the code bounds this using an upper bound on $|e|$. All subintervals are closed. The check partitions the same infinite strips differently from the primary certificate.

The second run gave 1,029 area and 195 angle cases in the finite rectangle, then 954 area and 3,334 angle intervals in the strips. Both implementations passed. These internal checks address the inequalities. Expert review of the theorem remains separate.
