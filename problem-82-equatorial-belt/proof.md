# Equatorial restrictions on a lossy two-qubit Bell witness

## Result

Use the independent, setting-blind erasure model of [Problem 82](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit). In a Schmidt basis put $c=2p-1$ for the larger squared Schmidt coefficient $p$. A belt of width parameter $v$ means the binary projectors have Bloch axes $a$ with $|a_z|\le v$. This describes a fraction $v$ of the sphere by area. There is no restriction on azimuth. The following are sufficient for locality of the **entire** distribution, including one and two erasures, for every pure two-qubit state.

1. At efficiency $2/3$ one party's axes lie in the belt $v=1/5$. The other party is unrestricted. Both menus can be continuous.
2. At efficiency $33/50$ one party's axes lie in the belt $v=1/3$. That party can use a continuum. The other can use any eight axes.
3. At efficiency $33/50$ the two parties have at most eight axes each, with no belt requirement, and $p\le7/12$.

The statements are symmetric in the parties. They also hold at lower efficiencies by local thinning. Binary qubit effects are covered whenever their eigenaxes meet the same conditions, since measuring the eigenaxis and randomly relabelling conclusive outputs gives the required effect. Scalar effects need no axis. A mixture is covered if each pure component is covered in a Schmidt frame for that component. In particular a hypothetical violation would imply a violation with a pure state for the same Bell expression and measurements. We do not claim a violation, an optimal belt, or locality for arbitrary menus at all biases.

## One steering direction and its exact budget

Write the state as $\sqrt p\,|00\rangle+\sqrt{1-p}\,|11\rangle$. Absorb the reflection of the second coordinate into Bob's axes. Set $s=\sqrt{1-c^2}$, $T=\mathrm{diag}(s,s,1)$ and $e=(0,0,1)$. For signs $i,j=\pm1$ the ideal probabilities are
$$P(i,j|a,b)=\tfrac14(1+ic a_z+jc b_z+ij\,b\cdot Ta).$$
Only $0\le c<1$ needs attention, since $c=1$ is a product state. Expectations below use normalized uniform sphere area. For Alice's menu define
$$M_A(\lambda)=\max\{c|\lambda_z|,\sup_a |Ta\cdot\lambda|\},\quad
 H_A=2(c\lambda_z+M_A),\quad \delta_A=2\,\mathbb E M_A-1.$$
The two conclusive densities for Alice are $f_i=2[(ce+iTa)\cdot\lambda]_+$. Their sum is $2(c\lambda_z+\max(c|\lambda_z|,|Ta\cdot\lambda|))\le H_A$. In this submodel use measure $H_A\,d\mu$, Alice probabilities $f_i/H_A$ where defined, and give the residue to her erasure. Bob reports $\mathrm{sign}(b\cdot\lambda)$. Null sets and zero denominators are immaterial. This measure is not normalized yet.

For $v_i=ce+iTa$, $|v_i|=1+ic a_z$. Integration gives $\mathbb E f_i=|v_i|/2$ and $\mathbb E[f_i\,\mathrm{sign}(b\cdot\lambda)]=b\cdot v_i/2$, by antipodal symmetry and $\mathbb E[\lambda\,\mathrm{sign}(b\cdot\lambda)]=b/2$. Thus the double detections have precisely the table $P$ with total mass one. The leftover density $H_A-f_+-f_-$ is even and integrates to $\delta_A\ge0$, giving Bob mass $\delta_A/2$ for **each** outcome when Alice fails. This symmetry of the excess, not of the target marginals, is essential.

Mix this measure with the reversed one using factors $\eta^2 t$ and $\eta^2(1-t)$. Write $r=(1-\eta)/\eta$ and $z_A=\sup_a|a_z|$, $z_B=\sup_b|b_z|$. It suffices to have
$$t\delta_A\le r(1-c z_B),\qquad (1-t)\delta_B\le r(1-c z_A),\quad 0\le t\le1.$$
Indeed the missing mass for Bob's sign $j$ alone is $\eta(1-\eta)(1+jc b_z)/2-\eta^2t\delta_A/2$. It is nonnegative, independent of Alice's input, with setting-independent sum. Supply it with a Bob-only local branch, and do the same for Alice. Add mass $(1-\eta)^2$ for two erasures. The masses now sum to one. In particular, if $U_A,U_B$ are positive upper bounds on the two excesses, it suffices that
$$ (1-c z_B)/U_A+(1-c z_A)/U_B\ \ge\ 1/r. \tag{1}$$
This generalizes the direction-swapping idea in [Gisin and Gisin](https://arxiv.org/abs/quant-ph/9905018). The mixing weight here need not be one half.

## Three envelope bounds

The full sphere gives
$$D(c)=2\int_0^1\sqrt{1-c^2+c^2x^2}\,dx-1=(1-c^2)\operatorname{atanh}(c)/c,$$
with $D(0)=1$. This is decreasing by its power series.

For a continuous Alice belt of parameter $v\in(0,1)$, put $w=\sqrt{1-v^2}$ and $x=|\lambda_z|$. Write $R(x)=\sqrt{s^2+c^2 x^2}$. The maximum over the belt is $R(x)$ until $x=a=vs/\sqrt{1-c^2v^2}$ and then $sw\sqrt{1-x^2}+vx$. This follows from maximizing a dot product with the polar coordinate restricted to $[-v,v]$. The additional option $cx$ takes over at $b=sw/\sqrt{s^2w^2+(c-v)^2}$ if $c>v$, and otherwise set $b=1$. The envelope is continuous at both breakpoints and $a\le b$. Integration gives
$$D_v(c)=\max(c,v)-1+sw\theta+(1-c^2)\operatorname{atanh}(cv)/c,$$
$$\theta=\arcsin b-\arcsin a=
\begin{cases}\arctan(w/(vs)),&c\le v,\\
\arctan(s/(cw)),&c\ge v.
\end{cases}$$
Indeed twice the primitives on the first two pieces are $xR(x)+(s^2/c)\operatorname{asinh}(cx/s)$ and $sw(x\sqrt{1-x^2}+\arcsin x)+vx^2$. At $a$ the nonangular terms cancel and $\operatorname{asinh}(ca/s)=\operatorname{atanh}(cv)$. The endpoint contribution including $[b,1]$ is $\max(c,v)$. Use the continuous limit at $c=0$.

For any set of at most eight axes and $c\le7/8$ the excess is at most $7D(c)/8$. To see this, change directions to $u=T\lambda/|T\lambda|$. The area factor of the inverse map is $\det(T^{-1})/|T^{-1}u|^3$, obtained by taking the volume of an infinitesimal radial cone. Multiplying by $|T\lambda|$ gives the weight $W(z)=(1-c^2)/(1-c^2 z^2)^2$, where $z=|u_z|$. Thus the deficit $\mathbb E(|T\lambda|-M)$ equals $\mathbb E[W(z)d]$ on the uniform $u$ sphere, with
$$d=1-\max(cz,\max_i|a_i\cdot u|).$$
For $0\le t<1/8$, $\Pr(d<t)\le8t$ by the union bound for antipodal caps. Since $z$ is uniform on $[0,1]$ and $W$ increasing, the smallest integral over a set of measure at least $1-8t$ is obtained by the initial interval. Integration in $t$ gives
$$\mathbb E Wd\ge\tfrac18\int_0^1(1-z)W(z)\,dz=D(c)/16.$$
Here $\int W=(1+D)/2$ and $\int z W=1/2$. Subtract twice the deficit from $D$.

## Verification of the two belts

Take $U_A=D_v$ and $U_B=kD$ for $0\le c\le7/8$, with $(v,k)=(1/5,1)$ and $(1/3,7/8)$. In (1) use $z_A\le v$ and $z_B\le1$. The included [rational verifier](check.py) proves the left side is bounded below by $2001/1000>2$ and $39/20>33/17$, respectively. These are lower bounds, not sampled minima.

Here is the interval algorithm in detail. On $[l,r']$ bound the first term in $D_v$ at $r'$, the factors $s$ and $1-c^2$ at $l$, the increasing series $\operatorname{atanh}(cv)/(cv)$ at $r'$, and the angle on each nonempty piece at the endpoint giving the larger argument. Use $D(l)$ as an upper bound for $D(c)$ and numerators at $r'$. For $c\ge7/8$ use the full sphere on both sides and the two intervals separated by $9/10$. The verifier truncates the negative-coefficient series for $D$ after 26 powers of $c^2$, rounding powers down. It bounds the positive series tail from index $m$ by $x^{2m}/((2m+1)(1-x^2))$. Square-root intervals use integer square roots. Arctangents use reciprocals when needed and the half-angle identity, alternating bounds and Machin's formula for $\pi/2$. All comparisons are rational. The two recursive covers have 259 and 220 leaves including the two terminal intervals. No discretization of measurement axes is made.

## A separate small-bias improvement

For $c\le1/6$ set $B=c^2$, $h=1/8$, $\beta=13/112$. Use $W\ge(1-B)(1+2Bz^2)$. With $d_i=1-|a_i\cdot u|$ and $F=h+B\beta z^2$,
$$(1+2Bz^2)d\ge F-\sum_i [h-d_i+B(\beta-2d_i)z^2]_+.$$
The term associated with $1-cz$ never has positive part. For a single axis $t=d_i$ is uniform, and
$$\mathbb E[z^2|t]=1/3+P_2(1-t)(a_{iz}^2-1/3),\quad P_2(x)=(3x^2-1)/2.$$
This follows by averaging over a circle at fixed axial component. Integrate the unclipped expression on $0\le t\le h$. The orientation term cancels because $\beta\int_0^h P_2(1-t)\,dt=2\int_0^h tP_2(1-t)\,dt$. Clipping costs at most $B^2(2h-\beta)^2/2$ by integrating $[B(2h-\beta)-(h-t)]_+$ there. Above $h$ the positive part is zero. Using eight such terms yields
$$\mathbb E Wd\ge(1-B)\left(\tfrac h2(1+2B/3)-4B^2(2h-\beta)^2\right).$$
Using $\operatorname{atanh}(c)/c\le1+B/3+B^2/(5(1-B))$ now bounds $\delta/(1-c)$ by
$$(1+c)\left[1+B/3+B^2/(5(1-B))-h(1+2B/3)+8B^2(2h-\beta)^2\right].$$
The bracket is positive and increasing. At $c=1/6$ the upper bound for $\delta$ is $4979921/5806080<85/99=(34/33)(5/6)$. Hence $t=1/2$ works throughout this range. This changes the squared Schmidt endpoint from $2333/4000$ to $7/12$ by $1/12000$. The main new scope claimed here is the pair of one-party belts.

## Boundary of this method

For $c=1/2$ and both menus the full sphere, the equal excesses are $D(1/2)=3\log(3)/4$. Even optimizing $t$ fails the sufficient budget inequalities at $33/50$. This tests the construction, not nonlocality. No result here removes the eight-setting condition in statement 3.
