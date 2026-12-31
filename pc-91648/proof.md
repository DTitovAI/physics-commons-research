# A turn penalty and a quantitative corner estimate in exponential last passage percolation

Denis Titov · PC-91648 · partial result

## 1. Statements

Use the model of [PC-91648](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91648). For a fixed path $\gamma$ let $p(\gamma)$ be the probability it maximizes the weight, and $k(\gamma)$ its number of direction changes. Let $c$ be the east-then-north corner. Write
$$
I=1-\log 2,\qquad K=4\sqrt{2}/3,\qquad B_n=-2nI+K\sqrt n .
$$
I prove with absolute constants
$$
\begin{split}
\log p(\gamma)&\le B_n-k(\gamma)\log(4/3)+O(\log(n+1)),\\
\log p(c)&\ge B_n-O(n^{3/8}).
\end{split} \tag{1}
$$
In particular, for $k(\gamma)\ge C n^{3/8}$ and a sufficiently large absolute $C$, the ratio to the corner probability is at most $(3/4)^{k(\gamma)/2}$. The log of the maximal-to-corner ratio is $O(n^{3/8})$. Separately, exact enumeration verifies strict corner maximality up to reflection for $1\le n\le 8$.

McKeown and Nakajima [MN, Theorems 1, 2 and the discussion after Theorem 2] derive the two leading terms with an $o(\sqrt n)$ remainder and discuss exclusion at $n^{1/2+\epsilon}$ turns. I use their point-to-line tail estimate and their split into two half-paths. The upper argument here uses a square of off-path weights, with no loss of an independent flip factor under an exponential tilt. The lower argument retains a tilted lower-tail cost even on a bad extension and absorbs its curvature into the varying path budget. These estimates leave paths with few turns unresolved for general $n$. They do not establish the ordering conjectured in the question.

## 2. A square off any path

Discard the two common endpoints. Write $X_s$ for the reward on $\gamma$ at step $s$, $1\le s\le 2n-1$, and $S=\sum X_s$. Let $e_i,f_j$ be the step numbers of the $i$th east and $j$th north move, respectively. Make an $n$ by $n$ array
$$
W_{ij}=\begin{cases}
\omega(i-1,j)&e_i<f_j,\\
\omega(i,j-1)&e_i>f_j .
\end{cases}
$$
The first positions lie strictly above $\gamma$ and the second strictly below it. Within either class the mapping is injective. These $n^2$ positions therefore exhaust its complement. In particular the array consists of independent mean-one exponentials independent of the $X$'s.

Write $G_n$ for the maximum sum along a north-east path of this array from $(1,1)$ to $(n,n)$ inclusive. Then
$$
\{\gamma\text{ wins}\}\subseteq \{S\ge G_n\}. \tag{2}
$$
Indeed split any such array path into maximal runs of constant comparison sign. For a run from $(i,j)$ to $(u,v)$ with $e_i<f_j$, its weights can be collected by leaving $\gamma$ immediately before step $e_i$, going vertically to $(i-1,j)$, following the shifted run and then going horizontally to the point immediately after $f_v$. Thus the run costs at most $\sum_{s=e_i}^{f_v-1} X_s$ if $\gamma$ wins. Extra weights in the connecting parts are nonnegative. A run of the other sign similarly costs at most $\sum_{s=f_j}^{e_u-1}X_s$. A change from the first sign to the second must increment the east index, hence the next interval starts at $f_v$. For the opposite change it starts at $e_u$. The charged intervals are disjoint. This sums separate comparisons, without having to concatenate the detours.

Each turn also imposes $X_s\ge W_{ij}$, using the vertex across its unit square. These cells are distinct, even for consecutive turns, since the two adjacent step labels form a distinct pair each time.

## 3. Tilt and flips

Let $Z_n=\mathbb E\exp(-G_n/2)$. Use independent rate-$1/2$ path weights and, independently, give the off-path array Radon–Nikodym derivative $\exp(-G_n/2)/Z_n$ relative to its original law. On (2) the original-to-new likelihood ratio is
$$
2^{2n-1}Z_n\exp((G_n-S)/2)\le 2^{2n-1}Z_n .
$$
Under the new law each array entry, conditionally on all the others, stochastically dominates a rate-$3/2$ exponential. Its density relative to that exponential is proportional to $\exp((w-G_n(w))/2)$, nondecreasing since increasing one entry by $u\ge0$ raises $G_n$ by at most $u$. This likelihood-ratio comparison follows also by taking covariance with any increasing indicator.

Given the array, integrating out the turn weights gives a product of $\exp(-W_{ij}/2)$ on the flip cells. Integrate one factor at a time by conditioning on all other entries. The conditional expectation is at most $(3/2)/(3/2+1/2)=3/4$. Consequently at every size
$$
p(\gamma)\le 2^{2n-1} Z_n (3/4)^{k(\gamma)}. \tag{3}
$$
Independence of the tilted array entries is not required.

## 4. Tail inputs and normalization

Count **sites** on a path. Let $H_m$ be the largest reward starting at one vertex and taking $m-1$ steps to its forward diagonal. Use fresh rate-one exponentials. Use $G_{r,s}$ for the analogous rectangle with $r,s$ sites along its sides, $G_n=G_{n,n}$. Constants in big-O estimates are absolute unless indicated.

First,
$$
\log\mathbb E e^{(4n-G_n)/2}\le K\sqrt n+O(\log(n+1)). \tag{4}
$$
Indeed, by Johansson [J, Proposition 1.4] and Deift, Its and Krasovsky [DIK, equations (16), (162)], $\Pr(G_n\le4n-x)=D_n(1-x/(4n))$. In the range $C_0 n^{1/3}\le x<4n$, (162) gives the upper bound
$$
\log\Pr(G_n\le4n-x)\le -x^3/(192n)+O(\log(n+1)).
$$
Here $3/2+\log(1-u)-2(1-u)+(1-u)^2/2=-\sum_{j\ge3}u^j/j$, and the uniform remainder in (162) is bounded in this range. The smaller $x$ range costs at most $O(n^{1/3})$ in the exponent before taking the maximum. Integrating the positive tail over at most $4n$ gives (4) by maximizing $x/2-x^3/(192n)$ at $4\sqrt{2n}$. Equations (3) and (4) give the first inequality in (1).

The line counterpart needed as an upper bound is
$$
\log\mathbb E e^{(2m-H_m)/2}\le \tfrac K2\sqrt m+O(\log(m+1)). \tag{5}
$$
Split the optimizing path in an $m$ by $m$ square into $m$ and $m-1$ sites and reverse the second part. Its weight is at most the sum of independent line maxima $H_m,H'_{m-1}$, with $H'_0=0$. Since $H_m$ stochastically dominates $H_{m-1}$, the square of the left expectation in (5) is bounded by the expectation in (4) at $n=m$.

For the lower bound use [MN, v2, Theorem C.2, (33)]. With $b=\lceil m^{3/4}\rceil$, $M=m+2b$ and $D=\sqrt{8m}$, it gives
$$
\log\Pr(H_M\le 2M-D)\ge -D^3/(48m)-O(m^{1/4}). \tag{6}
$$
Their distance parameter is $M-1$ and their scaled deficit is $(D-2)/(M-1)^{1/3}$, of order $m^{1/6}$. The error terms $O(t^4(M-1)^{-2/3}+t^{3/2})$ and replacing $M-1$ by $m$ in the cubic cost fit the displayed error. This use of the line estimate is distinct from (4).

We also use [J] and the two soft-edge bounds of Ledoux and Rider [LR, Theorem 2] at $\beta=2$. For comparable sides of order $b$ and $\mu=(\sqrt r+\sqrt s)^2$, they give
$$
\Pr(\mu-G_{r,s}\ge z)\le C\exp(-c z^3/b),\qquad 0\le z\le\mu ,
\tag{7}
$$
with zero probability beyond. On a square of side $l$, the upper tail at $4l+z$ is at most $C\exp(-c z^{3/2}/\sqrt l)$ for $0\le z\le 4l$.

## 5. Simultaneous control near the start of one half

Set $a=\lfloor m^{5/8}\rfloor$, $h=A\sqrt b$ for a sufficiently large fixed constant $A$. Define $Y_j$ to be the maximum from $(j,0)$ to the diagonal $x+y=m-1$, $0\le j<m$. These variables share one array and have marginal laws $H_{m-j}$. I claim that
$$
\Pr\left\{\begin{array}{ll}
Y_j\le 2(m-j)-D+Dj/a+h & (0\le j<a),\\
Y_j\le 2(m-j)+h & (a\le j<m)
\end{array}\right\}
\ge\exp\{-D^3/(48m)-O(m^{1/4})\}. \tag{8}
$$

Extend the array back to $(-b,-b)$, with new independent weights where needed. Let $B$ be the event in (6) for this start and the same terminal line. Let $U_j$ be the point-to-point maximum from $(-b,-b)$ through $(j-1,0)$ inclusive. It is independent of $Y_j$, with rectangular sides $b+j,b+1$. The extended maximum is at least $U_j+Y_j$ by taking the connecting east step. Write $s=2b+j$ and $\mu_j=(\sqrt{b+j}+\sqrt{b+1})^2$. For $0\le j<a$,
$$
2s-\mu_j=(\sqrt{b+j}-\sqrt{b+1})^2-2
 \le (j-1)^2/(4b)\le Dj/a+1 .
$$
This is where the sloping allowance in (8) is used: $a^2/b\le\sqrt m$. On $B$ a violation at $j$ thus forces $U_j<2s-Dj/a-h\le\mu_j-h+1$.

For a lower-tail estimate with its tilt retained, (7) gives, for large $A$,
$$
\mathbb E[e^{(2s-U_j)/2}\mathbf1_{\{U_j<2s-Dj/a-h\}}]
\le \exp(C\sqrt b-c' A^3\sqrt b). \tag{9}
$$
Indeed $2s-\mu_j\le a^2/(4b)+1$ can exceed $\sqrt b$, so using just the shape error here would be insufficient. To see (9) directly, put $z=2s-U_j$ and $u=Dj/a$. Its tail beyond $u+h$ is bounded by $C\exp[-c(z-u-1)^3/b]$. When $u$ is large this crude translation costs $e^{u/2}$. Retain instead the stronger curvature bound
$$
2s-\mu_j\le 1+ u/(4\sqrt8).
$$
It follows for $z\ge u+h$ that $z-(2s-\mu_j)\ge z/2$ for large $m$. Apply (7) and sum unit intervals above $u+h$ with weight $e^{(z+1)/2}$. The cubic term absorbs the linear term for sufficiently large $A$, giving (9).

Using the exponential majorant of $\mathbf1_{\{U_j+Y_j\le 2M-D\}}$, independence, (9) and (5), the probability of $B$ with this violation is at most
$$
\exp\{-D/2+(K/2)\sqrt{m-j}+O(\log m)+C\sqrt b-c'A^3\sqrt b\}.
$$
Since $-D/2+(K/2)\sqrt m=-D^3/(48m)$ and $\sqrt b\gg m^{1/4}$, summing over $j<a$ costs $o(\Pr(B))$ by (6). This proves the first line of (8) with the required probability.

The second line alone holds with probability tending to one. For a given endpoint of $H_l$ the rectangle sides satisfy $r+s=l+1$. Concatenating with an independent transposed rectangle in the diagonally opposite block of a square of side $l+1$ gives
$$
\Pr(G_{r,s}>2l+h)^2\le\Pr(G_{l+1}>4l+2h).
$$
The intervening connecting site can only help. If $l+1\ge h/8$, apply the square upper tail at excess $\min(2h-4,4(l+1))$. If $l+1<h/8$, dominate by the square of side $\lfloor h/8\rfloor$ and use excess four times that side. In either case the bound beats every inverse power of $m$ because $h^{3/2}/\sqrt m$ has order $m^{1/16}$. Sum over at most $m^2$ choices. Finally the two lines of (8) are decreasing events of the independent array. Positive association gives (8) without subtracting an unconditioned error from a rare-event probability.

## 6. Paying for the boundary

Take independent mean-one exponential rewards $X_1,\ldots,X_m$ on the straight leg, also independent of the $Y$ array. For a half-square starting at the origin and ending anywhere on the diagonal of level $m$, a path leaving the horizontal leg after $j$ moves collects at most $Y_j$ after leaving: translate the array of sites at heights at least one down by one. It suffices that $\sum_{i=j+1}^m X_i\ge Y_j$ for every $j<m$.

Require $X_m\ge2+h$. On the block $1,\ldots,a$ require every suffix sum to be at least its length times $2-D/a$. On the block $a+1,\ldots,m-1$ use slope 2. These conditions imply all the required comparisons on (8), including at $j=a$.

For $r$ independent exponentials and a slope $v$ in a compact subinterval of $(1,\infty)$, the suffix constraint has probability at least $\exp[-r(v-1-\log v)-O(\log(r+1))]$. Indeed the total in $[rv,rv+1]$ has this lower bound by the gamma density and Stirling's formula. After reversing the sequence and subtracting the slope, at least one cyclic shift has all partial sums nonnegative, costing at most a factor $r$. Thus the leg conditions cost, in logarithms, at least
$$
-m I + D/2-O(D^2/a+h+\log m).
$$
The derivative of the rate function at 2 is $1/2$. Combining with (8) gives $-m I+(K/2)\sqrt m-O(m^{3/8})$ since both $D^2/a$ and $h$ have order $m^{3/8}$.

Apply this comparison from the origin for the first $n$ interior sites, and from the endpoint backwards along the vertical leg for the last $n-1$ interior sites. The two sets of diagonals are disjoint. On the intersection the corner dominates every path, using the common endpoints only once. The two bounds add to the second line of (1). This proof is asymptotic, and finitely many small sizes can be absorbed in the constants by positivity of each path probability.

## 7. An exact comparison at small turn count and a finite check

For every $n\ge2$ the path obtained by flipping just the corner of $c$ is strictly less likely than $c$. If the flipped path wins, its replacement vertex has greater weight than the corner vertex. Swap these two weights. The corner now has the old winning weight. Every other path can only lose weight, since the old corner vertex belongs to the corner path alone. This is a measure-preserving injection. For strictness put weight 10 at $(n,0)$, weight 2 at $(0,1)$ and 1 elsewhere. The corner wins. After the swap, a path through $(0,1)$ and then $(n-1,1)$ has greater weight than the flipped path. These strict comparisons persist in an open box of positive probability.

[check.py](check.py) uses the exponential corner-growth representation described in [AC, §6], with an added histogram at every enabled vertex. A site becomes enabled when both existing parents have completed. Its completion time is the last-passage value, since its independent clock starts at the maximum parent time. By memorylessness the next completion is uniform among enabled sites. The new sites that become enabled inherit their maximizing path from this last completion. Previously enabled sites keep their parent.

For each order ideal, store separately for each enabled vertex the joint masses of reaching this ideal and having each maximizing prefix to that vertex. These one-vertex marginals suffice because every update copies one histogram or extends it by a fixed move. With $m=n+1$ there are at most $m$ enabled sites. Multiplying each step by $\operatorname{lcm}(1,\dots,m)$ keeps the entire calculation integral. Stop when only the final site is left. The checks include total mass, number of distinct paths, both symmetries and the full maximizing set. [Output](check.txt) includes exact probabilities and the ratio of the largest noncorner probability to the corner probability when there are noncorners. No numerical extrapolation is used in (1).

## References

* [AC] T. Alberts and E. Cator, [On the geometry of the last passage percolation problem](https://arxiv.org/abs/1907.00407).
* [MN] S. McKeown and S. Nakajima, [On the most likely geodesic in last passage percolation](https://arxiv.org/abs/2608.11378v2), especially §4 and Appendix C.
* [J] K. Johansson, [Shape fluctuations and random matrices](https://arxiv.org/abs/math/9903134).
* [DIK] P. Deift, A. Its and I. Krasovsky, [Asymptotics of the Airy-kernel determinant](https://arxiv.org/abs/math/0609451).
* [LR] M. Ledoux and B. Rider, [Small deviations for beta ensembles](https://arxiv.org/abs/0912.5040).

