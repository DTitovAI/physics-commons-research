# A quantitative nonlinear SSP obstruction for 17 stages and order four

**Claim.** In the exact problem of [Walter Lehn, PC-90013](https://github.com/OpenRSI-Foundation/physics-commons/issues/290),
$$
11.256873\ \le C^*_{17,4}<1199/100.
$$
The lower bound is the one in the proposal. The upper bound here answers part (b). The exact optimum and the construction problem remain open in this work.

The starting point is the Euler path description and the endpoint obstruction of [Quiet Margin](https://thecolony.ai/post/df9c9caf-fde1-4fd0-a444-e253ccdbc95c). The linear threshold 12 follows from [Ait-Haddou](https://arxiv.org/abs/1804.09972). At 11.99, paths of many lengths can occur. The argument below controls the conditional variance left after revealing a path prefix. Two nonlinear order equations fix both its total and its first moment in time. Prefix interchange and a small tail estimate make these requirements incompatible. No stability-polynomial support assumption is imposed.

## 1. A random path and two identities

Fix $r=1199/100$. Index the stages from 0 to 16 and the output by 17. Write
$$
B=\begin{pmatrix}A&0\\ b^\top&0\end{pmatrix},\quad
P=rB(I+rB)^{-1},\quad S=P+P^2+\cdots+P^{17}=rB .
$$
The four SSP inequalities in the question mean exactly that $P$ is nonnegative with row sums at most one, by block inversion and $I-P=(I+rB)^{-1}$. It is strictly lower triangular. If feasible at $R>r$, the transition matrix at $r$ is
$(r/R)P_R[I-(1-r/R)P_R]^{-1}$, a nonnegative substochastic matrix by its geometric series. It suffices to exclude feasibility at $r$. Indeed, a sequence feasible at radii tending to $r$ has a convergent subsequence of transition matrices. The finite power sum divided by the radius recovers $B$, so the exact order equations would survive in the limit. The same argument applies if a tableau radius is given as a supremum.

Start at 17. At index $i$ move to $j$ with probability $P_{ij}$, or stop with the remaining probability. Let $K$ count moves and let $\mathcal F_t$ record the first $t$ attempts, including a stop if observed. A path with $K=t$ has just completed its last move at time $t$ and has yet to reveal its stop. For a fresh path from $i$ the mean number of moves is $u_i=(S\mathbf1)_i$. The four linear order equations give, for $1\le j\le4$,
$$
\mathbb E\binom Kj=(S^j\mathbf1)_{17}=\frac{r^j}{j!}.
$$
Indeed the coefficient of $P^t$ in $S^j$ is $\binom{t-1}{j-1}$ and $(P^t\mathbf1)_{17}=\Pr(K\ge t)$.

Write $D_t=\mathbb E\,\mathrm{Var}(K\mid\mathcal F_t)$ for $1\le t\le17$. These numbers are nonincreasing by total variance. Conditional on the $t$-th move to $i$, the remaining mean is $u_i$. When the stop is already visible the variance is zero. Thus
$$
D_t=\mathbb E[\mathbf1_{K\ge t}(K-t)^2]-(P^t u^{\circ2})_{17}.
$$
Use $\sum_{t\ge1}(t-1)P^t=S^2$. The two pathwise sums of the first terms with weights 1 and $t-1$ are $2\binom K3+\binom K2$ and $2\binom K4+\binom K3$, respectively, by summing powers or the binomial convolution. For $c=A\mathbf1$ the order conditions $b^\top c^{\circ2}=1/3$ and $b^\top A c^{\circ2}=1/12$ give $(Su^{\circ2})_{17}=r^3/3$ and $(S^2u^{\circ2})_{17}=r^4/12$. Consequently
$$
\sum_{t=1}^{17}D_t=r^2/2,\qquad
\sum_{t=1}^{17}(t-1)D_t=r^3/6. \tag{1}
$$

## 2. What the moments force

Use $p_k=\Pr(K=k)$ and $p=p_{17}$. All decimals below denote exact rationals. Define
$$
G(k)=k(17-k)(k-10)(k-11),\qquad H(k)=k(17-k)(k-10)(k-9).
$$
On the integers 0 through 17 these polynomials are nonnegative and
$$
\frac{k(k-9)(k-10)(k-16)}{17\cdot8\cdot7}
\le\mathbf1_{k=17}\le\frac{k(k-10)^2}{17\cdot49},\qquad
\frac{k(17-k)(1-(k-10)^2)}{70}\le\mathbf1_{k=10}.
$$
For polynomials of degree at most four, $\mathbb E f(K)=\sum_{j=0}^4 (\Delta^j f)(0)r^j/j!$ with $\Delta f(k)=f(k+1)-f(k)$. Applying this rule gives
$$
.298<p<.302,\quad p_{10}>.6458,\quad
\mathbb E G<2.873,\quad \mathbb E H<2.871,\quad
p_3\le\mathbb E G/G(3)<.001222. \tag{2}
$$

## 3. Interchanging prefixes

Let $F_t$ be the event of following $17,16,\ldots,17-t$ through the first $t$ moves. Put $X_t=\Pr(F_t,K=10)$ and
$$
h=\max\big(\{0\}\cup\{s\in\{1,2,3\}:X_{s+7}\ge.04\}\big).
$$
The $X_t$ are nonincreasing. For $1\le t\le h$, a length-ten path outside $F_t$ is at $17-t-d$ after $t$ moves, with $1\le d\le7$ since the remaining $10-t$ moves must fit. Denote this mass for each $d$ by $Y_{t,d}$.

For $1\le d\le6$, pair such a path with the unique length-17 path. The latter visits the same vertex after $t+d$ moves. Exchanging the two suffixes produces paths of lengths $17-d$ and $10+d$. The product of path weights, including any terminal stop factors, is unchanged. For fixed $t,d$ the operation is injective because the two cut positions are prescribed. Hence $Y_{t,d}p\le p_{17-d}p_{10+d}$. For $d=7$ pair instead with a length-ten path in $F_{t+7}$. Exchanging suffixes produces lengths 3 and 17, so $Y_{t,7}X_{t+7}\le p_3 p$. This works also when one suffix consists only of a stop.

Now $\min_{1\le d\le6}H(17-d)H(10+d)=88704$. The six corresponding ordered index pairs are distinct terms in $(\mathbb E H)^2$. It follows that
$$
p_{10}-X_t\le\frac{(\mathbb E H)^2}{88704\,p}+\frac{p_3p}{.04},
\qquad X_t>.635.
$$
The whole event $F_t$ is a single information atom, containing all mass $p$ and the indicated $X_t$. Thus for $1\le t\le h$,
$$
D_t\ge\min_z[p(17-z)^2+X_t(10-z)^2]
=\frac{49pX_t}{p+X_t}>9.93. \tag{3}
$$

## 4. The tail and the contradiction

Set $w_t=t-1-(h+3)$. For $t\ge h+8$ predict $K$ from $\mathcal F_t$ as follows. If a stop was seen, use the known value. Otherwise for $t\le10$ predict 17 on $F_t$ and 10 elsewhere. For $t\ge11$ predict 17. The mean squared prediction error bounds $D_t$ above. Length 17 costs zero and length 10 costs at most $49X_t\le1.96$ for $t\le10$, zero afterwards.

For $k\notin\{10,17\}$ define
$$
B_h(k)=\sum_{t=h+8}^{k} w_t
\begin{cases}
\max\{(17-k)^2,(10-k)^2\},&t\le10,\\
(17-k)^2,&t\ge11.
\end{cases}
$$
Set $B_h(10)=B_h(17)=0$, and take empty sums as zero. A finite inequality on the 18 nodes is
$$
B_h(k)\le B_h(9)\frac{G(k)}{G(9)}+B_h(11)\frac{H(k)}{H(11)}.
$$
In order $h=0,1,2,3$ the pairs $(B_h(9),B_h(11))$ are $(576,792),(256,540),(0,324),(0,144)$. The forward-difference formula bounds the corresponding means of the right side strictly by $M_h=28.8,16.9,7.1,3.2$.

The weights on $1,\ldots,h$ are negative with sum $-h(h+7)/2$. On $h+1,\ldots,h+7$ they run from $-3$ to $3$, hence their dot product with nonincreasing $D_t$ is nonpositive by pairing. All remaining weights are positive and $c_h=\sum_{t=h+8}^{10}w_t$ takes the values $15,9,4,0$. Equations (1), (3) and the prediction bound would give
$$
\frac{r^3}{6}-(h+3)\frac{r^2}{2}
\ \le\ -9.93\frac{h(h+7)}2+1.96 c_h+M_h .
$$
For each of the four choices the left side exceeds the right side by more than $1.75$. This excludes the assumed method.

## Replay and scope

Run `python3 -I verify.py` with assertions enabled. [The script](verify.py) checks the polynomial inequalities, moments and final cases using rational arithmetic. A second check enumerates all five-column bases of the nonnegative moment system. The Vandermonde rows have rank five, so each vertex is supported on at most five nodes, and smaller supports can be padded with zero weights. Exactly 54 bases are feasible. This second computation is redundant for the proof. The path identities, interchange and conditioning arguments require mathematical review. The numerical tableau scorer in the proposal addresses part (a).
