# Recovery with the actual rank and spectral constraints

Use the notation of [proof.md](proof.md) and equations (7)–(10) in [lower.md](lower.md). We construct low oscillations first, then **move their squared mass** before determining the high coefficients. There is no requirement that the cumulative signed sum vanish between consecutive low packets.

## 1. Block lengths and transport

Fix an arbitrarily small tolerance $\eta>0$. In the budgeted case choose an integer-valued step function $k(x)\ge1$ on $x\ge0$ with finitely many jumps per compact interval, polynomial growth and
$$
 \int_0^\infty 1/k(x)\,dx<1,\qquad
 \int_0^\infty c(x)(k(x)-1)\,dx<K+\eta .
$$
To obtain it, start from the minimizing integers at the maximizing $a$ in (1). Increase the length by one on a small interval of constancy to gain strict slack at arbitrarily small cost. On a sufficiently small initial interval set $k=2$. Beyond a sufficiently large integer $R$ take $k=(j+1)^2$ on $[j,j+1)$, $j\ge R$. These changes cost arbitrarily little in both integrals by the tail bound (5). On the remaining compact interval there are only finitely many transitions since $c$ is positive, analytic and nonconstant. In the unrestricted case simply set $k=1$ and use no integral constraint.

Assign integer delays $s\ge0$ with probabilities $\pi_s(x)$ so that $s\ge k(x)-1$ on their support, and
$$
 d(x)=\sum_s s\pi_s(x),\qquad \int c(x)d(x)\,dx<K_{\rm rank}+2\eta .
 \tag{14}
$$
Use the shortest delay except in small fixed transition zones. At a jump mix the two delays on the side with smaller required delay, reaching the larger one at the jump. Use continuous piecewise linear probabilities. In the quadratic tail one may use width $1/4$ at every jump, increasing $R$ first if needed. In the unrestricted case take delay 1 near zero and interpolate to zero in a small interval. Thus always use delay 1 alone near zero. On $[0,Y]$ both maximum delay and the Lipschitz constants can be bounded by polynomials in $1+Y$, with constants depending on $\eta$. The same holds for the number of jumps.

Take $Y=60\log(1/h)$, for $h$ sufficiently small. Use just indices through $\lceil 2Y/h\rceil$. Within each run of constant $k(ih)$ make consecutive blocks of that length, shortening the last block as needed. Mark each start. The number is at most
$$
 h^{-1}\int_0^{2Y}1/k(x)\,dx+O_\eta(1+Y)
$$
in the budgeted case, hence at most $\lfloor1/h\rfloor$. The unrestricted count is $O(Y/h)\ll n$. The high index $i+s$ receiving mass from low index $i$ has a mark at or after $i$ and at or before $i+s$. Indeed this holds if $i$ is a mark. Otherwise it takes at most $k(ih)-1$ steps to the next mark. We use only departures with $ih\le Y+2h$, so the final block boundary causes no difficulty.

## 2. The exact packet construction

First work without normalizing the signed sum. Set $z_{-1}=0$ and use the low partial sums
$$
 S_i=(-1)^i z_i,\qquad
 z_i=\sqrt{\frac{h h_i}{\gamma_*\sqrt h}}\,Z((i+1)h)
 \quad\text{if }(i+1)h\le Y,
$$
zero after that. Include the last increment back to zero. Compute
$$
 a_i=\frac{\gamma_*\sqrt h}{4h_i}(z_i+z_{i-1})^2,\quad
 \hat f_j=\sum_{i+s=j}a_i\pi_s(ih),\quad
 \hat F_j=\sum_{p\le j}\hat f_p,\quad
 T_h=2\sum_i a_i .
$$
Use high cumulative masses $\hat D_j=T_h\hat F_j/(T_h-\hat F_j)$, so $\Phi(\hat D_j,T_h)=\hat F_j$ and the last mass is $T_h$. Choose the high increments to be
$$
 \alpha_{n-j}=\sqrt{\delta_j(\hat D_j-\hat D_{j-1})}.
$$
All intervening increments vanish. Let $s_h$ be the sum of the high increments, positive for small $h$. Divide all increments by $s_h$ to obtain $S_n=1$. Both sides of any mass comparison are then scaled by $s_h^{-2}$.

Let $l_p,e_p$ denote the start and end of block $p=1,\ldots,r$, and $l_0=-1$. Before normalization the low squared mass in $A_i$ units totals $4\sum_i a_i=2T_h$, and the high mass totals $T_h$. For every transfer with positive mass arriving at $j=i+s\le e_p$, §1 gives a mark between $i$ and $j$ inclusive. It is no later than $l_p$, so $i\le l_p$. Since the outgoing fractions sum to one, this gives
$$
 \hat F_{e_p}\le P_{l_p}:=\sum_{i=0}^{l_p}a_i .
$$
Every transfer lands inside the list for small $h$ since its departure is at most $Y/h+2$ and its delay is bounded by a polynomial in $1+Y$. Thus all nonzero low increments lie at or before the last start.

Form $L_p$ from the direction of $q$ in physical coordinates $l_{p-1}<i\le l_p$ and $H_p$ from the direction of $q$ on coordinates $n-j$ for $l_p\le j\le e_p$. For a zero restriction choose any unit vector supported on the indicated nonempty set. These sets are disjoint since $2Y/h+2=o(n)$, so the columns $L_1,\ldots,L_r,H_r,\ldots,H_1$ form an isometry $U$. They span $q$ in the sense $UU^tq=q$. For $z=U^tq/\|q\|$ (distinct from the scalar amplitudes $z_i$ above), the paired fractions in [proof.md](proof.md) are
$$
 H_p^*=\frac{4P_{l_p}}{3T_h},\qquad
 B_p^*=\frac{\hat D_{e_p}}{3T_h}.
$$
The common normalization cancels. As $T_h>0$, $H_p^*\ge4B_p^*/(1+3B_p^*)$ is exactly $P_{l_p}\ge T_h\hat D_{e_p}/(T_h+\hat D_{e_p})=\hat F_{e_p}$. The packet completion therefore applies.

Every allowed pair $L_b,H_p$ has $b\le p$. Its physical indices satisfy $i\le l_b\le l_p\le j$, so $i+(n-j)\le n$. All low-low sums are at most $2l_r\le n$ for small $h$. Thus $A=U(zz^t+R)U^t$ has the required physical zeros. It has simple eigenvalue $1$ on $Uz=q/\|q\|$, with nonzero overlap $v(0)^tq=1$ after normalization, and all other eigenvalues in $[-1/2,1/2]$. In the budgeted case §1 gives $\operatorname{rank} A\le2r\le2\lfloor 1/h\rfloor=2\lfloor n^{1/3}\rfloor$. In the unrestricted case the same construction uses the larger count of §1, still fitting in the two disjoint index ranges.

## 3. Accuracy of the high profile

For the following bounds the fixed tolerance is understood. Write $O_{\log}(h^j)$ for $O(h^j(1+|\log h|)^C)$ for some fixed $C$. All active indices satisfy $i\le 2Y/h+2$. Before the negligible truncation,
$$
 \sqrt{a_i/h}=\tfrac12\left[Z((i+1)h)+\sqrt{h_{i-1}/h_i}\,Z(ih)\right]
$$
with second term zero at index zero. The square-root ratio for $i\ge1$ is $1+O(1/i)$. By (5), $Z$ is Lipschitz, $Z(x)=O(x)$ near zero and it and its derivative decay exponentially up to polynomial factors. Thus $\sqrt{a_i/h}=Z(ih)+O(h)$ uniformly, including at the truncation. The per-cell estimate of the alternating remainder in (7) needs the weight at the origin. With $Z_i=Z((i+1)h)$ below the truncation and zero thereafter, let $E_i=Z_i-\sqrt{h_{i-1}/h_i}Z_{i-1}$ for $i\ge1$ and $E_0=Z_0$. Substitution of the $z_i$ of §2 into (7), using $d_i h_i=8/(\pi(i+1/2))$, gives the exact unnormalized summand
$$
 \frac{s_n}{4}\bar d_i(z_i-z_{i-1})^2
 =\frac{\bar d_i/d_i}{4(i+1/2)}E_i^2 .
$$
The beta integral bounds the numerator ratio by 2. The Lipschitz estimate and $|Z(ih)|/i=O(h)$ give $E_i=O(h)$ away from the cutoff. This also holds at zero and at the final drop to zero by (5) and $Y=60\log(1/h)$. Thus the bound per cell is $O(h^2/(i+1))$, including the first cells. Summation through $\lceil 2Y/h\rceil$ gives $O(h^2(1+\log(1/h)))=o(h)$. The final boundary term in (7) vanishes because $S_m=0$. This is the order needed below.

The redistributed increments satisfy
$$
 \sqrt{\hat f_j/h}=Z(jh)+O_{\log}(h).
$$
To see this, near zero there is just a shift by one, giving also $\hat f_0=0$. Elsewhere compare the Euclidean norm of the entries $\sqrt{\pi_s((j-s)h)}\sqrt{a_{j-s}/h}$ to that with $Z(jh)$ in the second factor. Use the Lipschitz bound on $Z$ and polynomially many delays. The sum of the probabilities at the shifted arguments differs from one by $O_{\log}(h)$ by their Lipschitz bounds. When some $j-s<0$, the only relevant probabilities near zero are those already treated. Tails beyond the last active index are exponentially small for $Z$.

Consequently $T_h=t+O_{\log}(h)$ since $\int Z^2=t/2$, and $\hat F_j=\Phi(B(jh),t)+O_{\log}(h)$ by Riemann sums. The inverse formula gives
$$
 \sqrt{(\hat D_j-\hat D_{j-1})/h}=
 \frac{T_h\sqrt{\hat f_j/h}}{\sqrt{(T_h-\hat F_j)(T_h-\hat F_{j-1})}}
 =v(jh)+O_{\log}(h).
$$
Here $T_h-\hat F_j\ge T_h/2$ and $t>0$. From (10), $s_h=1+O_{\log}(h)$. Let $u_h$ be the interpolant on the $\delta$ mesh after normalization, zero beyond the last high increment. The mesh differs from $ih$ by $O_{\log}(h^2)$ there. We have
$$
 \|u_h-u\|_2+\|u_h'-u'\|_{L^2((1+1/x)dx)}=O_{\log}(h).
$$
Indeed on the first cell $u_h'=0$ and $v=O(x)$. On the remaining active interval use the uniform bounds just proved, summing the weight $1/x$ only from $\delta_0$ onwards. Outside it use (5).

The tangent plane to the concave function $\Phi$ along the minimizer gives $J(u_h)\le\int (u_h^2+w u_h'^2)$ with $w$ in (4), since $\Phi$ is homogeneous of degree one. The cross term against $u$ vanishes by (4) and the common boundary value. Thus
$$
 I\le J(u_h)\le I+\int[(u_h-u)^2+w(u_h'-u')^2]=I+o(h).
 \tag{15}
$$
This explains why the smoothing at changes of integer spacing need not match a first variation of the profile.

## 4. Price of a transported unit

The high loss equals $\int u_h^2-h/2+o(h)$ by trapezoidal integration. The squared-increment trapezoid error is bounded by $\max\delta_i^2\int u_h'^2/6$ on the active mesh, and (10) controls the weights. For the low term in (7) subtract the derivative cost in $J(u_h)$. Writing $r_j$ for the cell average defined in [lower.md](lower.md), this gives exactly, apart from the alternating remainder,
$$
 s_h^{-2}\left[
 \sum_{j\ge1}(K_j-r_j)\hat f_j+
 \sum_{i,s}a_i\pi_s(ih)(K_i-K_{i+s})\right].
 \tag{16}
$$
On each compact interval inside $(0,\infty)$ the two sums divided by $h$ tend there to the integrals of $c/4$ and $cd$, respectively. This follows from (8), the uniform increment estimates and the mean $1/2+o(1)$ in each cell. For the second sum, $(K_i-K_{i+s})/h\to s/x^2$ for each fixed delay.

Here are bounds justifying passage to the full interval. On the active mesh for $j\ge1$,
$$
 |K_j-r_j|\le C/(h j^2)+C/(hn),\qquad
 0\le K_i-K_{i+s}\le C(s+1)/(h(i+1)^2).
$$
The first follows from (8), $\delta_i/h=1+O((i+1)/n)$, and the two endpoints of the cell. The second follows from (8) and the finite first index. The $1/(hn)$ term contributes $o(h)$ before division by $h$. Near zero the delays equal one, $a_i\le C h((i+1)h)^2$ and $\hat f_j\le C h(jh)^2$ for $j\ge1$, giving a total divided contribution $O(\epsilon+h)$ on $[0,\epsilon]$. Beyond $ih>R$ the $a_i/h$ have an exponential upper bound times a fixed polynomial, and delays grow at most polynomially in $ih$. For incoming indices $jh>R$, the source $ih$ exceeds $R-1$ for small $h$, since $h$ times the largest active delay tends to zero. These facts give uniformly vanishing tails. As $s_h\to1$, (14)–(16) prove the reverse bounds of (2) after letting $\eta\downarrow0$. The strict slack in the block count absorbs the floor in the rank budget.
