# Verifying every measurable cut of a continuous pair law

This is the computer-assisted part of [the protocol](proof.md). Run `python3 check.py` with Python 3.10 or later. The verifier uses integer arithmetic throughout and no external optimizer. [Recorded output](checks.txt).

## Reduction to eight fractions

Let $A$ be any cut and $z_i$ its fraction of the proposal probability conditional on sector $i$. Let $G$ be the symmetric adjacency matrix with offsets $3,4,5$ modulo eight. It has zero diagonal and row sum three. Conditional independence gives $8Q(A\times A)=z^TGz/3$.

Let $f_i$ be the increasing quantile function of $D$ conditional on that sector, and $\Phi_i(t)=\int_0^t f_i$. The least target mass in a sector fraction $t$ is bounded below by $\Phi_i(t)$ in conditional units, by taking the lowest density values first (equivalently integrate level-set bounds). No regularity of the cut is required. Thus it suffices to show on the whole real cube
$$
 J(z)=\sum_i\Phi_i(z_i)-z^T Gz/3\ge0.
$$
It is continuous. Since $\sum_i\Phi_i(1)=8$, the same expression at $1-z$ with the conditional quantiles of $2-D$ gives exactly $J(z)$. Positivity of $2-D$ is part of (A). Normalization is used only for this complementary identity.

## Enclosures

Split each sector into $N=32$ equal angular cells, $M=8N$. They have equal probability inside that sector. Distances on the angular circle are in units $\pi/M$. Reflection $t\mapsto\pi-t$ and periodicity reduce $\theta$ to $[0,\pi/2]$, permuting the graph. For each closed parameter box $[c,d]/S$ and $[x,y]\pi/M$, where $S=10^8$, `rows` produces arrays $L_i,D_i$ of $N$ sorted integer lower bounds for the conditional quantiles of $D$ and $2-D$, respectively, in units $1/S$. Here $D_i$ denotes an array and $D$ a density.

For cell $[j,j+1]$, enclose both $|\cos t|$ and $|\cos(t-\theta)|$ by folding distances to multiples of $\pi$ into $[0,\pi/2]$. Extrema occur at endpoints or multiples of $\pi/2$. The constants in `cosbounds` enclose $\pi$ by $3.14159265,3.14159266$ (also checked in [stress.py](stress.py) by the arctangent series). Taylor through degree 18 gives a lower bound and through 16 an upper bound because the omitted tails alternate with decreasing magnitudes. Terms are rounded outwards with floor and ceiling. In `pref` the bounds on $c_{\rm actual}|\cos t|$ give bounds on $1-c_{\rm actual}^2\cos^2t$ and then on its square root by integer square root. Positive multiplication and division bound the prefactor in $F$. Apply the positive part with the opposite endpoints of the subtracted term. Subtract or add $1/100$ and intersect with $[0,2]$. Sorting the cell lower bounds is valid since the density dominates the corresponding step function pointwise and each cell has mass $1/N$. Apply the same argument to $2-D$.

## Certifying the continuous minimum

Write $v=Nz$. Each call `rec(l,h)` covers a real box $l\le v\le h$ with integer endpoints. It only needs to exclude **global** negative minimizers. The initial box is the whole cube. At such a minimizer, varying just coordinate $i$ minimizes the quantile integral minus a linear term of slope $2(Gz)_i/3$. This follows from the zero diagonal. A prefix beyond the total available mass with density at most that slope cannot minimize. Consequently
$$
 v_i\le \#\{k:3N L_{ik}\le 2S(Gh)_i\}.
$$
For the complement,
$$
 N-v_i\le\#\{k:3N D_{ik}\le S(6N-2(Gl)_i)\}.
$$
These comparisons include ties. Applying either test any finite number of times is safe. Inconsistent boxes disappear. If $h^TGh=0$ or $(N-l)^TG(N-l)=0$, use the corresponding nonnegative quantiles.

For the other boxes let $m=l+h$, $r=h-l$. Entrywise nonnegativity gives
$$
 v^TGv\le (Gm)\cdot v-\tfrac14 m^TGm+\tfrac14 r^TGr.
$$
Let $P_i(t)$ interpolate the prefix sums of $L_i$ at integer counts. An exact lower bound on $12SN^2 J(v/N)$ is
$$
 S(m^TGm-r^TGr)+4\sum_i\min_{0\le t\le N}
      \{3N P_i(t)-S(Gm)_i\,t\}.
$$
Each minimum is at the number of entries $3N L_{ik}\le S(Gm)_i$, since the slopes increase. Relaxing the one-variable minimizations to the entire count interval is safe. This is `tangent`. It is also applied to the complementary arrays with $2N{\bf1}-m$.

Otherwise bisect one count interval with width greater than one into two **closed** children. No rounding to discrete cuts occurs. If the tests cannot certify a box the outer recursion subdivides a parameter interval and retries both children. It fails by assertion if it runs out of resolution. The run certified 80 terminal parameter boxes covering the original rectangle. Diagnostic node counts include trials on coarser boxes. None of those failed trials counts as a proof. The output depends only on this integer computation. The second replay in [stress.py](stress.py) uses a different cosine enclosure and branching order.
