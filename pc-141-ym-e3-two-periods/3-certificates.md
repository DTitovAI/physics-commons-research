# A finite rational certificate for all spatial sizes

Use [the recurrence](2-growth.md). The needed starting test for $G_{2s}=u_0$ is

$$
D_s=2\log Z(s,2s,2s)-\log Z(2s,2s,2s)\le d(u_0),\qquad
d(u)=2\log(1+e^{-u/2})-\log(1+e^{-u}).
$$

It follows by taking $m=s$, $w=\exp(-u_0/(2s))$ in (1). The following are separate sufficient tests. $s$ can be **any** integer at least $s_0$ with the indicated defect. The certificate uses $h=2s_0$ throughout a row.

| Maximum $D_s$ | $s_0$ | $u_0$ | First cost $C_0$ | Bands | Upper bound on final size ratio | Certified $s g_M$ exceeds |
|---:|---:|---:|---:|---:|---:|---:|
| 0.13285 | 20000 | 5.27887 | 5.27843042 | 104 | 518.843 | 0.0058 |
| 0.1328 | 20000 | 5.27968 | 5.27790704 | 89 | 218.745 | 0.013 |
| 0.1328 | 5000 | 5.27968 | 5.27910286 | 101 | 441.436 | 0.006 |
| 0.132 | 500 | 5.29271 | 5.28505613 | 74 | 94.503 | 0.03 |
| 0.1301 | 20000 | 5.32396 | 5.24958676 | 51 | 21.531 | 0.14 |
| 0.1301 | 200 | 5.32396 | 5.28896378 | 59 | 39.373 | 0.075 |
| 0.069 | 200 | 6.66163 | 4.64015022 | 15 | 2.544 | 1.18 |

## Why finitely many bands suffice

For $G_L\ge u$ take $C$ rounded upward from $2(1+1/h) B_h(u-3/h)$. Check $u>C$. By (5),

$$
G_{L+1}\ \ge\ G_L+(G_L-C)/L.
$$

Thus $G_L$ stays above $u$, and $(G_L-C)/L$ is nondecreasing until we change the band. For any $v>u$ one can reach $G_{L'}\ge v$ by $L'=\lceil L(v-C)/(u-C)\rceil$, at ratio at most $(v-C)/(u-C)+1/h$. Before that stage $g_j\ge(u-C)/L$.

Starting at $u_0$, replace $u$ by $\min(10,\lfloor 10^8(u+(u-C)/16)\rfloor/10^8)$ and repeat. Each replacement strictly increases $u$, checked explicitly. Multiply the upper ratios, rounding the product up at grid $10^{-9}$. At $u=10$ retain this last cost $C_f$ forever. For the product $P$ this gives
$s g_M\ge(10-C_f)/(2P)$ for targets after the last band. To see this also for an early stop, extend the **numerical** recurrence beyond the stop, charging the full two losses per step throughout. It gives a nonincreasing sequence of $g_j$ and applies to every target up to that target's stop. Its late lower bound therefore holds at all earlier indices. No assertion about physical boxes beyond a frozen target is needed.

## Reproduction

Run [rates.py](rates.py) with Python 3 and assertions enabled. All inputs in that file are exact decimals or integers. For $0<x\le10$ use the positive series of $e^x$ through degree 50, bounding the tail by the next term divided by $1-x/52$, and invert the interval outwards. For $\log(1+p)$ use alternating degrees 12 and 13 for $0<p<1/10$. The lower test for $d(u_0)$ subtracts an upper logarithm. The cost uses an upper value of $p_*$ throughout its increasing first term, an upper numerator and lower denominator in $r_*$ and an upper logarithm. Round the cost up at grid $10^{-8}$. The smallest $u_0-6/h$ in the table is greater than 5.26. Thus every band meets the derivative restriction and the script checks $B_h(u-3/h)<3$ using its upper bound.

The output reports the first cost in units of $10^{-8}$, the final size ratio rounded up in units of $10^{-6}$, and the gap product rounded down in units of $10^{-6}$. Only the stated column of lower bounds is used in the theorem. These are sufficient constants. They do not optimize the aspect, prove necessity or evaluate any interacting Wilson integral.
