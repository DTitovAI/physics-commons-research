# What finite dark windows can determine about the loss of ultracold molecules

Denis Titov, 4 December 2026. Physics Commons PC-369. Partial result submitted for expert review.

A saturated chopped trap probes an integrated distribution of return times. For arbitrarily distributed classical lifetimes, we derive the sharp range of permanent loss compatible with finitely many measured **return probabilities**, its sharpening by an independent mean-lifetime bound, a split-window test and a finite-bright-intensity correction. We then analyze the reported **molecule numbers** of Gregory et al. using an additional, stated two-body exposure model. Two explicit return laws, with permanent fractions 0 and approximately 0.63252, predict the same six number ratios within their individual published standard errors. These fractions describe two possible models. The data do not establish either as the RbCs branching ratio. [Experiment](https://arxiv.org/abs/2002.04431) · [Original numerical data](https://doi.org/10.15128/r2j9602061h)

## What the dark interval measures

Consider independent encounters born uniformly in phase in a periodic trap. Define $a$ as the probability of prompt return to the specific detected molecular channel. The subprobability measure $\mu$ on $(0,\infty)$ describes delayed returns in darkness. Let $q=\mu((0,\infty))$ and $p_\infty=1-a-q$. Permanent loss here includes population that never returns to the *detected channel*. Assume the dark return law and formation rate are independent of the illumination protocol and that any bright exposure removes a delayed complex in the saturation limit. If $x$ is the length of one dark interval, $P$ the period and $d=x/P$, uniform phase gives

$$R_d(x)= a+\frac{d}{x}H(x),\qquad H(x)=\int (x-t)_+\,\mu(dt).$$

Indeed a delayed trajectory of duration $t$ fits within a dark interval for a set of birth phases of length $(x-t)_+$. For several disjoint dark intervals $x_j$ per period, separated by positive bright intervals, $R=a+\sum_j H(x_j)/P$. Given two different dark duties at a common $x$, $a=(d_2R_1-d_1R_2)/(d_2-d_1)$ under the same assumptions. With an entire curve the right derivative $H'_+(x)=\mu((0,x])$ identifies the delayed law, including atoms. The underlying integrated-distribution transform is classical. [Gushchin and Borzykh, Section 2](https://www.vmsta.org/journal/VMSTA/article/99/text)

## Sharp finite-data theorem

Suppose $a$ is known, $0=x_0<x_1<\cdots<x_m$, $m\ge2$, $H_0=0$ and $H_i=x_i(R_i-a)/d_i$. Write $s_i=(H_i-H_{i-1})/(x_i-x_{i-1})$. For any proposed total delayed mass $q$, the following conditions are necessary and sufficient.

1. $0\le s_1\le\cdots\le s_m\le q\le1-a$.
2. If $s_1>0$, then $s_2>s_1$.

Monotonicity follows by integrating the nondecreasing return CDF. For $s_1>0$ there is positive mass in $(0,x_1)$, and its positive first moment implies $s_1<\mu((0,x_1))\le s_2$. For sufficiency, if $s_1>0$, choose $s_1<b<s_2$, put a mass $b$ at $x_1(1-s_1/b)>0$ and increase the CDF to $s_2$ at $x_1$. For $s_1=0$, begin at zero and reach $s_2$ at $x_1$. Set each later interval's CDF to its secant by a jump at its left endpoint, then increase it to $q$ at $x_m$. This constructs every observation and uses only positive delays.

Consequently $p_\infty$ ranges over the entire interval $[0,1-a-s_m]$ for compatible data. If there is an independently known bound $\int t\,\mu(dt)\le q\tau$, the inequality $\int t\,\mu(dt)\ge x_mq-H_m$ gives $q\le H_m/(x_m-\tau)$ when $x_m>\tau$. The construction above attains the minimum first moment for every admissible $q$ because all mass lies at or before $x_m$. Intersecting the two conditions therefore gives the exact interval

$$ \max\!\left(0,1-a-\frac{H_m}{x_m-\tau}\right)\le p_\infty\le 1-a-s_m \qquad (x_m>\tau). $$

An empty interval rules out the assumptions. If $x_m\le\tau$, the original interval still applies. For example, take $a=0$, dark times $(1,2,4)$ and $H=(1/8,1/2,3/2)$. Every permanent fraction between 0 and $1/2$ is possible. A conditional mean bounded by 2 changes the sharp interval to $[1/4,1/2]$. A mean obtained by fitting a single exponential to the same chopped data is not independent input for this test.

Splitting one dark interval of length $x+y$ into two of lengths $x,y$ at fixed cycle period and total bright duration reduces the return probability by

$$ \frac{1}{P}\int \min\{t,x,y,(x+y-t)_+\}\,\mu(dt). $$

This follows by subtracting the three hinge functions. The kernel is positive for $0<t<x+y$ and zero for longer returns. A larger return after the split is incompatible with the saturated, protocol-independent, uniform-phase model. A pulse-synchronous formation rate or coherent dynamics would require a different comparison.

## Finite bright intensity

Suppose bright light adds a constant independent Poisson killing rate $\kappa>0$ and produces no other change. For one dark interval $x$ and one bright interval $b=P-x$, write $t=kP+r$, $0\le r<P$. Put $l=\max(0,r-x)$ and $h=\min(r,b)$. The probability of surviving bright light conditional on return time $t$ is

$$K_\kappa(t)=\frac{e^{-\kappa kb}}{P}\left[ |x-r|e^{-\kappa l}+|r-b|e^{-\kappa h}+\frac{2}{\kappa}(e^{-\kappa l}-e^{-\kappa h})\right].$$

Across uniformly distributed starting phases, the overlap of a circular interval of length $r$ with the bright interval ranges from $l$ to $h$. Its two plateaus have lengths $|x-r|$ and $|r-b|$, and its two ramps each have unit absolute slope. Integrating $e^{-\kappa\,\mathrm{overlap}}$ gives the formula. The return probability is $R_\kappa=a+\int K_\kappa(t)\,\mu(dt)$. In particular, for any $0<\delta\le b$,

$$0\le R_\kappa-R_\infty\le \mu((0,\delta))+q\left[e^{-\kappa\delta}+\frac{2+e^{-1}}{\kappa P}\right],$$

where $R_\infty$ denotes saturated illumination. For $\delta\le t<P$, the high plateau contributes at most $e^{-\kappa\delta}$, the ramps at most $2/(\kappa P)$ and the low plateau contributes either the saturated probability or at most $1/(e\kappa P)$ from $l e^{-\kappa l}$. For $t\ge P$, survival is at most $e^{-\kappa b}$. A bound uniform over arbitrarily fast delayed returns would also have to control the mass near zero.

## Applying the test to the six RbCs measurements

Gregory et al. report $A=N_{\rm mod}/N_{\rm mod+CW}-1$. The hold is 200 ms, the dark duty is $3/4$ and the six frequencies span 1–5 kHz. We use the six archived values and their published errors from Fig. 3(b). The authors' rate-equation fit gives a complex lifetime of 0.53(6) ms before the additional density-calibration uncertainty. Our bounds use their individual points without imposing an exponential. Other bialkali experiments and recent work have also investigated persistent losses, nonstatistical lifetimes and coherent mechanisms. [Gregory et al.](https://arxiv.org/abs/2002.04431) · [Bause et al.](https://arxiv.org/abs/2103.00889) · [Gersema et al.](https://arxiv.org/abs/2103.00510) · [Statistical lifetime limits](https://arxiv.org/abs/2604.12063) · [Coherent model](https://arxiv.org/abs/2610.41075)

For this calculation assume that $\dot N=-\beta(1-R)N^2$ with a common effective exposure $E=\beta N_0t_{\rm hold}$ across frequencies and the paired reference shots, and that added CW removes all delayed complexes without affecting prompt returns. This assumes negligible transient storage, phase-independent encounters and a common effective spatial profile or equivalent integrated exposure. Then

$$Y=\frac{A}{1+A}=1-\frac{N_{\rm mod+CW}}{N_{\rm mod}}=\alpha\frac{R-a}{1-a},\quad \alpha=\frac{E(1-a)}{1+E(1-a)}. $$

Thus $G=xY/d$ is the integrated distribution of the scaled measure $\alpha\mu/(1-a)$ for $a<1$. Frequency-dependent heating, density, incomplete bright killing, transient populations or background loss can change this inference. The original experiment discusses heating and density calibration. The transformed ratios are not direct measurements of return probability.

At increasing $x=(0.150,0.1875,0.250,1/3,0.500,0.750)$ ms, the central secants of $G$ are $(0.05072,0.25836,0.26194,0.26031,0.46304,0.36772)$. A positive distribution requires nondecreasing secants. Put a box of half-width $k$ times each quoted standard error around each original ratio. An exact rational bisection bounds the smallest compatible common multiplier between 0.26514653 and 0.26514656. Thus the departures of the central values from convexity are accommodated well inside one marginal error per point. Such boxes do not define a joint confidence region.

Within the one-error boxes the least **scaled** delayed mass lies between 0.29398585 and 0.29398588. Since $\alpha\le1$, the corresponding permanent fraction *among nonprompt encounters* is at most 0.706015 under these model and error-box assumptions. At the illustrative common exposure $\alpha=4/5$ and $a=0$, a constructive law with permanent fraction 0.63251766 and a second law with zero permanent fraction give identical predictions at all six dark intervals. The second law returns the remaining mass at 1.75 ms. The six shared predicted values of $A$ are $(0.083984,0.115928,0.153450,0.183291,0.214717,0.236611)$, each within its own published error. This comparison supplies neither an estimate of the actual branching ratio nor a microscopic explanation of persistent loss in other species.

For reproducibility, at every knot transform the endpoints of the ratio box through $A\mapsto (x/d)A/(1+A)$ after intersecting with $A\ge0$. Form the lower convex hull of the upper endpoints and the origin. Every admissible convex function lies below that polygon by convexity. For a prescribed maximum slope $c$, cap its segment slopes at $c$ and integrate from zero. This is the greatest convex minorant respecting the cap, since before the first capped segment the hull is already maximal and subsequently no admissible slope can exceed $c$. Feasibility in the closure holds precisely when this curve clears every lower endpoint. The lower bisection endpoints allow a zero-delay atom in the scaled measure. The constructive upper endpoints are obtained with an extra zero knot at 0.001 ms, and their individual strictly positive delayed atoms are verified by direct substitution. The saved output gives the bracket endpoints and one explicit rational law.

## Reproduction and data credit

Run from this directory with Python 3.9 or later. Each script uses the standard library. `checks.json`, `finite_light.json` and `rbcs.json` contain the outputs. The exact synthetic checks cover 221 return laws, 663 extremal constructions and 27 split-window comparisons. An independent integration of the finite-light exposure checks 4,320 kernels.

```sh
python3 -B return_bounds.py
python3 -B finite_light.py
python3 -B rbcs.py
```

`Fig3b.csv` is the unchanged measurement file in *Loss of ultracold RbCs molecules via optical excitation of long-lived two-body collision complexes (dataset)* by Philip Gregory and Simon Cornish, Durham University, 2020, CC BY 4.0. Its SHA-256 is `dedf913e3f6c5af1be87f12971df61313a7abaa01d46cc3abac68f036abcab8a`. [Dataset and author credit](https://doi.org/10.15128/r2j9602061h) · [License](https://creativecommons.org/licenses/by/4.0/) · [Physics Commons PC-369](https://openrsi.foundation/openrsi-physics/#commons/p/PC-369)
