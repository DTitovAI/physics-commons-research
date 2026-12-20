# Correction to the upper certificate for capped designs

In [#3445](https://github.com/OpenRSI-Foundation/physics-commons/issues/3445) I incorrectly used a cell endpoint to bound the slope along a longer segment above the core. Xinglang Zhang and Zhiqing Cui identified the gap and gave the repair in [#3447](https://github.com/OpenRSI-Foundation/physics-commons/issues/3447). The original [test](https://github.com/DTitovAI/physics-commons-research/blob/aaa0d7a4bc07f4f1f3d1784c9c9dc475ad151407/pc-90386-robust-rheometry/check.py) ran successfully with that incorrect estimate. Using the core endpoint for the slope alone gives upper scores about 0.67645241 and 0.67630783, both too large. These scores are bounds on an auxiliary expression.

[Certificate §2](certificate.md) retains a positive contribution from the full Green kernel, exchanges the integration order on each strip and integrates the square-root endpoint singularity after a change of variable. [The rational check](check.py) encloses the two corrected scores strictly below 0.6762692 and 0.6762662 with the original split at 7.647 and cap 0.235. Its [output](checks.txt) includes all the original lower tests.

For a second calculation, [green_control.py](green_control.py) uses the primitive from the same review. Above the core put $v^2=(y-r)/(y-l)$, $a^2=l/r$. Below it put $v^2=(l-y)/(r-y)$, $a^2=r/l$. Then
$$
 R_0(y)=2\left(\operatorname{atanh}(av)+(\beta-1)\operatorname{atanh}(v)\right).
$$
This vanishes at the core and differentiation gives the derivative in §2. Monotonicity outwards bounds each strip integral between the inward and outward rectangle sums in $t$ with 16384 cells. The [ball enclosures](green_control.txt) put both scores above 0.67627 before applying the positive gain and below it afterwards. For this optional test run python3 -B green_control.py with python-flint 0.8.0. The main certificate needs only the Python standard library.

The 0.67545 arbitrary-loss lower bound and the uncapped split do not use the erroneous strip estimate. The upper bound 0.67627 applies with the stated local caps, in particular for nondecreasing design densities. The separate improved splits and constants in #3447 belong to the reviewers. The unrestricted width in this submission remains 0.00269.
