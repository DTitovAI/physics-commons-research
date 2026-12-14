# Interval proof of the passage data

Files for the proof are [arcs.txt](arcs.txt), [cert.cpp](cert.cpp) and [audit.py](audit.py). The proof input is the integer table, independent of any numerical search. All three passages start at the identical chart with the same ordered basis. Each block starts with an integer step count and nominal duration per step in multiples of $2^{-52}$. Each chart has nine integers giving center and two column vectors in turns with denominator $2^{52}$. Endpoints are checked by exact signed permutations of all three vectors, with the translations of Section 2 of [the proof](proof.md) added only to the center. Intermediate coordinates are lifted, with no reduction of positions between steps.

## Arithmetic

The fixed-point arithmetic and the sine, cosine and derivative jets are adapted from [the earlier ABC replay](https://github.com/DTitovAI/physics-commons-research/blob/f3959cd6c1b420091a2318d0debf031129b5cfc9/problem-77-abc/replay.cpp). Here range reduction divides the turn by four before multiplying by the quadrant number. The flight, mixed-coordinate and departure checks are new. A unit is $2^{55}$ ticks, products use signed 128-bit intermediates and every endpoint division rounds outward. The verifier requires arithmetic right shift for negative signed products. The turn in radians is enclosed by ticks 226375608064910088 and 226375608064910089. The Python test proves this using the Machin identity and the alternating arctangent series with 24 and 25 terms.

At the midpoint of each argument the reduced angle has absolute value below one. Degree-19 sine and cosine Taylor polynomials have errors at most $1/20!<2^{-55}$. Add one tick, rotate back by the integer quadrant, and extend to the whole argument interval by a first derivative and the absolute quadratic remainder. This also works when the argument straddles a quadrant boundary.

## Enclosing a nominal flight

Use the time jets of $S_i=\sin x_i$, $C_i=\cos x_i$ and $F_i=S_{i-1}+C_{i+1}$ cyclically, with $\dot S_i=C_i F_i$, $\dot C_i=-S_i F_i$. The time variable in the code is scaled by 16. First derivatives with respect to both square coordinates are propagated by the product rule. The following estimates refer to unscaled time. At every point the absolute order-$j$ Taylor coefficients of $S,C$ are bounded by $2^j$, by convolution and division by the order. A parameter variation starts below $1/100$ in maximum norm and stays below one over a flight of length less than one because the Jacobian row sum is at most two. Thus order-zero derivatives of the sines and cosines are bounded by one. At order $j$ their parameter derivatives are bounded by $(j+1)2^j$, since differentiating each product in the recurrence at order $j$ gives factors $k+1$ and $j-k+1$ with sum $j+2$.

It follows that the coefficients at order $r\ge1$ for position and its variations are bounded by $2^r/r$ and $2^r$, respectively, also at intermediate times. For a step at most $1/32$ the remainder after degree 11 is at most $(2/32)^{12}=128/2^{55}$. This remainder is added to every component. Alongside the entire initial square a separate trajectory propagates its center. At each step the direct position box is intersected with the enclosure from that center and the two full derivative columns via the mean-value theorem. Both contain the true image.

## Crossing time and landing

Write $N$ for the cross product of the target chart columns each multiplied by 16384. With $\delta$ denoting the offset of the propagated center from the target center at nominal time, $U,V$ the propagated derivative columns, the signed distance numerator lies in
$$
 N\cdot\delta+ (N\cdot U)[-1,1]+(N\cdot V)[-1,1].
$$
Start with the duration window of radius $\lfloor2^{55}/1000\rfloor$ ticks. Inflate the position enclosure by twice the window radius in radians since the component speed is bounded by two. The interval of normal speeds $N\cdot F$ excludes zero. Dividing the negated distance by it gives a strict interior subinterval. The intermediate value theorem, strict monotonicity and the mean-value theorem give a unique crossing in this window for every source point. Radius refinements preserve inclusion.

The center landing offset equals the projection of $\delta$ along the mean velocity over its time correction, using $P(z)=z-F(N\cdot z)/(N\cdot F)$. The same interval of velocities contains this mean and the velocities at all actual hits. The derivative at a hit is the projection along its instantaneous velocity of the fixed-time variation there. Over a time correction of magnitude at most $r$, each variation $U$ at nominal time changes by at most $2r\|U\|_\infty/(1-2r)$ by the Jacobian row bound. The duration derivative is $-N\cdot U_{\rm hit}/(N\cdot F_{\rm hit})$, and likewise for $V$. Dual rows from the target cross products convert the projected offsets and columns to target coordinates. Direct interval evaluation verifies (1) of the main proof, the time windows and the transversality test on the initial chart. No exclusion of intermediate returns to unrelated planes is needed.

## Departure windows and tests

Starting from the final allowed first coordinate $[-1,1]$, pull the intervals backwards. For $a,b$ interval enclosures of $f_p,f_q$ and $J$ the next allowed interval use
$$
 [-1,1]\cap (J-f(0,0)+[-\sup|b|,\sup|b|])/a.
$$
The mean-value theorem encloses every possible departure. The sign of $a$ is fixed on the square. This gives the disjoint windows in the proof without using a nominal trajectory as a true orbit.

[Regular output](regular.txt) and [half-step output](fine.txt) use the same arithmetic implementation with different step caps. The second build enabled undefined-behavior diagnostics. The Python audit checks the period correction, the eight sign vectors, the integer windings for 1331 sample triples, four invalid inputs and an exact lower bound on the exponential sum in the entropy proof. Its degree-23 Taylor polynomials for $\exp(-x)$ underestimate the function by the sign of the remainder for $x>0$.
