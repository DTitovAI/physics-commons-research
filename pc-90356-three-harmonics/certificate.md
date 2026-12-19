# Reproduction and enclosure details

Run Python 3.9 or later without optimization, with a C++17 compiler supporting signed 128-bit integers, from this directory.

~~~sh
python3 -B check.py
~~~

The Python program [check.py](check.py) generates integer bounds and compiles [boxes.cpp](boxes.cpp) in a temporary directory. No network, external data, numerical optimizer or floating-point decision is needed. [Recorded output](checks.txt) includes every remaining degree triple. The [proof](proof.md) gives the premises and numbers of the inequalities.

## Integer slices

The half widths in hundredths of a quarter turn, used from the indicated degree up to the next breakpoint, are

~~~text
degree  4   5   6   7   8   9  10  12  14  16  18  20  24  28
width  45  58  66  72  76  80  83  87  90  92  94  96  97  98
~~~

Each strict inequality (4) at a breakpoint is checked with upward rounding of the angle and the threshold. In the section test all vertices and section levels are multiplied by 100. Use the third cross-product component $ny-mx$ if $c\ne0$, otherwise use the second $kx-nz$. The chosen component of $w$ is nonzero since $n>0$. Values at section vertices and at crossings on every vertex pair give the exact range by convexity. Extra chords stay in the polygon. The transverse test compares the range with $400|c|$ or $400|b|$. There is also the sufficient central segment shortcut $k(H_P-2)\ge4r_0 H_P$ using the support of the smaller left polytope. Relation searches need not exhaust all relations. Any failure is passed on.

The multiplier flag zero means $dn=3$. The first pass leaves 17 flagged or minimal triples. The loop then increases positive multipliers until a certificate works and handles all larger multiples by monotonicity. For $v=(1,2,3)$ and $d\ge6$, set the first phase offset to zero by rotating the ray, and conjugate to put the second offset in $[0,2]$. Cover this interval and the third offset interval $[0,4]$ with closed squares of side $2/64$. At each center, in units of $1/64$, all 256 integer directions are available. The chosen one passes the right test with radii of uncertainty $0,1,1$ in those units, or the left test with the same coordinate radii plus $1,1,2$ on the three differences. These are sufficient throughout the square. Output counts all 8192 squares.

## Closed boxes

Work here in radians unless using the stated integer units. Parameterize
$$
 (A,B,C)=(\cos t,\sin t\cos s,\sin t\sin s),\qquad 0\le s,t\le\pi/2.
$$
Normalize phase offsets as above to $(0,\alpha,\beta)$ with $\alpha\in[0,\pi],\ \beta\in[0,2\pi]$. The ray parameter $\rho=d\theta$ gives $X=n\rho,\ Y=m\rho+\alpha,\ Z=k\rho+\beta$. The box covers four variables $(\alpha,\beta,t,s)$.

For $f=3$ the finite triples here all have $h\le21$. We can discard $0<t\le\pi/32$ analytically. Project $P(z)/z^3$ on the direction of its cubic coefficient for $|z|=1$. The projection is $\cos t+\sin t\,W$, with
$$
 W=p\cos(Y-X)+q\cos(Z-X),\qquad p=(3/g)\cos s,\quad q=(3/h)\sin s.
$$
The two distinct positive frequencies give mean zero and second moment $(p^2+q^2)/2$. Since $W\ge-(p+q)$, averaging $(\max W-W)(W+p+q)\ge0$ gives
$$
 \max W\ge(p^2+q^2)/(2(p+q))\ge1/(14\sqrt2)>1/20>\tan(\pi/64).
$$
The last inequality follows from $\pi<22/7$ and $\cos x\ge1-x^2/2$. Hence the projection somewhere exceeds one, contrary to §1. At $t=0$ only one term is present. The code includes the threshold $t=\pi/32$ in the remaining boxes.

For the contact test, $p,w$ in the code are upper bounds for the second and third prefix sums after clearing positive denominators. For $f=3$ we also divide by $\sin t$. A nonpositive cosine of the term just added suffices if the preceding prefix is nonpositive. For (2) the coefficients after dividing by $\sin t$ are $\cos t\cos s,\cos t\sin s,B\sin s$. All actual triples have $\sin t>0$. For (3), partition $[1,2]$ into 96 equal closed intervals. Use monotonicity for the two positive power factors, picking the correct endpoint according to the sign of the lower bound on the corresponding signed amplitude. Use the two endpoint values of $V_f$ and the maximum (4) when its critical radius is inside. Only a strict positive lower difference on every interval passes.

A node closes upon finding any valid direction for the entire box. Otherwise a longest edge is bisected at an integer point in its interior. If no bisection is possible and a finer search still fails the program exits unsuccessfully. Trying a finite set of directions is valid because only existence is needed and the parameter intervals are covered continuously. The successful run closed 7,151 leaves, including 578 for $3,6,9$.

## Arithmetic checks

One quarter turn is $M=32768$ ticks and unit amplitude is $S=10^7$ ticks. Cosine endpoints are enclosed by reduction to the first quadrant and Taylor through degree 26. At internal ticks use $D=10^{15}$ and the lower approximation $3141592653589793/D$ to $\pi$ (also obtainable from Machin's formula by 14 alternating terms for each arctangent). The rounded argument is within $2/D$ of the exact one. This costs at most $2/D$ on cosine. For this rounded argument, each absolute Taylor term is rounded down to a multiple of $1/D$ from the preceding term. From the second update onward the factor is at most $(\pi/2)^2/12<1/4$. Thus each term error is below $2/D$, the tail after degree 26 is smaller than $1/D$, and the margin $200/D$ suffices. Extremal ticks and crossed multiples of $\pi$ are handled explicitly. Thresholds use integer square roots on rational squares with an extra upper tick. Truncation toward zero plus one upper tick works also for negative values of $V_f$.

C++ interval products take all four corners and add one tick on each side after truncation. Nonnegative amplitudes can be clamped at zero from below. Angles have absolute size below $100M$. Amplitude intermediates stay below $2S$ in absolute value. Ordinary products cost at most $4S^2$, and the prefix tests use at most $3(2S)25^3$ in signed 64-bit arithmetic. Python checks every radial-table entry against $2^{63}$ and the corresponding products and sums use signed 128-bit arithmetic. The largest tree in the recorded run has fewer than 2300 nodes. A run with undefined-behavior checks is an additional diagnostic.
