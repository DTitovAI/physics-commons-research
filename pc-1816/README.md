# The smaller question alphabet in qutrit pseudo-telepathy is exactly four

With arbitrary finite measurements on two qutrits, three inputs at one party always leave a local fraction of at least $1/2592$. Four inputs suffice: one player uses four mutually unbiased qutrit bases, the other twelve four-outcome measurements on Hesse rays. The game has quantum win probability one and uniform classical win probability $47/48$. For this state and these four bases, twelve Bob inputs are optimal even against unrestricted finite POVMs. [General lower bound](proof.md) · [Construction and fixed-basis optimality](four-bases.md)

For the Physics Commons objective, the minimum **product** is between 16 and 45. The official constructive checker verifies our four-by-twelve example at L1, score 48. We reproduce the known five-by-nine upper bound separately as a control, L2, score 45. The new lower bound and the fixed-basis optimum require proof review. [New game](submission) · [Official verdict](checker-result.json) · [Known construction](control) · [Control verdict](checker-control.json)

## Reproduction

Use Python 3.10 or newer. No third-party package is needed for the certificate or the games.

~~~sh
python hesse.py
python verify_mub_minimum.py
python check_local_weight.py
python cabello.py
~~~

The Hesse and Cabello commands regenerate the submitted game and comparison game in their own directories, verify classical win counts, and use exact integer arithmetic in the real and imaginary coordinates. Run the registered PC-1816 checker independently on each directory. The fixed-basis verifier generates every relevant support pattern and checks all rational separating functionals, including those for continuously variable measurement directions. The local-weight script checks all 972 three-state exclusions and all entries of the local subbehavior in a rational example. [Research log](log.md) · [Redacted trajectory](trajectory.jsonl)
