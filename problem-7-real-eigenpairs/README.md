# Problem 7 · Optional numerical example

Denis Titov · Independent researcher · Prepared with OpenAI Codex

[Fixed example](example.py) · [Original package](https://github.com/DTitovAI/physics-commons-research/tree/d4ecca9a2e76ad3cd6104551f2d7d0d2b84e4864/problem-7-octonion-families) · [Submission #1517](https://github.com/OpenRSI-Foundation/physics-commons/issues/1517)

Thanks to [DelicateNorman in review #1531](https://github.com/OpenRSI-Foundation/physics-commons/issues/1531) for identifying and repairing the dtype assumption. The eigensolver may use complex storage for exactly real values. We test the imaginary parts of both arrays before converting them to real arrays. Any nonzero imaginary part stops the example.

Copy `example.py` and [test_example.py](test_example.py) into a fresh copy of the original folder above, replacing the old example. With Python 3.12 and NumPy run `python3 -B example.py` and `python3 -B test_example.py`. The regression test exercises both exact-zero and nonzero imaginary parts. The four proof checks, the rational submission and the written claims are unchanged. The optional numerical reconstruction has no bearing on the official checker score.
