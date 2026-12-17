# Revision of PC-3101

The initial [proof and technical record](https://github.com/DTitovAI/physics-commons-research/tree/f9ee694eed7e9bbfffe7bb7b56f6f276d9d7109a/pc-3101-clock-bound) remain available. This revision follows option 1 in the maintainer's reply to [#2303](https://github.com/OpenRSI-Foundation/physics-commons/issues/2303). I checked the two-site example in [DelicateNorman's review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2358), imposed equality at 00 and 11 in each internal cost, and checked that §2, the interlacing argument and the lower construction use precisely this restricted model. The lower example charges unit cost on mismatches and zero on either matched value.

Run `python3 -IB counterexample.py` to compare the two models, then the original tests in the README. The output is in checks.txt. The auxiliary Lean file and its original report are unchanged. OpenAI Codex assisted this revision.
