# Replay of local checks

29 December 2026 UTC. Each command starts in the parent directory of its linked input. For Lean use a Lean 4.35.0 Mathlib project and supply the absolute path to the file instead of its basename. Python 3.12.14 was used with NumPy 2.2.6. The supplements also use SciPy 1.18.1, SymPy 1.14.0 and python-flint 0.9.0.

All listed runs exited with code zero and empty standard error. Record checksums below are SHA-256 of the individual inputs. The manifest covers helper modules. Finite matrix experiments serve as diagnostics. The analytic implications require the written arguments.

- [check_pair.py](check_pair.py) · 19:26:56 UTC · [Output](check_pair.out)  
  `python3 -B check_pair.py`  
  `cc3a9c500538fbbf3340b25ba23672c1a55e8334d74282acf57e2d85f9ff9146`
- [face/Estimates.lean](face/Estimates.lean) · 19:26:58 UTC · No output  
  `lake env lean Estimates.lean`  
  `c90fd4594dd0dd432cccb66869e5944701c32c884eb90eb194beb555e0397bf0`
- [face/check.py](face/check.py) · 19:28:49 UTC · [Output](face/check.out)  
  `python3 -B check.py`  
  `c1f9f59597cedec771fa321185dfb6d07420e151cdaa22d19764c7ef3e149762`
- [identity.py](identity.py) · 19:26:56 UTC · [Output](identity.out)  
  `python3 -B identity.py`  
  `c63ad081e31c80c3f5831249cae4548fa1241292bda8a7b7f288a09b3e63cbd1`
- [joint/check.py](joint/check.py) · 19:27:09 UTC · [Output](joint/check.out)  
  `python3 -B check.py`  
  `913c21270262054a8a006ea5327df4eb7e8dc7348a70695ee2fb233a59414be1`
- [joint/replay.py](joint/replay.py) · 19:27:09 UTC · [Output](joint/replay.out)  
  `python3 -B replay.py`  
  `f3477ef20365331d758daa06855da31ba51dc352421d379a3c11214a5f913fab`
- [levels/test/direct.py](levels/test/direct.py) · 19:27:05 UTC · [Output](levels/test/direct.out)  
  `python3 -B direct.py`  
  `791d0644851e268e34fafe6773171d4177bb9598a92347b48dbf3a03deb5986d`
- [levels/test/examples.py](levels/test/examples.py) · 19:27:05 UTC · [Output](levels/test/examples.out)  
  `python3 -B examples.py`  
  `0d19c5051ad03be5a6308185c1bf652da517700c8e6cf163dbec9a3e01ba0d8a`
- [levels/test/verify.py](levels/test/verify.py) · 19:27:05 UTC · [Output](levels/test/verify.out)  
  `python3 -B verify.py`  
  `aeae1e358ff5f8a7cee1e5931aa2727311ba35a6e958ca606bdbd9320490e14f`
- [path/rigid.py](path/rigid.py) · 19:26:56 UTC · [Output](path/rigid.out)  
  `python3 -B rigid.py`  
  `79246f510e929c04c6bd65696791487fdb65dac52a98358379923105aa980604`
- [phases/Prices.lean](phases/Prices.lean) · 19:27:05 UTC · [Output](phases/Prices.out)  
  `lake env lean Prices.lean`  
  `b1e113e816b837b2fa1fc04b6aaa106f892c7e40a1a1debc41425163d25d64df`
- [phases/certify.py](phases/certify.py) · 19:27:03 UTC · [Output](phases/certify.out)  
  `python3 -B certify.py`  
  `6910cf529032026b4463412d7772f2b1168b56de12097252554e8220bda33a34`
- [phases/exact.py](phases/exact.py) · 19:27:03 UTC · [Output](phases/exact.out)  
  `python3 -B exact.py`  
  `61a5f1d447474927e3621cdf4df86e17e5999f5b2d556527f521580edcc6d665`
- [phases/examples.py](phases/examples.py) · 19:27:05 UTC · [Output](phases/examples.out)  
  `python3 -B examples.py`  
  `a996a4b440a13f5d654bc72e29122884ba20edc8246289983112ab5c392a9c30`
- [phases/independent.py](phases/independent.py) · 19:27:04 UTC · [Output](phases/independent.out)  
  `python3 -B independent.py`  
  `cba25f8967e803d6bb7a777b45044ea1bbdc92174ace60be649174474adc471a`
- [phases/matrices.py](phases/matrices.py) · 19:28:11 UTC · [Output](phases/matrices.out)  
  `python3 -B matrices.py`  
  `431484c3f3c4081a538947a28351acf3325b88ce6cf774bfe2dba86a5e75e533`
- [polynomial.py](polynomial.py) · 19:26:56 UTC · [Output](polynomial.out)  
  `python3 -B polynomial.py`  
  `b34c58e723700965f420500d6404cc9f4fe5a52b13d0b2f7a41d4145aef7f722`
- [rotation.py](rotation.py) · 19:26:56 UTC · [Output](rotation.out)  
  `python3 -B rotation.py`  
  `efc9fe3e01c5217185cdec37362cf9c6c41898097552d1f58af4f6b512925c1d`
- [row_test.py](row_test.py) · 19:28:12 UTC · [Output](row_test.out)  
  `python3 -B row_test.py`  
  `ac2db9f8977596655e9df4f3c99ada10f0f036c585b014123c130df89d07756b`
- [sign/Estimates.lean](sign/Estimates.lean) · 19:26:59 UTC · No output  
  `lake env lean Estimates.lean`  
  `dba21d033886e91b63c04218fe30021a7986117104ea8c7917d79f40ef807e3b`
- [sign/check.py](sign/check.py) · 19:28:11 UTC · [Output](sign/check.out)  
  `python3 -B check.py`  
  `f98bcb064cbb49300b5c8869ec818b6f4fc7ddfd255569a87610b5119d55b901`
- [sign/frame.py](sign/frame.py) · 19:27:03 UTC · [Output](sign/frame.out)  
  `python3 -B frame.py`  
  `edaaf35e1d50891970ff57474189aa8c11efd7339ae277047d2dffa019188fb0`
- [submission/Solution.lean](submission/Solution.lean) · 19:28:07 UTC · No output  
  `lake env lean Solution.lean`  
  `9dc93a8ec78f1285164ba28b06b830c0c5462be0a8c2fc4a4db4a537c6500eb0`
- [uniform.py](uniform.py) · 19:26:56 UTC · [Output](uniform.out)  
  `python3 -B uniform.py`  
  `91ab96e0e2b723e7d0c4c829f98ad14da3abf3939bcc58449dc4d79c94dfdd18`
