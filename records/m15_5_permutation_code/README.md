# M(15,5) >= 1,340,349,120

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 14103 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,14$. Its size is

\[
14103\cdot 95{,}040 = 1,340,349,120.
\]

Benchmark: 319,503,360 (Entropy 2025 M(16,5) shortened; Micheli-Neri 2020 gives 319,256,438). Gain over benchmark: 1,020,845,760 permutations (319.51%). All C(14103,2)=99,440,253 pairs are verified at distance at least 5.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 14103 pairs 99440253 code size 1340349120` with witness SHA-256 `5936c2236fd2f924d4cd6e86bb4ea70020b865325d436ba20f259a683ef54e0d`.

## Files

- `witness.txt` — 14103 zero-based left-coset representatives (SHA-256 `5936c2236fd2f924d4cd6e86bb4ea70020b865325d436ba20f259a683ef54e0d`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
