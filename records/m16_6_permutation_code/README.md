# M(16,6) >= 1,458,578,880

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 15347 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,15$. Its size is

\[
15347\cdot 95{,}040 = 1,458,578,880.
\]

Benchmark: 319,256,438 (Micheli-Neri 2020, non-coset). Gain over benchmark: 1,103,587,402 permutations (345.67%). All C(15347,2)=112,057,935 pairs are verified at distance at least 6.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 15347 pairs 112057935 code size 1458578880` with witness SHA-256 `e60ccfc4e365748f30a5df2d47564d3f62cf8c8ea56611dd8ac71f6f205e0222`.

## Files

- `witness.txt` — 15347 zero-based left-coset representatives (SHA-256 `e60ccfc4e365748f30a5df2d47564d3f62cf8c8ea56611dd8ac71f6f205e0222`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
