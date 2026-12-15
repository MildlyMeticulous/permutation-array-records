# M(16,7) >= 218,021,760

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 2294 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,15$. Its size is

\[
2294\cdot 95{,}040 = 218,021,760.
\]

Benchmark: 73,560,960 (774 cosets), BLS live coset page (paper v3 stale at 744). Gain over benchmark: 142,940,160 permutations (194.32%). All C(2294,2)=2,593,503 pairs are verified at distance at least 7.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 2294 pairs 2593503 code size 218021760` with witness SHA-256 `464990aa54112dea1d93e60267f287192b278c72ae05ae124baaf765c082746c`.

## Files

- `witness.txt` — 2294 zero-based left-coset representatives (SHA-256 `464990aa54112dea1d93e60267f287192b278c72ae05ae124baaf765c082746c`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
