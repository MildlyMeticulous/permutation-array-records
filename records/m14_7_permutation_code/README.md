# M(14,7) >= 3,041,280

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 32 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,13$. Its size is

\[
32\cdot 95{,}040 = 3,041,280.
\]

Benchmark: 1,995,840 (21 cosets), Bereg-Levy-Sudborough / live coset page. Gain over benchmark: 1,045,440 permutations (52.38%). All C(32,2)=496 pairs are verified at distance at least 7.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 32 pairs 496 code size 3041280` with witness SHA-256 `a676a15d6eda21c5cc95b25658376f86f039187ea65b3e9e72c91919b136c779`.

## Files

- `witness.txt` — 32 zero-based left-coset representatives (SHA-256 `a676a15d6eda21c5cc95b25658376f86f039187ea65b3e9e72c91919b136c779`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
