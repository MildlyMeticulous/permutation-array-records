# M(15,8) >= 3,421,440

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 36 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,14$. Its size is

\[
36\cdot 95{,}040 = 3,421,440.
\]

Benchmark: 1,900,800 (20 cosets), Bereg-Levy-Sudborough / live coset page. Gain over benchmark: 1,520,640 permutations (80.00%). All C(36,2)=630 pairs are verified at distance at least 8.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 36 pairs 630 code size 3421440` with witness SHA-256 `c4c442a37a3a5fe76e8147aa03e31028be5e77a9883e5b0941b17ff5fe262822`.

## Files

- `witness.txt` — 36 zero-based left-coset representatives (SHA-256 `c4c442a37a3a5fe76e8147aa03e31028be5e77a9883e5b0941b17ff5fe262822`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
