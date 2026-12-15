# M(14,6) >= 16,441,920

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 173 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,13$. Its size is

\[
173\cdot 95{,}040 = 16,441,920.
\]

Benchmark: 10,929,600 (115 cosets), Bereg-Levy-Sudborough / live coset page. Gain over benchmark: 5,512,320 permutations (50.43%). All C(173,2)=14,878 pairs are verified at distance at least 6.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 173 pairs 14878 code size 16441920` with witness SHA-256 `aad0d25037711ae6dc2680f902bb09df70d07284613d7ca879766667cef4c67a`.

## Files

- `witness.txt` — 173 zero-based left-coset representatives (SHA-256 `aad0d25037711ae6dc2680f902bb09df70d07284613d7ca879766667cef4c67a`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
