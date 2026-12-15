# M(14,8) >= 665,280

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 7 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,13$. Its size is

\[
7\cdot 95{,}040 = 665,280.
\]

Benchmark: 380,160 (4 cosets), Bereg-Levy-Sudborough / live coset page. Gain over benchmark: 285,120 permutations (75.00%). All C(7,2)=21 pairs are verified at distance at least 8.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 7 pairs 21 code size 665280` with witness SHA-256 `0ec642c5578f4933c094a64333c474ced89b6e800fd97c303b6178438e68ee11`.

## Files

- `witness.txt` — 7 zero-based left-coset representatives (SHA-256 `0ec642c5578f4933c094a64333c474ced89b6e800fd97c303b6178438e68ee11`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
