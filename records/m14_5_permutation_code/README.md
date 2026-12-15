# M(14,5) >= 127,353,600

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 1340 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,13$. Its size is

\[
1340\cdot 95{,}040 = 127,353,600.
\]

Benchmark: 60,445,440 (636 cosets), Bereg-Levy-Sudborough / live coset page. Gain over benchmark: 66,908,160 permutations (110.69%). All C(1340,2)=897,130 pairs are verified at distance at least 5.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 1340 pairs 897130 code size 127353600` with witness SHA-256 `4042eabb7ffb0f8cc4db36f9662cd5d7f4a7f5d1e1fa715cae4eeacdaeefcb32`.

## Files

- `witness.txt` — 1340 zero-based left-coset representatives (SHA-256 `4042eabb7ffb0f8cc4db36f9662cd5d7f4a7f5d1e1fa715cae4eeacdaeefcb32`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
