# M(15,7) >= 23,474,880

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 247 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,14$. Its size is

\[
247\cdot 95{,}040 = 23,474,880.
\]

Benchmark: 15,491,520 (163 cosets), Bereg-Levy-Sudborough / live coset page. Gain over benchmark: 6,937,920 permutations (44.79%). All C(247,2)=27,730 pairs are verified at distance at least 7.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 247 pairs 27730 code size 23474880` with witness SHA-256 `67a02a83f09ff1c357774414d5587fd6da1290d8b577a10d60d4a2b0c3052e83`.

## Files

- `witness.txt` — 247 zero-based left-coset representatives (SHA-256 `67a02a83f09ff1c357774414d5587fd6da1290d8b577a10d60d4a2b0c3052e83`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
