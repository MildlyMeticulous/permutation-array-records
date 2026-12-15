# M(15,6) >= 150,923,520

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 1588 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,14$. Its size is

\[
1588\cdot 95{,}040 = 150,923,520.
\]

Benchmark: 58,734,720 (618 cosets), Bereg-Levy-Sudborough / live coset page. Gain over benchmark: 92,188,800 permutations (156.96%). All C(1588,2)=1,260,078 pairs are verified at distance at least 6.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 1588 pairs 1260078 code size 150923520` with witness SHA-256 `ac8199d53f0483abde9f319a000eefb88f37be005ce613fe5917afb5353e9868`.

## Files

- `witness.txt` — 1588 zero-based left-coset representatives (SHA-256 `ac8199d53f0483abde9f319a000eefb88f37be005ce613fe5917afb5353e9868`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
