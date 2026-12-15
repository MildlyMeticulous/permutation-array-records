# M(17,7) >= 851,748,480

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 8962 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,16$. Its size is

\[
8962\cdot 95{,}040 = 851,748,480.
\]

Benchmark: 99,497,746 (derived Gilber-Varshamov reference; no public coset entry found). Gain over benchmark: 752,250,734 permutations (756.05%). All C(8962,2)=40,154,241 pairs are verified at distance at least 7.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 8962 pairs 40154241 code size 851748480` with witness SHA-256 `2012209849799ff5d4bdfc9072215016a56c9154d335950ef32d1cca330f0c65`.

## Files

- `witness.txt` — 8962 zero-based left-coset representatives (SHA-256 `2012209849799ff5d4bdfc9072215016a56c9154d335950ef32d1cca330f0c65`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
