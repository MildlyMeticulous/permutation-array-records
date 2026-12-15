# M(16,8) >= 27,181,440

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 286 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,15$. Its size is

\[
286\cdot 95{,}040 = 27,181,440.
\]

Benchmark: 16,061,760 (169 cosets), Bereg-Levy-Sudborough / live coset page. Gain over benchmark: 9,313,920 permutations (57.99%). All C(286,2)=35,511 pairs are verified at distance at least 8.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 286 pairs 35511 code size 27181440` with witness SHA-256 `16421a1552bd024ddddbc55b42bcb3e3a356fb73beab1d9933c33e5933f44da4`.

## Files

- `witness.txt` — 286 zero-based left-coset representatives (SHA-256 `16421a1552bd024ddddbc55b42bcb3e3a356fb73beab1d9933c33e5933f44da4`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
