# M(17,8) >= 154,154,880

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_groupA.md` / `audit_round3_groupB.md` / `audit_round3_groupC.md` (PASS; master summary in `../../REPORT.md`).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 1622 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,16$. Its size is

\[
1622\cdot 95{,}040 = 154,154,880.
\]

Benchmark: 75,176,640 (791 cosets), Bereg-Levy-Sudborough / live coset page. Gain over benchmark: 78,978,240 permutations (105.06%). All C(1622,2)=1,314,631 pairs are verified at distance at least 8.

## Verification

`verify.py` is standalone Python 3.10+ standard library only. For exact canonical bad-set records it builds $B_{d-1}=\{\operatorname{canon}(hG):h\in H_{d-1}\}$ and checks every pair difference; for large-radius records it uses exact bit-sliced enumeration over all 95,040 group elements with Python big-int bitsets; for $n=17,d=7$ it compiles the bundled exact canonical C++ checker via g++ (external compiler needed only for this record). Exact equivalence of the coset-distance reduction and bad-set criterion is documented in `../../REPORT.md`.

Run `python verify.py` (optional worker count argument where supported). Expected final line: `PASS reps 1622 pairs 1314631 code size 154154880` with witness SHA-256 `0517e61335507ce0ba5451ddff71d46ade5eee2fc8964d88844a1717f9c60e1a`.

## Files

- `witness.txt` — 1622 zero-based left-coset representatives (SHA-256 `0517e61335507ce0ba5451ddff71d46ade5eee2fc8964d88844a1717f9c60e1a`).
- `verify.py` (and `verify_group.cpp` for the n=17,d=7 wrapper) — exact verifier(s).
- `metadata.json` — parameters, benchmark, checksum.
