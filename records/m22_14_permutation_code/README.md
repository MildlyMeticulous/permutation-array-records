# M(22,14) >= 10,644,480

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_mathieu.md` (PASS; summary in workspace REPORT.md).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 24 left cosets $r_iG$ of M22 acting naturally on 22 points (order 443,520; minimum nonidentity moved points 16). Its size is
\[
24\cdot 443,520 = 10,644,480.
\]

Benchmark: 1,039,126 (47,233 C22 cosets; BLS live page / Table 2). Gain: 9,605,354 permutations (924.37%).

## Verification

`verify.py` (Python standard library only; invokes g++) compiles the bundled `verify_group.cpp`, which independently rebuilds M22 from standard ATLAS generators, verifies the group order 443520, and checks every pair of left cosets over all group elements. Generator provenance is documented in `../../candidates/mathieu_round3/REPORT.md` (ATLAS standard generators M22G1-p22B0 / M23G1-p23B0). Expected final line: `PASS reps 24 pairs 276 code size 10644480`.

## Files

- `witness.txt` — 24 zero-based coset representatives (SHA-256 `6f58c6ff2472181296a80b13a784c3ec9baf97647812d33aeddf738423ef66c4`).
- `verify.py`, `verify_group.cpp` — exact verifier.
- `metadata.json` — parameters, benchmark, checksum.
