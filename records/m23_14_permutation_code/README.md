# M(23,14) >= 61,205,760

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_mathieu.md` (PASS; summary in workspace REPORT.md).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 6 left cosets $r_iG$ of M23 acting naturally on 23 points (order 10,200,960; minimum nonidentity moved points 16). Its size is
\[
6\cdot 10,200,960 = 61,205,760.
\]

Benchmark: 10,200,960 (one M23 coset; BLS live page / Table 2). Gain: 51,004,800 permutations (500.00%).

## Verification

`verify.py` (Python standard library only; invokes g++) compiles the bundled `verify_group.cpp`, which independently rebuilds M23 from standard ATLAS generators, verifies the group order 10200960, and checks every pair of left cosets over all group elements. Generator provenance is documented in `../../candidates/mathieu_round3/REPORT.md` (ATLAS standard generators M22G1-p22B0 / M23G1-p23B0). Expected final line: `PASS reps 6 pairs 15 code size 61205760`.

## Files

- `witness.txt` — 6 zero-based coset representatives (SHA-256 `a9b24893d7a1badf157e34fc83fc7a8dea5f907af6faf057ed0e93086fe3b6ce`).
- `verify.py`, `verify_group.cpp` — exact verifier.
- `metadata.json` — parameters, benchmark, checksum.
