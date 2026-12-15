# M(22,15) >= 1,330,560

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: see `../../audit_round3_mathieu.md` (PASS; summary in workspace REPORT.md).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 3 left cosets $r_iG$ of M22 acting naturally on 22 points (order 443,520; minimum nonidentity moved points 16). Its size is
\[
3\cdot 443,520 = 1,330,560.
\]

Benchmark: 1,039,126 (47,233 C22 cosets; BLS live page / Table 2). Gain: 291,434 permutations (28.05%).

## Verification

`verify.py` (Python standard library only; invokes g++) compiles the bundled `verify_group.cpp`, which independently rebuilds M22 from standard ATLAS generators, verifies the group order 443520, and checks every pair of left cosets over all group elements. Generator provenance is documented in `../../candidates/mathieu_round3/REPORT.md` (ATLAS standard generators M22G1-p22B0 / M23G1-p23B0). Expected final line: `PASS reps 3 pairs 3 code size 1330560`.

## Files

- `witness.txt` — 3 zero-based coset representatives (SHA-256 `55c2f846160fd52fdae7481b65519194beeedda7dc2f4bbf56707f2bb9918619`).
- `verify.py`, `verify_group.cpp` — exact verifier.
- `metadata.json` — parameters, benchmark, checksum.
