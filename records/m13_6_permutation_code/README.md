# M(13,6) >= 2,280,960

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: `../../audit_round2_groupA.md` (PASS).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 24 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,12$. Its size is

\[
24\cdot 95{,}040 = 2,280,960.
\]

Benchmark: 1,900,800 (20 cosets), Bereg-Levy-Sudborough Table 1 / live coset page. Gain over benchmark: 380,160 permutations (20.00%). Exact pair-distance histogram: {6: 268, 7: 8}.

## Verification logic

For left cosets $rG,sG$,
\[
\min_{g,h\in G} d_H(rg,sh)=\min_{k\in G} d_H(s^{-1}r,k).
\]
Let $H_R=\{\sigma\in S_n:\sigma\text{ moves at most }R=d-1\text{ points}\}$. Since $H_R$ is conjugacy-invariant, $d_H(z,G)\le R$ iff $z\in GH_R$ iff the left coset $zG$ equals $hG$ for some $h\in H_R$. `verify.py` canonically indexes left cosets using sharp 5-transitivity of $M_{12}$ on $\{0,\dots,11\}$, builds the finite forbidden set $B_R=\{\operatorname{canon}(hG):h\in H_R\}$, and checks for every pair $r_i,r_j$ that $\operatorname{canon}(s^{-1}rG)\notin B_R$. This is an exact proof that every pair of cosets has distance at least 6.

## Reproduce

From this directory, with Python 3.10+ and only the standard library:

```sh
python verify.py
# optionally: python verify.py <workers>
```

Expected: witness SHA-256 `6cdb714852580a816c133e06473505c8d2c121fe3d34c5dbabc502ddcfd28ccb` and `PASS reps 24 pairs 276 code size 2280960`.

## Files

- `witness.txt` — 24 coset representatives, zero-based one-line permutations (SHA-256 `6cdb714852580a816c133e06473505c8d2c121fe3d34c5dbabc502ddcfd28ccb`).
- `verify.py` — standalone exact verifier (standard library; multiprocessing optional).
- `metadata.json` — recorded parameters, benchmark, checksum.
