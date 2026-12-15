# M(13,4) >= 88,767,360

**Label:** `VERIFIED (machine-checked)` + `RIGOROUS (audited)`; independent adversarial audit: `../../audit_round2_groupA.md` (PASS).

Under standard composition $(s\circ g)(i)=s(g(i))$, the code is a union of 934 left cosets $r_iG$ of the copy $G\cong M_{12}$ of order 95,040 acting on symbols $0,\dots,11$ and fixing $12,\dots,12$. Its size is

\[
934\cdot 95{,}040 = 88,767,360.
\]

Benchmark: 60,635,520 (638 cosets), Bereg-Levy-Sudborough Table 1 / live coset page. Gain over benchmark: 28,131,840 permutations (46.39%). Exact pair-distance histogram: {4: 26163, 5: 168785, 6: 229936, 7: 10827}.

## Verification logic

For left cosets $rG,sG$,
\[
\min_{g,h\in G} d_H(rg,sh)=\min_{k\in G} d_H(s^{-1}r,k).
\]
Let $H_R=\{\sigma\in S_n:\sigma\text{ moves at most }R=d-1\text{ points}\}$. Since $H_R$ is conjugacy-invariant, $d_H(z,G)\le R$ iff $z\in GH_R$ iff the left coset $zG$ equals $hG$ for some $h\in H_R$. `verify.py` canonically indexes left cosets using sharp 5-transitivity of $M_{12}$ on $\{0,\dots,11\}$, builds the finite forbidden set $B_R=\{\operatorname{canon}(hG):h\in H_R\}$, and checks for every pair $r_i,r_j$ that $\operatorname{canon}(s^{-1}rG)\notin B_R$. This is an exact proof that every pair of cosets has distance at least 4.

## Reproduce

From this directory, with Python 3.10+ and only the standard library:

```sh
python verify.py
# optionally: python verify.py <workers>
```

Expected: witness SHA-256 `ca30a5cf667514049575123d6f4c0d1d2314bfc0fca835f4f2f4aece6d85dd35` and `PASS reps 934 pairs 435711 code size 88767360`.

## Files

- `witness.txt` — 934 coset representatives, zero-based one-line permutations (SHA-256 `ca30a5cf667514049575123d6f4c0d1d2314bfc0fca835f4f2f4aece6d85dd35`).
- `verify.py` — standalone exact verifier (standard library; multiprocessing optional).
- `metadata.json` — recorded parameters, benchmark, checksum.
