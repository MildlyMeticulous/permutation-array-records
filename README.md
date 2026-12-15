# New Verified Lower Bounds for Permutation Arrays $M(n, d)$

19 independently machine-verified lower bounds for permutation arrays (permutation codes) under the Hamming metric, across $n \in \{13, 14, 15, 16, 17, 22, 23\}$.

Every record is packaged as an explicit, zero-based coset-representative witness (`witness.txt`), a SHA-256 digest (`SHA256SUMS.txt` and `metadata.json`), and a standalone verifier (`verify.py`).

## Verified Scoreboard

### $M_{12}$ Left-Coset Records ($|G| = 95{,}040$)

Under standard composition $(s \circ g)(i) = s(g(i))$, $G \cong M_{12} < S_n$ acts sharply 5-transitively on $\{0, \dots, 11\}$ and fixes $\{12, \dots, n-1\}$ (internal minimum Hamming distance $8$). Each code is a disjoint union of $k$ left cosets $r_i G \in S_n / G$ of size $k \cdot 95{,}040$.

| Cell | New Verified Bound | Cosets $k$ | Published Benchmark | Gain vs Published |
|---|---:|---:|---:|---:|
| $M(13, 4)$ | **88,767,360** | 934 | 60,635,520 (638) | +46.39% |
| $M(13, 5)$ | **14,160,960** | 149 | 10,454,400 (110) | +35.45% |
| $M(13, 6)$ | **2,280,960** | 24 | 1,900,800 (20) | +20.00% |
| $M(14, 5)$ | **127,353,600** | 1,340 | 60,445,440 (636) | +110.69% (2.11x) |
| $M(14, 6)$ | **16,441,920** | 173 | 10,929,600 (115) | +50.43% |
| $M(14, 7)$ | **3,041,280** | 32 | 1,995,840 (21) | +52.38% |
| $M(14, 8)$ | **665,280** | 7 | 380,160 (4) | +75.00% |
| $M(15, 5)$ | **1,342,820,160** | 14,129 | 319,503,360 *(Entropy 2025 shortened)* | +320.28% (4.20x) |
| $M(15, 6)$ | **150,923,520** | 1,588 | 58,734,720 (618) | +156.96% (2.57x) |
| $M(15, 7)$ | **23,474,880** | 247 | 15,491,520 (163) | +51.53% |
| $M(15, 8)$ | **3,421,440** | 36 | 1,900,800 (20) | +80.00% |
| $M(16, 6)$ | **1,485,665,280** | 15,632 | 319,256,438 *(Micheli–Neri 2020)* | +365.35% (4.65x) |
| $M(16, 7)$ | **218,021,760** | 2,294 | 73,560,960 (774, live BLS page) | +196.38% (2.96x) |
| $M(16, 8)$ | **27,371,520** | 288 | 16,061,760 (169) | +70.41% |
| $M(17, 7)$ | **851,748,480** | 8,962 | 99,497,746 *(GV reference; no coset entry)* | 8.56x |
| $M(17, 8)$ | **154,154,880** | 1,622 | 75,176,640 (791) | +105.06% (2.05x) |

### Larger Mathieu Left-Coset Records ($M_{22}, M_{23}$)

Using the natural actions of $M_{22}$ (order $443{,}520$) and $M_{23}$ (order $10{,}200{,}960$), both of which have internal minimum non-identity Hamming distance $16$:

| Cell | Group | New Verified Bound | Cosets $k$ | Published Benchmark | Gain vs Published |
|---|---|---:|---:|---:|---:|
| $M(22, 14)$ | $M_{22}$ | **10,644,480** | 24 | 1,039,126 (47,233 $C_{22}$ cosets) | **10.24x** |
| $M(22, 15)$ | $M_{22}$ | **1,330,560** | 3 | 1,039,126 | **1.28x** |
| $M(23, 14)$ | $M_{23}$ | **61,205,760** | 6 | 10,200,960 (single $M_{23}$ coset) | **6.00x** |

## Verify Locally

Each record is self-contained under `records/<cell>_permutation_code/`:

```bash
cd records/m13_5_permutation_code
python verify.py
```

Or run the master verification runner across the repo (checks all SHA-256 digests and runs verifiers):

```bash
# Quick check: SHA-256 digests + fast verifiers
python verify_all.py --quick

# Full check: all 19 records (large n=15/16/17 cells take a few minutes)
python verify_all.py --all
```

Every `witness.txt` hash is listed in [SHA256SUMS.txt](SHA256SUMS.txt).

## Proof & Verification Method

For any subgroup $G \le S_n$ with internal minimum Hamming distance $\ge d$, distinct left cosets $r_i G, r_j G \in S_n / G$ are disjoint, and by bi-invariance of Hamming distance on $S_n$:

$$\min_{g, h \in G} d_H(r_i g, r_j h) = \min_{k \in G} d_H(r_j^{-1} r_i, k).$$

Two independent exact verification schemes are used:
1. **Non-canonical bit-sliced full-group enumeration** (`solvers/indep_verify16.cpp`, plus Python bit-sliced verifiers): enumerates all $|G|$ group elements in parallel using 64-bit word lanes and checks zero pair-element combinations with distance $< d$.
2. **Canonical left-coset bad-set check**: using the sharp 5-transitivity of $M_{12}$ on $\{0, \dots, 11\}$, every left coset $zG \in S_n / G$ maps injectively to a single integer ID; $d_H(z, G) \le d - 1$ iff $zG \in \{hG : h \in H_{d-1}\}$, reducing each pair check to an $O(1)$ hash lookup.

## Solvers & Methodology

These witnesses were discovered via an autonomous multi-agent computational search combining:
- **Conflict-tracked iterated local search (C++):** `solvers/opus_ls.cpp` maintains exact conflict counts and single-conflict XOR keys on the canonical left-coset space, performing greedy fills, $1 \to 2$ swaps, and random kicks.
- **CUDA GPU acceleration (Tesla T4):** `solvers/opus_ls_cuda.cu` and `solvers/colab_gpu_pusher.ipynb` keep the entire 220M-coset state for $n = 16$ in GPU VRAM (~1.9 GB) for parallel neighbourhood updates (`atomicAdd`/`atomicXor`) and ~4 ms full-space scans. This produced the `15,632`-coset $M(16, 6)$ (1.49B), `2,294`-coset $M(16, 7)$ (218.0M), `288`-coset $M(16, 8)$ (27.4M), `14,129`-coset $M(15, 5)$ (1.34B), and `247`-coset $M(15, 7)$ (23.5M) records on a single Tesla T4.
- **Independent adversarial auditing:** Every claimed record was audited by independent verifiers and checked against published 2018–2026 literature before inclusion.

## Benchmark References

- S. Bereg, A. Levy, I. H. Sudborough, *Constructing Permutation Arrays from Groups*, Designs, Codes and Cryptography 86 (2018), 1095–1111 ([arXiv:1511.04494v3](https://arxiv.org/abs/1511.04494)), and the live UT Dallas coset data page (`personal.utdallas.edu/~sxb027100/cosets/`).
- G. Micheli, A. Neri, *New Lower Bounds for Permutation Codes using Linear Block Codes*, IEEE Trans. Inf. Theory 66 (2020), 4019–4025 ([arXiv:1901.08858](https://arxiv.org/abs/1901.08858)).
- S. Bereg et al., *Efficient Algorithms for Permutation Arrays from Permutation Polynomials*, Entropy 27(10):1031 (2025), DOI: `10.3390/e27101031` (shortening $M(16, 5) \ge 5{,}112{,}053{,}760$ by 16 gives $M(15, 5) \ge 319{,}503{,}360$).

## Licence

MIT Licence — see [LICENSE](LICENSE).
