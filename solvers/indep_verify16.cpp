// Independent adversarial verifier for left-coset permutation codes based on M12.
// Written from scratch for audit_round2_groupB.  Does NOT use canonicalization or a
// precomputed bad set: for every pair of representatives (r,s) it computes exactly
//   min_{g in G} d_H(r, s*g)
// over all 95,040 group elements using bit-sliced agreement counters (4 bit planes,
// one bit per group element, 95,040 = 1485*64 bits exactly).
//
// Also independently:
//  - rebuilds G from the three 12-point generators by BFS into a hash table,
//  - checks |G|, permutation property, tail fixing, internal minimum distance,
//  - checks witness format strictly, SHA-256 is done externally,
//  - checks all representative pairs lie in distinct left cosets (s^{-1}r not in G),
//  - cross-checks bit-sliced distances against naive double-loop brute force on samples.
//
// Usage: indep_verify.exe <n> <d> <expected_cosets> <witness_path> [threads]

#include <bits/stdc++.h>
using namespace std;

static const int MAXN = 16;
using Perm = array<uint8_t, MAXN>;

static inline uint64_t encode_perm(const Perm& p, int n) {
    uint64_t x = 0;
    for (int i = 0; i < n; i++) x |= (uint64_t)p[i] << (4 * i);
    return x;
}

struct U64Hash {
    static uint64_t splitmix64(uint64_t x) {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    size_t operator()(uint64_t x) const {
        static const uint64_t seed = chrono::steady_clock::now().time_since_epoch().count();
        return (size_t)splitmix64(x + seed);
    }
};

static void die(const string& msg) {
    cerr << "FATAL: " << msg << "\n";
    exit(2);
}

// Direct exhaustive min distance over all g in G for a single pair.
static int direct_min_distance(const Perm& r, const Perm& s, const vector<Perm>& G, int n) {
    uint8_t sinv[MAXN];
    for (int i = 0; i < n; i++) sinv[s[i]] = (uint8_t)i;
    int maxagree = 0;
    for (const Perm& g : G) {
        int agree = 0;
        for (int i = 0; i < n; i++) {
            if (r[i] == s[g[i]]) agree++;
        }
        if (agree > maxagree) maxagree = agree;
    }
    return n - maxagree;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "usage: indep_verify.exe <n> <d> <expected_cosets> <witness_path> [threads]\n";
        return 2;
    }
    int n = atoi(argv[1]);
    int dreq = atoi(argv[2]);
    int expected = atoi(argv[3]);
    string wpath = argv[4];
    int threads = argc > 5 ? atoi(argv[5]) : (int)thread::hardware_concurrency();
    if (threads < 1) threads = 1;
    if (n < 12 || n > MAXN) die("bad n");

    // ---------- 1. Build G = <g1,g2,g3> acting on 0..11, fixing 12..n-1 ----------
    const uint8_t gen12[3][12] = {
        {1,2,3,4,5,6,7,8,9,10,0,11},
        {9,4,6,7,1,8,2,3,5,0,11,10},
        {0,9,3,2,8,6,5,7,4,1,10,11}
    };
    Perm gens[3];
    for (int t = 0; t < 3; t++) {
        for (int i = 0; i < MAXN; i++) gens[t][i] = (uint8_t)i;
        for (int i = 0; i < 12; i++) gens[t][i] = gen12[t][i];
    }
    Perm idp;
    for (int i = 0; i < MAXN; i++) idp[i] = (uint8_t)i;

    vector<Perm> G;
    G.reserve(96000);
    unordered_map<uint64_t, int, U64Hash> gidx;
    gidx.reserve(200000);
    gidx.max_load_factor(0.7f);
    G.push_back(idp);
    gidx.emplace(encode_perm(idp, n), 0);
    for (size_t h = 0; h < G.size(); h++) {
        Perm cur = G[h];
        for (int t = 0; t < 3; t++) {
            Perm nx;
            for (int i = 0; i < MAXN; i++) nx[i] = (uint8_t)i;
            for (int i = 0; i < n; i++) nx[i] = cur[gens[t][i]]; // (cur o gen_t)(i)
            uint64_t key = encode_perm(nx, n);
            if (gidx.find(key) == gidx.end()) {
                int idx = (int)G.size();
                gidx.emplace(key, idx);
                G.push_back(nx);
            }
        }
    }
    long long GS = (long long)G.size();
    cout << "group order |G| = " << GS << " (expected 95040)\n";

    // Structural checks on G: permutations, tail fixed, closure under all 3 gens, min moved points
    long long nonperm = 0, tailbad = 0, closurebad = 0;
    int minmoved = 100;
    long long movedhist[17] = {0};
    for (size_t j = 0; j < G.size(); j++) {
        const Perm& g = G[j];
        uint32_t seen = 0;
        for (int i = 0; i < n; i++) {
            if (g[i] >= n) { nonperm++; break; }
            seen |= 1u << g[i];
        }
        if (seen != ((1u << n) - 1)) nonperm++;
        for (int i = 12; i < n; i++) if (g[i] != i) tailbad++;
        int mv = 0;
        for (int i = 0; i < n; i++) if (g[i] != i) mv++;
        movedhist[mv]++;
        if (j != 0) { if (mv < minmoved) minmoved = mv; }
        for (int t = 0; t < 3; t++) {
            Perm nx;
            for (int i = 0; i < MAXN; i++) nx[i] = (uint8_t)i;
            for (int i = 0; i < n; i++) nx[i] = g[gens[t][i]];
            if (gidx.find(encode_perm(nx, n)) == gidx.end()) closurebad++;
        }
    }
    cout << "G structural: nonperm=" << nonperm << " tailfix_violations=" << tailbad
         << " closure_violations=" << closurebad
         << " internal_min_moved(nonid)=" << minmoved << "\n";
    cout << "G moved-point histogram (all elements, k:count):";
    for (int k = 0; k <= n; k++) if (movedhist[k]) cout << " " << k << ":" << movedhist[k];
    cout << "\n";
    if (GS != 95040) die("group order mismatch");

    // ---------- 2. Read and strictly validate witness ----------
    ifstream in(wpath, ios::binary);
    if (!in) die("cannot open witness " + wpath);
    vector<Perm> reps;
    string line;
    int lineno = 0, badlines = 0;
    while (getline(in, line)) {
        lineno++;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.find_first_not_of(" \t") == string::npos) {
            cerr << "WARN blank line at " << lineno << "\n";
            continue;
        }
        stringstream ss(line);
        vector<int> vals;
        long long v;
        bool extra = false;
        while (ss >> v) vals.push_back((int)v);
        string rest;
        if (ss.fail() && !ss.eof()) extra = true;
        if (extra) badlines++;
        if ((int)vals.size() != n) {
            cerr << "BAD token count line " << lineno << ": " << vals.size() << "\n";
            badlines++;
            continue;
        }
        Perm p;
        for (int i = 0; i < MAXN; i++) p[i] = (uint8_t)i;
        uint32_t mask = 0;
        bool ok = true;
        for (int i = 0; i < n; i++) {
            int x = vals[i];
            if (x < 0 || x >= n || (mask >> x) & 1u) { ok = false; break; }
            mask |= 1u << x;
            p[i] = (uint8_t)x;
        }
        if (!ok || mask != ((1u << n) - 1)) {
            cerr << "BAD permutation line " << lineno << "\n";
            badlines++;
            continue;
        }
        reps.push_back(p);
    }
    int k = (int)reps.size();
    cout << "witness lines(nonblank) = " << k << " total_lines=" << lineno
         << " bad_lines=" << badlines << " (expected cosets " << expected << ")\n";
    if (badlines != 0) die("malformed witness lines");
    if (k != expected) die("coset count mismatch");

    // ---------- 3. Pairwise distinct left cosets: s^{-1} r not in G ----------
    long long total_pairs = 1LL * k * (k - 1) / 2;
    long long duplicate_cosets = 0, self_g = 0;
    vector<Perm> invs(k);
    for (int j = 0; j < k; j++) {
        for (int i = 0; i < n; i++) invs[j][reps[j][i]] = (uint8_t)i;
        if (gidx.find(encode_perm(reps[j], n)) != gidx.end()) self_g++;
    }
    for (int i = 0; i < k; i++) {
        for (int j = i + 1; j < k; j++) {
            Perm z;
            for (int t = 0; t < MAXN; t++) z[t] = (uint8_t)t;
            for (int t = 0; t < n; t++) z[t] = invs[j][reps[i][t]]; // s^{-1} o r
            if (gidx.find(encode_perm(z, n)) != gidx.end()) duplicate_cosets++;
        }
    }
    cout << "distinct-left-coset check: pairs=" << total_pairs
         << " duplicate_cosets=" << duplicate_cosets
         << " reps_in_G(" << "trivial coset" << ")=" << self_g << "\n";

    // ---------- 4. Build bit-sliced group masks M[pos][val] ----------
    int W = (int)((GS + 63) / 64); // 1485
    cout << "bitset words W=" << W << " lanes=" << (W * 64) << "\n";
    vector<uint64_t> masks((size_t)n * n * W, 0);
    for (long long j = 0; j < GS; j++) {
        uint64_t bit = 1ULL << (j & 63);
        size_t w = (size_t)(j >> 6);
        const Perm& g = G[(size_t)j];
        for (int i = 0; i < n; i++) {
            masks[((size_t)i * n + g[i]) * W + w] |= bit;
        }
    }
    // Sanity: orbit sizes. i<12 must be transitive on v<12, |G|/12 = 7920 each;
    // tail positions must be fixed with full mask of 95040 bits.
    long long mask_anom = 0;
    for (int i = 0; i < n; i++) {
        for (int v = 0; v < n; v++) {
            const uint64_t* mp = &masks[((size_t)i * n + v) * W];
            long long pc = 0;
            for (int w = 0; w < W; w++) pc += __builtin_popcountll(mp[w]);
            long long want = (i < 12) ? ((v < 12) ? GS / 12 : 0) : ((v == i) ? GS : 0);
            if (pc != want) {
                mask_anom++;
                if (mask_anom <= 10)
                    cerr << "mask anomaly i=" << i << " v=" << v << " pop=" << pc << " want=" << want << "\n";
            }
        }
    }
    cout << "mask table anomalies=" << mask_anom << " (expected 0; 12-transitive cells each "
         << GS / 12 << ")\n";

    // ---------- 5. Exact bit-sliced min distance over all pairs, parallel ----------
    long long hist[17] = {0};
    atomic<int> next_i(0);
    atomic<long long> fails(0);
    atomic<int> fail_i(-1), fail_j(-1), fail_dist(-1);
    vector<thread> workers;
    auto t0 = chrono::steady_clock::now();

    for (int tid = 0; tid < threads; tid++) {
        workers.emplace_back([&]() {
            vector<uint64_t> A(W), B(W), C(W), D(W);
            uint64_t* __restrict pa = A.data();
            uint64_t* __restrict pb = B.data();
            uint64_t* __restrict pc = C.data();
            uint64_t* __restrict pd = D.data();
            long long lhist[17] = {0};
            long long lfails = 0;
            while (true) {
                int i = next_i.fetch_add(1);
                if (i >= k - 1) break;
                const Perm& r = reps[i];
                for (int j = i + 1; j < k; j++) {
                    const Perm& s = reps[j];
                    const Perm& sinv = invs[j];
                    fill(A.begin(), A.end(), 0ULL);
                    fill(B.begin(), B.end(), 0ULL);
                    fill(C.begin(), C.end(), 0ULL);
                    fill(D.begin(), D.end(), 0ULL);
                    for (int pos = 0; pos < n; pos++) {
                        int val = sinv[r[pos]];
                        const uint64_t* __restrict m =
                            &masks[((size_t)pos * n + val) * W];
                        for (int w = 0; w < W; w++) {
                            uint64_t mm = m[w];
                            uint64_t c0 = pa[w] & mm; pa[w] ^= mm;
                            uint64_t c1 = pb[w] & c0; pb[w] ^= c0;
                            uint64_t c2 = pc[w] & c1; pc[w] ^= c1;
                            pd[w] ^= c2;
                        }
                    }
                    // Exact maximum agreement count over all 95040 lanes: greedy MSB selection.
                    int maxcnt = 0;
                    for (int w = 0; w < W; w++) {
                        uint64_t a = pa[w], b = pb[w], c = pc[w], dd = pd[w];
                        uint64_t mant = ~0ULL;
                        int val = 0;
                        uint64_t cand = mant & dd;
                        if (cand) { mant = cand; val = 8; } else { mant &= ~dd; }
                        cand = mant & c;
                        if (cand) { mant = cand; val |= 4; } else { mant &= ~c; }
                        cand = mant & b;
                        if (cand) { mant = cand; val |= 2; } else { mant &= ~b; }
                        cand = mant & a;
                        if (cand) { mant = cand; val |= 1; }
                        if (val > maxcnt) maxcnt = val;
                    }
                    int dist = n - maxcnt;
                    lhist[dist]++;
                    if (dist < dreq) {
                        lfails++;
                        if (lfails == 1) {
                            int expected_ij = -1;
                            if (fail_i.compare_exchange_strong(expected_ij, i)) {
                                fail_j.store(j);
                                fail_dist.store(dist);
                            }
                        }
                    }
                }
            }
            if (lfails) fails.fetch_add(lfails);
            // merge histogram under a global mutex-free lock via atomic_flag? Use simple critical section.
            static mutex hist_mtx;
            {
                lock_guard<mutex> lk(hist_mtx);
                for (int t = 0; t < 17; t++) hist[t] += lhist[t];
            }
        });
    }
    for (auto& th : workers) th.join();
    double secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();

    long long sumhist = 0;
    for (int t = 0; t < 17; t++) sumhist += hist[t];
    cout << fixed << setprecision(2);
    cout << "bit-sliced pair scan: threads=" << threads << " time=" << secs << "s\n";
    cout << "pairs_checked=" << sumhist << " expected_pairs=" << total_pairs
         << " min_distance=";
    for (int t = 0; t < 17; t++) if (hist[t]) { cout << t; break; }
    cout << " max_distance=";
    for (int t = 15; t >= 0; t--) if (hist[t]) { cout << t; break; }
    cout << "\n";
    cout << "exact pair-distance histogram:";
    for (int t = 0; t < 17; t++) if (hist[t]) cout << " " << t << ":" << hist[t];
    cout << "\n";
    cout << "pairs_with_distance_below_" << dreq << "=" << fails.load() << "\n";
    if (fails.load() > 0) {
        cout << "first_failing_pair: (" << fail_i.load() << "," << fail_j.load()
             << ") distance=" << fail_dist.load() << "\n";
    }

    // ---------- 6. Cross-check bit-sliced distances against naive brute force on samples ----------
    // Deterministic sample: all pairs with i==0 up to 8, plus 12 pseudo-random distinct pairs.
    set<pair<int,int>> samples;
    for (int j = 1; j < k && j <= 8; j++) samples.insert({0, j});
    mt19937_64 rng(0x5eed1234ULL);
    int attempts = 0;
    while ((int)samples.size() < 20 && attempts < 10000) {
        attempts++;
        int i = (int)(rng() % (uint64_t)k);
        int j = (int)(rng() % (uint64_t)k);
        if (i == j) continue;
        if (i > j) swap(i, j);
        samples.insert({i, j});
    }
    int sample_mismatch = 0;
    for (auto [i, j] : samples) {
        // recompute bit-sliced distance for this pair
        const Perm& r = reps[i];
        const Perm& s = reps[j];
        const Perm& sinv = invs[j];
        vector<uint64_t> A(W, 0), B(W, 0), C(W, 0), D(W, 0);
        for (int pos = 0; pos < n; pos++) {
            int val = sinv[r[pos]];
            const uint64_t* m = &masks[((size_t)pos * n + val) * W];
            for (int w = 0; w < W; w++) {
                uint64_t mm = m[w];
                uint64_t c0 = A[w] & mm; A[w] ^= mm;
                uint64_t c1 = B[w] & c0; B[w] ^= c0;
                uint64_t c2 = C[w] & c1; C[w] ^= c1;
                D[w] ^= c2;
            }
        }
        int maxcnt = 0;
        for (int w = 0; w < W; w++) {
            uint64_t a = A[w], b = B[w], c = C[w], dd = D[w];
            uint64_t mant = ~0ULL; int val = 0;
            uint64_t cand = mant & dd;
            if (cand) { mant = cand; val = 8; } else { mant &= ~dd; }
            cand = mant & c;
            if (cand) { mant = cand; val |= 4; } else { mant &= ~c; }
            cand = mant & b;
            if (cand) { mant = cand; val |= 2; } else { mant &= ~b; }
            cand = mant & a;
            if (cand) { mant = cand; val |= 1; }
            if (val > maxcnt) maxcnt = val;
        }
        int bs_dist = n - maxcnt;
        int direct = direct_min_distance(r, s, G, n);
        if (bs_dist != direct) {
            sample_mismatch++;
            cout << "SAMPLE MISMATCH pair (" << i << "," << j << ") bit-sliced=" << bs_dist
                 << " direct=" << direct << "\n";
        }
    }
    cout << "brute-force cross-check: samples=" << samples.size()
         << " mismatches=" << sample_mismatch << "\n";

    // ---------- 7. Verdict ----------
    bool ok = (GS == 95040) && nonperm == 0 && tailbad == 0 && closurebad == 0 &&
              minmoved == 8 && badlines == 0 && k == expected && duplicate_cosets == 0 &&
              sumhist == total_pairs && fails.load() == 0 && mask_anom == 0 &&
              sample_mismatch == 0;
    cout << "code_size=" << (long long)k * 95040 << " (= " << k << " * 95040)\n";
    cout << (ok ? "PASS" : "FAIL") << " independent bit-sliced verification for n=" << n
         << " d=" << dreq << " cosets=" << k << "\n";
    return ok ? 0 : 1;
}
