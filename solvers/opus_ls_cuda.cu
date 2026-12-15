// CUDA-accelerated M12 left-coset ILS solver for Tesla T4 (sm_75, 15 GB VRAM).
// Supports n in {13, 14, 15, 16}, d in {4..8}.
// Usage: ./opus_ls_cuda <n> <d> <seconds> <out_path> [seed_file]
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <array>
#include <set>
#include <algorithm>
#include <numeric>
#include <random>
#include <chrono>
#include <fstream>
#include <string>
#include <unordered_set>

using namespace std;
typedef uint8_t u8;
typedef uint32_t u32;
typedef uint64_t u64;

static const int GS = 95040, MAXN = 16;
static const int H_F[8] = {1, 1, 2, 6, 24, 120, 720, 5040};
__constant__ int D_F[8] = {1, 1, 2, 6, 24, 120, 720, 5040};

struct P { u8 a[MAXN]; };

#define CUDA_CHECK(x) do { \
    cudaError_t err = (x); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(err), __FILE__, __LINE__); \
        exit(1); \
    } \
} while (0)

// Host tables
int n, d, R, m;
vector<array<u8, 12>> G;
vector<int> map5;
int tailCodeSize;
vector<int> tailIdx;
vector<array<u8, 5>> first5;
vector<array<u8, MAXN>> rempos;
vector<array<u8, 4>> tailVals;
vector<array<u8, 12>> restVals;
u32 NC;
vector<u64> badbits;
vector<P> Breps;

// Device tables
u8 *d_G = nullptr;
int *d_map5 = nullptr;
int *d_tailIdx = nullptr;
u8 *d_first5 = nullptr;
u8 *d_rempos = nullptr;
u8 *d_Breps = nullptr;
u32 *d_conf = nullptr;
u32 *d_sx = nullptr;
u8 *d_inS = nullptr;
u32 *d_freeList = nullptr;
u32 *d_freeCount = nullptr;
u32 *d_tightV = nullptr;
u32 *d_tightS = nullptr;
u32 *d_tightCount = nullptr;
u8 *d_p = nullptr;

static const u32 MAX_FREE_OUT = 262144;
static const u32 MAX_TIGHT_OUT = 1048576;

void build_group() {
    int gens[3][12] = {
        {1,2,3,4,5,6,7,8,9,10,0,11},
        {9,4,6,7,1,8,2,3,5,0,11,10},
        {0,9,3,2,8,6,5,7,4,1,10,11}
    };
    set<array<u8, 12>> seen;
    array<u8, 12> id;
    for (int i = 0; i < 12; i++) id[i] = i;
    G.push_back(id);
    seen.insert(id);
    for (size_t h = 0; h < G.size(); h++) {
        for (auto &g : gens) {
            array<u8, 12> nx;
            for (int i = 0; i < 12; i++) nx[i] = G[h][g[i]];
            if (seen.insert(nx).second) G.push_back(nx);
        }
    }
    if ((int)G.size() != GS) { fprintf(stderr, "group size %zu\n", G.size()); exit(1); }
    map5.assign(248832, -1);
    for (int j = 0; j < GS; j++) {
        auto &g = G[j];
        int key = g[0] + 12*(g[1] + 12*(g[2] + 12*(g[3] + 12*g[4])));
        map5[key] = j;
    }
}

void build_tails() {
    tailCodeSize = 1;
    for (int i = 0; i < m; i++) tailCodeSize *= n;
    tailIdx.assign(tailCodeSize, -1);
    first5.resize(tailCodeSize);
    rempos.resize(tailCodeSize);
    int cnt = 0;
    for (int c = 0; c < tailCodeSize; c++) {
        int t = c, arr[4];
        for (int i = m - 1; i >= 0; i--) { arr[i] = t % n; t /= n; }
        bool used[MAXN] = {0}, ok = true;
        for (int i = 0; i < m; i++) { if (used[arr[i]]) ok = false; used[arr[i]] = 1; }
        if (!ok) continue;
        tailIdx[c] = cnt++;
        array<u8, 4> tv{};
        for (int i = 0; i < m; i++) tv[i] = arr[i];
        tailVals.push_back(tv);
        array<u8, 12> rv;
        int k = 0;
        for (int v = 0; v < n; v++) if (!used[v]) rv[k++] = v;
        restVals.push_back(rv);
        for (int i = 0; i < 5; i++) first5[c][i] = rv[i];
        for (int i = 0; i < 7; i++) rempos[c][rv[5 + i]] = i;
    }
    NC = (u32)cnt * 5040u;
}

static inline u32 canon_host(const u8 *y) {
    int tc = 0;
    for (int i = 12; i < n; i++) tc = tc * n + y[i];
    u8 pos[MAXN];
    for (int i = 0; i < 12; i++) pos[y[i]] = i;
    const u8 *f = first5[tc].data();
    int key = pos[f[0]] + 12*(pos[f[1]] + 12*(pos[f[2]] + 12*(pos[f[3]] + 12*pos[f[4]])));
    const u8 *g = G[map5[key]].data();
    const u8 *rp = rempos[tc].data();
    int v[7];
    for (int i = 0; i < 7; i++) v[i] = rp[y[g[5 + i]]];
    int rank = 0;
    for (int i = 0; i < 6; i++) {
        int c = 0;
        for (int j = i + 1; j < 7; j++) c += (v[j] < v[i]);
        rank += c * H_F[6 - i];
    }
    return (u32)tailIdx[tc] * 5040u + rank;
}

static inline void decode_host(u32 id, u8 *y) {
    int ti = id / 5040, r = id % 5040;
    auto &rv = restVals[ti];
    for (int i = 0; i < 5; i++) y[i] = rv[i];
    int av[7];
    for (int i = 0; i < 7; i++) av[i] = rv[5 + i];
    int mm = 7;
    for (int i = 0; i < 7; i++) {
        int f = H_F[6 - i], ix = r / f;
        r %= f;
        y[5 + i] = av[ix];
        for (int j = ix; j < mm - 1; j++) av[j] = av[j + 1];
        mm--;
    }
    for (int i = 0; i < m; i++) y[12 + i] = tailVals[ti][i];
}

static inline bool isbad_host(u32 id) { return (badbits[id >> 6] >> (id & 63)) & 1ULL; }

static inline bool adjacent_host(const u8 *u, const u8 *v) {
    u8 vi[MAXN], z[MAXN];
    for (int i = 0; i < n; i++) vi[v[i]] = i;
    for (int i = 0; i < n; i++) z[i] = vi[u[i]];
    return isbad_host(canon_host(z));
}

void build_bad() {
    badbits.assign((NC + 63) / 64, 0);
    vector<vector<int>> ders(R + 1);
    for (int k = 2; k <= R; k++) {
        vector<int> p(k);
        iota(p.begin(), p.end(), 0);
        do {
            bool ok = true;
            for (int i = 0; i < k; i++) if (p[i] == i) ok = false;
            if (ok) ders[k].insert(ders[k].end(), p.begin(), p.end());
        } while (next_permutation(p.begin(), p.end()));
    }
    u8 h[MAXN];
    for (int i = 0; i < n; i++) h[i] = i;
    u32 c = canon_host(h);
    badbits[c >> 6] |= 1ULL << (c & 63);
    long long Hs = 1;
    for (int k = 2; k <= R; k++) {
        vector<int> comb(k);
        iota(comb.begin(), comb.end(), 0);
        int nd = ders[k].size() / k;
        while (true) {
            for (int q = 0; q < nd; q++) {
                for (int i = 0; i < n; i++) h[i] = i;
                for (int t = 0; t < k; t++) h[comb[t]] = comb[ders[k][q * k + t]];
                c = canon_host(h);
                badbits[c >> 6] |= 1ULL << (c & 63);
                Hs++;
            }
            int p = k - 1;
            while (p >= 0 && comb[p] == n - k + p) p--;
            if (p < 0) break;
            comb[p]++;
            for (int j = p + 1; j < k; j++) comb[j] = comb[j - 1] + 1;
        }
    }
    u8 idp[MAXN];
    for (int i = 0; i < n; i++) idp[i] = i;
    u32 idc = canon_host(idp);
    for (u32 w = 0; w < badbits.size(); w++) {
        u64 x = badbits[w];
        while (x) {
            u32 id = w * 64 + __builtin_ctzll(x);
            x &= x - 1;
            if (id == idc) continue;
            P p;
            decode_host(id, p.a);
            Breps.push_back(p);
        }
    }
    fprintf(stderr, "n=%d d=%d cosets=%u |H_R|=%lld degree=%zu\n", n, d, NC, Hs, Breps.size());
}

__global__ void apply_kernel(
    const u8 * __restrict__ p,
    const u8 * __restrict__ Breps_dev,
    size_t NB,
    int n_val,
    const u8 * __restrict__ G_dev,
    const int * __restrict__ map5_dev,
    const int * __restrict__ tailIdx_dev,
    const u8 * __restrict__ first5_dev,
    const u8 * __restrict__ rempos_dev,
    u32 * __restrict__ conf_dev,
    u32 * __restrict__ sx_dev,
    u32 key,
    int dir
) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= NB) return;
    const u8 *b = Breps_dev + idx * MAXN;
    u8 y[MAXN];
    #pragma unroll
    for (int i = 0; i < MAXN; i++) {
        if (i < n_val) y[i] = p[b[i]];
    }
    int tc = 0;
    for (int i = 12; i < n_val; i++) tc = tc * n_val + y[i];
    u8 pos[MAXN];
    #pragma unroll
    for (int i = 0; i < 12; i++) pos[y[i]] = i;
    const u8 *f = first5_dev + tc * 5;
    int mkey = pos[f[0]] + 12*(pos[f[1]] + 12*(pos[f[2]] + 12*(pos[f[3]] + 12*pos[f[4]])));
    const u8 *g = G_dev + map5_dev[mkey] * 12;
    const u8 *rp = rempos_dev + tc * MAXN;
    int v[7];
    #pragma unroll
    for (int i = 0; i < 7; i++) v[i] = rp[y[g[5 + i]]];
    int rank = 0;
    #pragma unroll
    for (int i = 0; i < 6; i++) {
        int c = 0;
        for (int j = i + 1; j < 7; j++) c += (v[j] < v[i]);
        rank += c * D_F[6 - i];
    }
    u32 cid = (u32)tailIdx_dev[tc] * 5040u + (u32)rank;
    if (dir > 0) atomicAdd(&conf_dev[cid], 1u);
    else         atomicSub(&conf_dev[cid], 1u);
    atomicXor(&sx_dev[cid], key);
}

__global__ void scan_kernel(
    const u32 * __restrict__ conf_dev,
    const u32 * __restrict__ sx_dev,
    const u8  * __restrict__ inS_dev,
    u32 NC_val,
    u32 * __restrict__ freeList,
    u32 * __restrict__ freeCount,
    u32 * __restrict__ tightV,
    u32 * __restrict__ tightS,
    u32 * __restrict__ tightCount,
    u32 stride,
    u32 offset
) {
    u32 tid = blockIdx.x * blockDim.x + threadIdx.x;
    u32 total = gridDim.x * blockDim.x;
    for (u32 i = tid; i < NC_val; i += total) {
        u32 v = (u32)(((u64)i * stride + offset) % NC_val);
        if (inS_dev[v]) continue;
        u32 c = conf_dev[v];
        if (c == 0) {
            u32 p = atomicAdd(freeCount, 1u);
            if (p < MAX_FREE_OUT) freeList[p] = v;
        } else if (c == 1) {
            u32 p = atomicAdd(tightCount, 1u);
            if (p < MAX_TIGHT_OUT) {
                tightV[p] = v;
                tightS[p] = sx_dev[v];
            }
        }
    }
}

void upload_tables() {
    vector<u8> Gflat(GS * 12);
    for (int i = 0; i < GS; i++) memcpy(&Gflat[i * 12], G[i].data(), 12);
    vector<u8> f5flat(tailCodeSize * 5);
    for (int i = 0; i < tailCodeSize; i++) memcpy(&f5flat[i * 5], first5[i].data(), 5);
    vector<u8> rpflat(tailCodeSize * MAXN);
    for (int i = 0; i < tailCodeSize; i++) memcpy(&rpflat[i * MAXN], rempos[i].data(), MAXN);
    vector<u8> Bflat(Breps.size() * MAXN);
    for (size_t i = 0; i < Breps.size(); i++) memcpy(&Bflat[i * MAXN], Breps[i].a, MAXN);

    CUDA_CHECK(cudaMalloc(&d_G, Gflat.size()));
    CUDA_CHECK(cudaMemcpy(d_G, Gflat.data(), Gflat.size(), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMalloc(&d_map5, map5.size() * sizeof(int)));
    CUDA_CHECK(cudaMemcpy(d_map5, map5.data(), map5.size() * sizeof(int), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMalloc(&d_tailIdx, tailIdx.size() * sizeof(int)));
    CUDA_CHECK(cudaMemcpy(d_tailIdx, tailIdx.data(), tailIdx.size() * sizeof(int), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMalloc(&d_first5, f5flat.size()));
    CUDA_CHECK(cudaMemcpy(d_first5, f5flat.data(), f5flat.size(), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMalloc(&d_rempos, rpflat.size()));
    CUDA_CHECK(cudaMemcpy(d_rempos, rpflat.data(), rpflat.size(), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMalloc(&d_Breps, Bflat.size()));
    CUDA_CHECK(cudaMemcpy(d_Breps, Bflat.data(), Bflat.size(), cudaMemcpyHostToDevice));

    CUDA_CHECK(cudaMalloc(&d_conf, (size_t)NC * sizeof(u32)));
    CUDA_CHECK(cudaMalloc(&d_sx, (size_t)NC * sizeof(u32)));
    CUDA_CHECK(cudaMalloc(&d_inS, (size_t)NC));
    CUDA_CHECK(cudaMemset(d_conf, 0, (size_t)NC * sizeof(u32)));
    CUDA_CHECK(cudaMemset(d_sx, 0, (size_t)NC * sizeof(u32)));
    CUDA_CHECK(cudaMemset(d_inS, 0, (size_t)NC));

    CUDA_CHECK(cudaMalloc(&d_freeList, MAX_FREE_OUT * sizeof(u32)));
    CUDA_CHECK(cudaMalloc(&d_freeCount, sizeof(u32)));
    CUDA_CHECK(cudaMalloc(&d_tightV, MAX_TIGHT_OUT * sizeof(u32)));
    CUDA_CHECK(cudaMalloc(&d_tightS, MAX_TIGHT_OUT * sizeof(u32)));
    CUDA_CHECK(cudaMalloc(&d_tightCount, sizeof(u32)));
    CUDA_CHECK(cudaMalloc(&d_p, MAXN));
    fprintf(stderr, "GPU tables uploaded (~%.2f GB VRAM used)\n",
            (double)((size_t)NC * 9 + Bflat.size()) / 1e9);
}

struct GpuSearch {
    vector<u8> inS_host;
    vector<u32> slotId;
    vector<P> slotP;
    vector<int> freeSlots, active, posA;
    vector<u32> h_free, h_tV, h_tS;
    mt19937_64 rng;

    GpuSearch(u64 seed) : rng(seed) {
        inS_host.assign(NC, 0);
        h_free.resize(MAX_FREE_OUT);
        h_tV.resize(MAX_TIGHT_OUT);
        h_tS.resize(MAX_TIGHT_OUT);
    }
    int size() const { return (int)active.size(); }

    void gpu_apply(const u8 *p, u32 key, int dir) {
        CUDA_CHECK(cudaMemcpy(d_p, p, MAXN, cudaMemcpyHostToDevice));
        size_t NB = Breps.size();
        int blocks = (int)((NB + 255) / 256);
        apply_kernel<<<blocks, 256>>>(
            d_p, d_Breps, NB, n, d_G, d_map5, d_tailIdx, d_first5, d_rempos,
            d_conf, d_sx, key, dir
        );
    }

    void add(u32 id, const u8 *p) {
        int s;
        if (freeSlots.empty()) {
            s = (int)slotId.size();
            slotId.push_back(0);
            slotP.push_back(P());
            posA.push_back(-1);
        } else {
            s = freeSlots.back();
            freeSlots.pop_back();
        }
        slotId[s] = id;
        memcpy(slotP[s].a, p, MAXN);
        posA[s] = (int)active.size();
        active.push_back(s);
        inS_host[id] = 1;
        u8 one = 1;
        CUDA_CHECK(cudaMemcpy(d_inS + id, &one, 1, cudaMemcpyHostToDevice));
        gpu_apply(p, (u32)(s + 1), +1);
    }

    void removeSlot(int s) {
        u32 id = slotId[s];
        inS_host[id] = 0;
        u8 zero = 0;
        CUDA_CHECK(cudaMemcpy(d_inS + id, &zero, 1, cudaMemcpyHostToDevice));
        gpu_apply(slotP[s].a, (u32)(s + 1), -1);
        int ap = posA[s], last = active.back();
        active[ap] = last;
        posA[last] = ap;
        active.pop_back();
        posA[s] = -1;
        freeSlots.push_back(s);
    }

    bool conflictsWithActive(const u8 *p) const {
        for (int s : active) if (adjacent_host(p, slotP[s].a)) return true;
        return false;
    }

    int pass(double limitSec, chrono::steady_clock::time_point T0) {
        auto el = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - T0).count(); };
        int before = size();
        u32 zero = 0;
        CUDA_CHECK(cudaMemcpy(d_freeCount, &zero, sizeof(u32), cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(d_tightCount, &zero, sizeof(u32), cudaMemcpyHostToDevice));
        u32 stride;
        do { stride = (u32)(rng() % NC) | 1u; } while (std::gcd(stride, NC) != 1);
        u32 offset = (u32)(rng() % NC);
        scan_kernel<<<1024, 256>>>(
            d_conf, d_sx, d_inS, NC,
            d_freeList, d_freeCount, d_tightV, d_tightS, d_tightCount,
            stride, offset
        );
        u32 nFree = 0, nTight = 0;
        CUDA_CHECK(cudaMemcpy(&nFree, d_freeCount, sizeof(u32), cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(&nTight, d_tightCount, sizeof(u32), cudaMemcpyDeviceToHost));
        u32 takeFree = min(nFree, MAX_FREE_OUT);
        u32 takeTight = min(nTight, MAX_TIGHT_OUT);

        if (takeFree > 0) {
            CUDA_CHECK(cudaMemcpy(h_free.data(), d_freeList, takeFree * sizeof(u32), cudaMemcpyDeviceToHost));
            // Greedily add mutually non-conflicting free vertices
            vector<P> added;
            for (u32 i = 0; i < takeFree && el() < limitSec; i++) {
                u32 v = h_free[i];
                if (inS_host[v]) continue;
                P p;
                decode_host(v, p.a);
                bool ok = true;
                for (auto &q : added) {
                    if (adjacent_host(p.a, q.a)) { ok = false; break; }
                }
                if (ok) {
                    add(v, p.a);
                    added.push_back(p);
                }
            }
            CUDA_CHECK(cudaDeviceSynchronize());
            if (!added.empty()) return size() - before;
        }

        if (takeTight > 0 && el() < limitSec) {
            CUDA_CHECK(cudaMemcpy(h_tV.data(), d_tightV, takeTight * sizeof(u32), cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(h_tS.data(), d_tightS, takeTight * sizeof(u32), cudaMemcpyDeviceToHost));
            const int CAP = 64;
            vector<vector<u32>> tight(slotId.size());
            for (u32 i = 0; i < takeTight; i++) {
                int s = (int)h_tS[i] - 1;
                if (s >= 0 && s < (int)slotId.size() && posA[s] >= 0) {
                    if ((int)tight[s].size() < CAP) tight[s].push_back(h_tV[i]);
                }
            }
            vector<int> order;
            for (size_t s = 0; s < tight.size(); s++) if (tight[s].size() >= 2) order.push_back((int)s);
            shuffle(order.begin(), order.end(), rng);
            int swaps = 0;
            for (int s : order) {
                if (el() > limitSec) break;
                if (posA[s] < 0) continue;
                vector<P> cand;
                vector<u32> cid;
                for (u32 v : tight[s]) {
                    if (inS_host[v]) continue;
                    // Verify on host that v still only conflicts with slot s
                    P p;
                    decode_host(v, p.a);
                    int ccnt = 0;
                    for (int act : active) {
                        if (adjacent_host(p.a, slotP[act].a)) {
                            if (act != s) { ccnt = 2; break; }
                            ccnt++;
                        }
                    }
                    if (ccnt == 1) { cand.push_back(p); cid.push_back(v); }
                }
                if (cand.size() < 2) continue;
                int a = -1, b = -1;
                for (size_t i = 0; i < cand.size() && a < 0; i++)
                    for (size_t j = i + 1; j < cand.size(); j++)
                        if (!adjacent_host(cand[i].a, cand[j].a)) { a = (int)i; b = (int)j; break; }
                if (a < 0) continue;
                removeSlot(s);
                add(cid[a], cand[a].a);
                add(cid[b], cand[b].a);
                swaps++;
                if (swaps >= 128) break; // rescan GPU fresh
            }
            CUDA_CHECK(cudaDeviceSynchronize());
        }
        return size() - before;
    }

    void forceInsert(u32 v) {
        if (inS_host[v]) return;
        P p;
        decode_host(v, p.a);
        vector<int> rm;
        for (int s : active) if (adjacent_host(p.a, slotP[s].a)) rm.push_back(s);
        for (int s : rm) removeSlot(s);
        add(v, p.a);
    }

    vector<pair<u32, P>> snapshot() const {
        vector<pair<u32, P>> r;
        r.reserve(active.size());
        for (int s : active) r.push_back({slotId[s], slotP[s]});
        return r;
    }

    void restore(const vector<pair<u32, P>> &best) {
        unordered_set<u32> want;
        for (auto &e : best) want.insert(e.first);
        vector<int> rm;
        for (int s : active) if (!want.count(slotId[s])) rm.push_back(s);
        for (int s : rm) removeSlot(s);
        for (auto &e : best) if (!inS_host[e.first]) add(e.first, e.second.a);
        CUDA_CHECK(cudaDeviceSynchronize());
    }
};

void write_sol(const string &path, const vector<P> &sol) {
    ofstream o(path);
    for (auto &p : sol) {
        for (int i = 0; i < n; i++) o << (int)p.a[i] << (i + 1 == n ? '\n' : ' ');
    }
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <n> <d> <secs> <out_path> [seed_file]\n", argv[0]);
        return 1;
    }
    n = atoi(argv[1]);
    d = atoi(argv[2]);
    double limitSec = atof(argv[3]);
    string outPath = argv[4];
    R = d - 1;
    m = n - 12;

    build_group();
    build_tails();
    build_bad();
    upload_tables();

    auto T0 = chrono::steady_clock::now();
    auto el = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - T0).count(); };

    GpuSearch S(0x9E3779B97F4A7C15ULL ^ (u64)time(nullptr));
    if (argc >= 6 && strlen(argv[5]) > 0) {
        ifstream in(argv[5]);
        string line;
        int loaded = 0;
        while (getline(in, line)) {
            if (line.empty()) continue;
            P p{};
            int cnt = 0;
            char *ptr = (char*)line.c_str(), *endp;
            while (cnt < n) {
                long val = strtol(ptr, &endp, 10);
                if (ptr == endp) break;
                p.a[cnt++] = (u8)val;
                ptr = endp;
            }
            if (cnt == n) {
                u32 id = canon_host(p.a);
                if (!S.inS_host[id]) { S.add(id, p.a); loaded++; }
            }
        }
        CUDA_CHECK(cudaDeviceSynchronize());
        fprintf(stderr, "Loaded %d seed cosets in %.1fs\n", loaded, el());
    } else {
        u8 idp[MAXN];
        for (int i = 0; i < n; i++) idp[i] = i;
        S.add(canon_host(idp), idp);
        CUDA_CHECK(cudaDeviceSynchronize());
    }

    while (el() < limitSec) {
        if (S.pass(limitSec, T0) <= 0) break;
        fprintf(stdout, "[%.1fs] greedy/swap -> %d cosets (code %lld)\n", el(), S.size(), (long long)S.size() * GS);
        fflush(stdout);
    }

    auto best = S.snapshot();
    int bestk = S.size();
    {
        vector<P> sol;
        for (auto &e : best) sol.push_back(e.second);
        write_sol(outPath, sol);
    }
    fprintf(stdout, "[%.1fs] INITIAL BEST %d cosets (code %lld)\n", el(), bestk, (long long)bestk * GS);
    fflush(stdout);

    int sinceImp = 0, it = 0;
    int kickMax = max(2, bestk / 50);
    while (el() < limitSec) {
        int nk = 1 + (int)(S.rng() % max(1, min(kickMax, 1 + sinceImp / 10)));
        for (int i = 0; i < nk; i++) {
            u32 v = (u32)(S.rng() % NC);
            if (!S.inS_host[v]) S.forceInsert(v);
        }
        CUDA_CHECK(cudaDeviceSynchronize());
        while (el() < limitSec && S.pass(limitSec, T0) > 0) {}
        it++;
        int k = S.size();
        if (k > bestk) {
            bestk = k;
            best = S.snapshot();
            sinceImp = 0;
            vector<P> sol;
            for (auto &e : best) sol.push_back(e.second);
            write_sol(outPath, sol);
            fprintf(stdout, "[%.1fs] it=%d NEW BEST %d cosets (code %lld)\n", el(), it, bestk, (long long)bestk * GS);
            fflush(stdout);
        } else {
            sinceImp++;
            if (k < bestk - max(1, bestk / 200) || (k < bestk && S.rng() % 3 == 0)) S.restore(best);
            else if (k == bestk) best = S.snapshot();
            if (it % 10 == 0) {
                fprintf(stderr, "[%.1fs] it=%d cur=%d best=%d\n", el(), it, k, bestk);
            }
        }
    }
    fprintf(stdout, "DONE best=%d cosets (code %lld) saved to %s\n", bestk, (long long)bestk * GS, outPath.c_str());
    return 0;
}
