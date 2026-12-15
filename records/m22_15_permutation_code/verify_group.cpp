// M22 left-coset search / exact verifier (natural action, 22 points, zero-based)
// Generators from ATLAS (standard generators a, b on 22 points):
//   a = (1,13)(2,8)(3,16)(4,12)(6,22)(7,17)(9,10)(11,14)
//   b = (1,22,3,21)(2,18,4,13)(5,12)(6,11,7,15)(8,14,20,10)(17,19)
// Source: https://brauer.maths.qmul.ac.uk/Atlas/spor/M22/gap/M22G1-p22B0.g1/.g2
// and permrep page M22G1-p22B0 (states S(3,6,22), 3-transitive).
#include <bits/stdc++.h>
using namespace std;
static const int N = 22;
using Perm = array<uint8_t,N>;

static inline Perm mul(const Perm& p, const Perm& q) { // (p o q)(i)=p[q[i]]
    Perm r; for (int i=0;i<N;i++) r[i]=p[q[i]]; return r;
}
static inline Perm invp(const Perm& p) {
    Perm r; for (int i=0;i<N;i++) r[p[i]]=i; return r;
}
static inline int moved(const Perm& p) {
    int c=0; for (int i=0;i<N;i++) c += (p[i]!=i); return c;
}
static Perm parse_cycle(const vector<vector<int>>& cyc) { // 0-based cycles
    Perm p; for (int i=0;i<N;i++) p[i]=i;
    for (auto &c : cyc) for (size_t j=0;j<c.size();j++) p[c[j]] = c[(j+1)%c.size()];
    return p;
}
static Perm genA() { return parse_cycle({{0,12},{1,7},{2,15},{3,11},{5,21},{6,16},{8,9},{10,13}}); }
static Perm genB() { return parse_cycle({{0,21,2,20},{1,17,3,12},{4,11},{5,10,6,14},{7,13,19,9},{16,18}}); }

struct Key { uint64_t lo, hi; bool operator==(const Key& o) const {return lo==o.lo && hi==o.hi;} };
struct KeyHash { size_t operator()(const Key& k) const { return k.lo ^ (k.hi*0x9e3779b97f4a7c15ULL); } };
static Key pack(const Perm& p) {
    // 5 bits per entry, first 12 entries -> 60 bits in lo, remaining 10 -> 50 bits in hi
    uint64_t lo=0, hi=0;
    for (int i=0;i<12;i++) lo |= (uint64_t)p[i] << (5*i);
    for (int i=12;i<N;i++) hi |= (uint64_t)p[i] << (5*(i-12));
    return {lo,hi};
}

struct Group {
    vector<Perm> elems;
    unordered_set<Key,KeyHash> keys;
    bool contains(const Perm& p) const { return keys.count(pack(p))!=0; }
};

static Group buildGroup(const Perm& a, const Perm& b, int expectedOrder) {
    Group G;
    Perm id; for (int i=0;i<N;i++) id[i]=i;
    G.keys.reserve(expectedOrder*2);
    G.elems.reserve(expectedOrder);
    G.elems.push_back(id); G.keys.insert(pack(id));
    size_t head=0;
    while (head < G.elems.size()) {
        Perm cur = G.elems[head++];
        Perm na = mul(cur,a), nb = mul(cur,b);
        if (G.keys.insert(pack(na)).second) G.elems.push_back(na);
        if (G.keys.insert(pack(nb)).second) G.elems.push_back(nb);
    }
    return G;
}

// Exact coset-pair minimum distance:
// for left cosets rG, sG: min_{g,h in G} d(rg,sh) = min_{k in G} moved(k^{-1} s^{-1} r)
// (right-multiply both words by g^{-1}, then k=h g^{-1}).
// We return min_{u in G} moved(u o t) with t = s^{-1} r.
static int minCosetDist(const Group& G, const Perm& r, const Perm& s, int earlyBelow) {
    Perm t = mul(invp(s), r);
    int best = N+1;
    for (const Perm& u : G.elems) {
        int c=0;
        // moved(u o t) = #{i: u[t[i]] != i}
        for (int i=0;i<N;i++) c += (u[t[i]] != i);
        if (c < best) { best = c; if (best < earlyBelow) return best; }
    }
    return best;
}

// Bit-sliced exact threshold tester over all group elements.
// For left cosets rG,sG and t=s^{-1}r: incompatible at d iff
// exists u in G with moved(u o t) <= d-1, i.e. u agrees with q=t^{-1}
// on at least N-d+1 points (since #matches = N - moved(u o t)).
struct BitChecker {
    int M, W;
    vector<array<vector<uint64_t>,5>> planes; // planes[y][bit][word]
    BitChecker(const Group& G) {
        M = (int)G.elems.size(); W = (M+63)/64;
        planes.resize(N);
        for (int y=0;y<N;y++) for (int b=0;b<5;b++) planes[y][b].assign(W,0);
        for (int k=0;k<M;k++) {
            int w=k>>6, bitpos=k&63;
            for (int y=0;y<N;y++) {
                int v=G.elems[k][y];
                for (int b=0;b<5;b++) if ((v>>b)&1) planes[y][b][w] |= 1ULL<<bitpos;
            }
        }
    }
    // returns true iff min distance of cosets rG,sG is >= d (assuming d in [2,22])
    bool compatible(const Perm& r, const Perm& s, int d) const {
        Perm t = mul(invp(s), r);
        Perm q = invp(t); // q[y]=t^{-1}[y]
        vector<uint64_t> c0(W), c1(W), c2(W), c3(W), c4(W), tmp(W);
        // threshold T = N-d+1 matches
        fill(c0.begin(), c0.end(), 0);
        fill(c1.begin(), c1.end(), 0);
        fill(c2.begin(), c2.end(), 0);
        fill(c3.begin(), c3.end(), 0);
        fill(c4.begin(), c4.end(), 0);
        // bitsets are zero beyond M; equality masks must also be zero there.
        vector<uint64_t> lastmask(W, ~0ULL);
        if (M%64) lastmask[W-1] = (1ULL<<(M%64))-1;
        for (int y=0;y<N;y++) {
            int v=q[y];
            const auto &P = planes[y];
            auto sel = [&](int b)->const vector<uint64_t>& { return P[b]; };
            // E = AND over 5 bits of (plane if bit=1 else ~plane), masked last word
            for (int w=0;w<W;w++) {
                uint64_t e = ~0ULL;
                for (int b=0;b<5;b++) {
                    uint64_t pv = sel(b)[w];
                    if (((v>>b)&1)==0) pv = ~pv;
                    e &= pv;
                }
                e &= lastmask[w];
                // add e to 5-bit counter
                uint64_t carry = e;
                uint64_t nc;
                nc = c0[w] & carry; c0[w] ^= carry; carry = nc;
                nc = c1[w] & carry; c1[w] ^= carry; carry = nc;
                nc = c2[w] & carry; c2[w] ^= carry; carry = nc;
                nc = c3[w] & carry; c3[w] ^= carry; carry = nc;
                c4[w] ^= carry;
            }
        }
        // test count >= T using bitwise comparator
        for (int w=0;w<W;w++) {
            uint64_t a0=c0[w],a1=c1[w],a2=c2[w],a3=c3[w],a4=c4[w];
            // generic compare a >= T (T <= 22 fits 5 bits)
            int T = N-d+1;
            int bits[5]={ (T>>0)&1,(T>>1)&1,(T>>2)&1,(T>>3)&1,(T>>4)&1 };
            uint64_t av[5]={a0,a1,a2,a3,a4};
            uint64_t gt=0, eq=~0ULL;
            for (int b=4;b>=0;b--) {
                if (bits[b]==0) { gt |= eq & av[b]; eq &= ~av[b]; }
                else { eq &= av[b]; }
            }
            uint64_t ge = gt | eq;
            if (ge) return false; // found u with >=T matches -> moved <= d-1
        }
        return true;
    }
};

static void printPerm(const Perm& p) {
    for (int i=0;i<N;i++) cout << (int)p[i] << (i+1<N?' ':'\n');
}

static Perm randomPerm(mt19937_64& rng) {
    Perm p; for (int i=0;i<N;i++) p[i]=i;
    for (int i=N-1;i>0;i--) { swap(p[i], p[rng()%(i+1)]); }
    return p;
}

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    string mode = argc>1 ? argv[1] : "meta";
    Perm a = genA(), b = genB();
    cerr << "genA moved=" << moved(a) << " genB moved=" << moved(b) << "\n";
    Group G = buildGroup(a,b,443520);
    cerr << "group order = " << G.elems.size() << "\n";
    if (mode == "meta") {
        cout << "group_order " << G.elems.size() << "\n";
        int mind=100; map<int,int> hist;
        for (auto &g : G.elems) { int m=moved(g); if (m>0) mind=min(mind,m); }
        cout << "min_nonidentity_moved " << mind << "\n";
        // orders of a,b,ab
        auto order=[&](Perm p){ Perm q=p; int o=1; while(moved(q)>0){q=mul(q,p);o++;} return o; };
        cout << "order_a " << order(a) << " order_b " << order(b) << " order_ab " << order(mul(a,b)) << "\n";
        // verify 3-transitive? report number of elements fixing 3 given points? optional
        return 0;
    }
    if (mode == "pairtest") {
        // empirical compatibility rate for random coset pairs
        int d = argc>2 ? atoi(argv[2]) : 15;
        long long T = argc>3 ? atoll(argv[3]) : 1000;
        mt19937_64 rng(12345);
        long long ok=0;
        map<int,long long> hist;
        auto t0=chrono::steady_clock::now();
        for (long long it=0; it<T; ++it) {
            Perm r = randomPerm(rng), s = randomPerm(rng);
            int md = minCosetDist(G,r,s,1); // exact full scan (no early exit below d; threshold 1 ~ none)
            hist[md]++; if (md>=d) ok++;
        }
        auto t1=chrono::steady_clock::now();
        double sec=chrono::duration<double>(t1-t0).count();
        cout << "d " << d << " trials " << T << " compatible " << ok << " rate " << (double)ok/T << " sec " << sec << "\n";
        cout << "hist"; for (auto &kv: hist) cout << " " << kv.first << ":" << kv.second; cout << "\n";
        return 0;
    }
    if (mode == "bitbench") {
        int d = argc>2 ? atoi(argv[2]) : 15;
        int T = argc>3 ? atoi(argv[3]) : 200;
        BitChecker BC(G);
        mt19937_64 rng(999);
        int agree=0, ok=0;
        auto t0=chrono::steady_clock::now();
        for (int it=0; it<T; ++it) {
            Perm r = randomPerm(rng), s = randomPerm(rng);
            bool b1 = BC.compatible(r,s,d);
            int md = minCosetDist(G,r,s,1);
            bool b2 = (md>=d);
            if (b1!=b2) { cerr << "MISMATCH b1="<<b1<<" md="<<md<<"\n"; return 2; }
            agree += (b1==b2); ok += b1;
        }
        auto t1=chrono::steady_clock::now();
        double sec=chrono::duration<double>(t1-t0).count();
        // time only bit checks
        auto t2=chrono::steady_clock::now();
        int kk=0;
        for (int it=0; it<T; ++it) { Perm r = randomPerm(rng), s = randomPerm(rng); kk += BC.compatible(r,s,d); }
        auto t3=chrono::steady_clock::now();
        double bsec=chrono::duration<double>(t3-t2).count();
        cout << "d " << d << " trials " << T << " agree " << agree << "/" << T << " compatible " << ok
             << " bit_sec " << bsec << " per_bit_ms " << 1000.0*bsec/T << " total_sec " << sec << "\n";
        return 0;
    }
    if (mode == "searchbit") {
        int d = argc>2 ? atoi(argv[2]) : 14;
        long long maxCandidates = argc>3 ? atoll(argv[3]) : 100000;
        int targetK = argc>4 ? atoi(argv[4]) : 100;
        uint64_t seed = argc>5 ? strtoull(argv[5],nullptr,10) : 20261215ULL;
        string out = argc>6 ? argv[6] : "";
        BitChecker BC(G);
        mt19937_64 rng(seed);
        Perm id; for (int i=0;i<N;i++) id[i]=i;
        vector<Perm> chosen; chosen.push_back(id);
        if (out.size()) {
            ofstream f(out);
            for (auto &p: chosen) { for(int i=0;i<N;i++) f << (int)p[i] << (i+1<N?' ':'\n'); }
        }
        long long tested=0;
        auto t0=chrono::steady_clock::now();
        while ((int)chosen.size()<targetK && tested<maxCandidates) {
            Perm r = randomPerm(rng);
            tested++;
            bool ok=true;
            for (size_t j=0;j<chosen.size();j++) {
                if (!BC.compatible(r, chosen[j], d)) { ok=false; break; }
            }
            if (ok) {
                chosen.push_back(r);
                if (out.size()) {
                    ofstream f(out, ios::app);
                    for(int i=0;i<N;i++) f << (int)r[i] << (i+1<N?' ':'\n');
                }
                auto t1=chrono::steady_clock::now();
                cerr << "ACCEPT k=" << chosen.size() << " tested=" << tested
                     << " elapsed=" << chrono::duration<double>(t1-t0).count() << "s\n";
            }
            if (tested % 100000 == 0) {
                auto t1=chrono::steady_clock::now();
                cerr << "progress tested=" << tested << " k=" << chosen.size()
                     << " elapsed=" << chrono::duration<double>(t1-t0).count() << "s\n";
            }
        }
        auto t1=chrono::steady_clock::now();
        cerr << "DONE k=" << chosen.size() << " tested=" << tested
             << " elapsed=" << chrono::duration<double>(t1-t0).count() << "s\n";
        return 0;
    }
    if (mode == "search") {
        int d = argc>2 ? atoi(argv[2]) : 14;
        long long maxCandidates = argc>3 ? atoll(argv[3]) : 100000;
        int targetK = argc>4 ? atoi(argv[4]) : 100;
        uint64_t seed = argc>5 ? strtoull(argv[5],nullptr,10) : 20261215ULL;
        string out = argc>6 ? argv[6] : "";
        mt19937_64 rng(seed);
        Perm id; for (int i=0;i<N;i++) id[i]=i;
        vector<Perm> chosen; chosen.push_back(id);
        if (out.size()) { ofstream f(out); printPermStream: for (auto &p: chosen) { for(int i=0;i<N;i++) f << (int)p[i] << (i+1<N?' ':'\n'); } }
        long long tested=0, fullScanFail=0;
        auto t0=chrono::steady_clock::now();
        while ((int)chosen.size()<targetK && tested<maxCandidates) {
            Perm r = randomPerm(rng);
            tested++;
            bool ok=true;
            // randomize order? chosen order fixed; test newest/hardest? Use all.
            for (size_t j=0;j<chosen.size();j++) {
                // quick early exit below d
                int md = minCosetDist(G, r, chosen[j], d);
                if (md < d) { ok=false; break; }
            }
            if (ok) {
                chosen.push_back(r);
                auto t1=chrono::steady_clock::now();
                cerr << "ACCEPT k=" << chosen.size() << " tested=" << tested
                     << " elapsed=" << chrono::duration<double>(t1-t0).count() << "s\n";
                if (out.size()) {
                    ofstream f(out, ios::app);
                    for(int i=0;i<N;i++) f << (int)r[i] << (i+1<N?' ':'\n');
                }
            }
            if (tested % 10000 == 0) {
                auto t1=chrono::steady_clock::now();
                cerr << "progress tested=" << tested << " k=" << chosen.size()
                     << " elapsed=" << chrono::duration<double>(t1-t0).count() << "s\n";
            }
        }
        cerr << "DONE k=" << chosen.size() << " tested=" << tested << "\n";
        return 0;
    }
    if (mode == "verifybit") {
        int d = argc>2 ? atoi(argv[2]) : 15;
        string path = argv[3];
        ifstream f(path); vector<Perm> reps; string line;
        while (getline(f,line)) {
            if (line.empty()) continue;
            stringstream ss(line); vector<int> v; int x; while (ss>>x) v.push_back(x);
            if (v.empty()) continue;
            if ((int)v.size()!=N) { cerr << "bad row size\n"; return 2; }
            Perm p; vector<int> seen(N,0);
            for (int i=0;i<N;i++) { if (v[i]<0||v[i]>=N||seen[v[i]]) { cerr<<"not permutation\n"; return 2;} seen[v[i]]=1; p[i]=v[i]; }
            reps.push_back(p);
        }
        BitChecker BC(G);
        long long pairs=0, bad=0;
        for (size_t i=0;i<reps.size();i++) for (size_t j=i+1;j<reps.size();j++) {
            bool b1=BC.compatible(reps[i],reps[j],d);
            bool b2=BC.compatible(reps[j],reps[i],d);
            pairs++;
            if (!b1 || !b2) { bad++; if (bad<=10) cerr << "BIT VIOLATION " << i << "," << j << " " << b1 << " " << b2 << "\n"; }
        }
        cout << "bit-sliced verifier over all " << G.elems.size() << " group elements, both orientations\n";
        cout << "input_reps " << reps.size() << " target_d " << d << " pairs_checked " << pairs << "\n";
        cout << "violating_pairs " << bad << " " << (bad==0?"PASS":"FAIL") << "\n";
        return bad?1:0;
    }
    if (mode == "verify") {
        int d = argc>2 ? atoi(argv[2]) : 15;
        string path = argv[3];
        ifstream f(path);
        vector<Perm> reps; string line;
        while (getline(f,line)) {
            if (line.empty()) continue;
            stringstream ss(line); vector<int> v; int x;
            while (ss>>x) v.push_back(x);
            if (v.empty()) continue;
            if ((int)v.size()!=N) { cerr << "bad row size " << v.size() << "\n"; return 2; }
            Perm p; vector<int> seen(N,0);
            for (int i=0;i<N;i++) { if (v[i]<0||v[i]>=N||seen[v[i]]) { cerr<<"not a permutation\n"; return 2;} seen[v[i]]=1; p[i]=v[i]; }
            reps.push_back(p);
        }
        cout << "verifier: M22 natural action on 22 points (zero-based)\n";
        cout << "generators a,b from ATLAS M22G1-p22B0 (standard generators)\n";
        cout << "group_order " << G.elems.size() << " (expected 443520) " << (G.elems.size()==443520?"PASS":"FAIL") << "\n";
        int mind=100; for (auto &g:G.elems) { int m=moved(g); if(m>0) mind=min(mind,m); }
        cout << "min_nonidentity_moved_points " << mind << " " << (mind==16?"PASS":"FAIL") << "\n";
        cout << "input_reps " << reps.size() << " target_d " << d << "\n";
        // canonical-coset distinctness? pair distance 0 would catch equal; also check each pair exact
        int globalMin=100; int bad=0; map<int,long long> hist; long long pairs=0;
        auto t0=chrono::steady_clock::now();
        for (size_t i=0;i<reps.size();i++) for (size_t j=i+1;j<reps.size();j++) {
            // use threshold 1 to force full exact scan; also cross-check symmetric orientation on small k
            int md = minCosetDist(G, reps[i], reps[j], 1);
            int md2 = minCosetDist(G, reps[j], reps[i], 1);
            if (md!=md2) { cerr << "orientation mismatch " << i << " " << j << " " << md << " " << md2 << "\n"; return 2; }
            hist[md]++; pairs++; globalMin=min(globalMin,md);
            if (md<d) { bad++; if (bad<=10) cerr << "VIOLATION pair " << i << "," << j << " dist=" << md << "\n"; }
        }
        auto t1=chrono::steady_clock::now();
        cout << "pairs_checked " << pairs << "\n";
        cout << "min_pair_distance " << globalMin << " " << (globalMin>=d?"PASS":"FAIL") << "\n";
        cout << "violating_pairs " << bad << "\n";
        cout << "pair_distance_histogram";
        for (auto &kv: hist) cout << " " << kv.first << ":" << kv.second;
        cout << "\n";
        cout << "code_size " << reps.size()*443520ULL << " (k=" << reps.size() << ")\n";
        cout << "verify_seconds " << chrono::duration<double>(t1-t0).count() << "\n";
        return bad?1:0;
    }
    cerr << "unknown mode\n"; return 2;
}
