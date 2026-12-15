// M23 left-coset search / exact verifier (natural action, 23 points, zero-based)
// Generators from ATLAS standard generators on 23 points:
//   a = (1,2)(3,4)(7,8)(9,10)(13,14)(15,16)(19,20)(21,22)
//   b = (1,16,11,3)(2,9,21,12)(4,5,8,23)(6,22,14,18)(13,20)(15,17)
// Source: https://brauer.maths.qmul.ac.uk/Atlas/spor/M23/gap/M23G1-p23B0.g1/.g2
#include <bits/stdc++.h>
using namespace std;
static const int N = 23;
using Perm = array<uint8_t,N>;
static inline Perm mul(const Perm& p, const Perm& q) { Perm r; for (int i=0;i<N;i++) r[i]=p[q[i]]; return r; }
static inline Perm invp(const Perm& p) { Perm r; for (int i=0;i<N;i++) r[p[i]]=i; return r; }
static inline int moved(const Perm& p) { int c=0; for (int i=0;i<N;i++) c += (p[i]!=i); return c; }
static Perm parse_cycle(const vector<vector<int>>& cyc) {
    Perm p; for (int i=0;i<N;i++) p[i]=i;
    for (auto &c : cyc) for (size_t j=0;j<c.size();j++) p[c[j]] = c[(j+1)%c.size()];
    return p;
}
static Perm genA() { return parse_cycle({{0,1},{2,3},{6,7},{8,9},{12,13},{14,15},{18,19},{20,21}}); }
static Perm genB() { return parse_cycle({{0,15,10,2},{1,8,20,11},{3,4,7,22},{5,21,13,17},{12,19},{14,16}}); }
struct Key { uint64_t lo, hi; bool operator==(const Key& o) const {return lo==o.lo && hi==o.hi;} };
struct KeyHash { size_t operator()(const Key& k) const { return k.lo ^ (k.hi*0x9e3779b97f4a7c15ULL); } };
static Key pack(const Perm& p) {
    uint64_t lo=0, hi=0;
    for (int i=0;i<12;i++) lo |= (uint64_t)p[i] << (5*i);
    for (int i=12;i<N;i++) hi |= (uint64_t)p[i] << (5*(i-12));
    return {lo,hi};
}
struct Group { vector<Perm> elems; unordered_set<Key,KeyHash> keys; };
static Group buildGroup(const Perm& a, const Perm& b, int expectedOrder) {
    Group G;
    Perm id; for (int i=0;i<N;i++) id[i]=i;
    G.keys.max_load_factor(0.7);
    G.keys.reserve((size_t)(expectedOrder*1.4));
    G.elems.reserve(expectedOrder);
    G.elems.push_back(id); G.keys.insert(pack(id));
    size_t head=0;
    while (head < G.elems.size()) {
        Perm cur = G.elems[head++];
        Perm na = mul(cur,a), nb = mul(cur,b);
        if (G.keys.insert(pack(na)).second) G.elems.push_back(na);
        if (G.keys.insert(pack(nb)).second) G.elems.push_back(nb);
        if ((head & 0xFFFFFF)==0 && head>0) cerr << "bfs " << head << "\n";
    }
    return G;
}
static int minCosetDist(const Group& G, const Perm& r, const Perm& s, int earlyBelow) {
    Perm t = mul(invp(s), r);
    int best = N+1;
    for (const Perm& u : G.elems) {
        int c=0;
        for (int i=0;i<N;i++) c += (u[t[i]] != i);
        if (c < best) { best = c; if (best < earlyBelow) return best; }
    }
    return best;
}
static Perm randomPerm(mt19937_64& rng) {
    Perm p; for (int i=0;i<N;i++) p[i]=i;
    for (int i=N-1;i>0;i--) swap(p[i], p[rng()%(i+1)]);
    return p;
}
int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    string mode = argc>1 ? argv[1] : "meta";
    Perm a=genA(), b=genB();
    Group G = buildGroup(a,b,10200960);
    cerr << "group order = " << G.elems.size() << "\n";
    if (mode=="meta") {
        cout << "group_order " << G.elems.size() << "\n";
        int mind=100; for (auto &g:G.elems) { int m=moved(g); if(m>0) mind=min(mind,m); }
        cout << "min_nonidentity_moved " << mind << "\n";
        auto order=[&](Perm p){ Perm q=p; int o=1; while(moved(q)>0){q=mul(q,p);o++;} return o; };
        cout << "order_a " << order(a) << " order_b " << order(b) << " order_ab " << order(mul(a,b)) << "\n";
        return 0;
    }
    if (mode=="search") {
        int d = argc>2 ? atoi(argv[2]) : 14;
        long long maxCandidates = argc>3 ? atoll(argv[3]) : 1000;
        int targetK = argc>4 ? atoi(argv[4]) : 5;
        uint64_t seed = argc>5 ? strtoull(argv[5],nullptr,10) : 20261215ULL;
        string out = argc>6 ? argv[6] : "";
        mt19937_64 rng(seed);
        Perm id; for (int i=0;i<N;i++) id[i]=i;
        vector<Perm> chosen; chosen.push_back(id);
        if (out.size()) { ofstream f(out); for (auto &p: chosen) { for(int i=0;i<N;i++) f << (int)p[i] << (i+1<N?' ':'\n'); } }
        long long tested=0;
        auto t0=chrono::steady_clock::now();
        while ((int)chosen.size()<targetK && tested<maxCandidates) {
            Perm r = randomPerm(rng); tested++;
            bool ok=true;
            for (size_t j=0;j<chosen.size();j++) {
                int md = minCosetDist(G, r, chosen[j], d);
                if (md < d) { ok=false; break; }
            }
            if (ok) {
                chosen.push_back(r);
                if (out.size()) { ofstream f(out, ios::app); for(int i=0;i<N;i++) f << (int)r[i] << (i+1<N?' ':'\n'); }
                auto t1=chrono::steady_clock::now();
                cerr << "ACCEPT k=" << chosen.size() << " tested=" << tested
                     << " elapsed=" << chrono::duration<double>(t1-t0).count() << "s\n";
            }
        }
        auto t1=chrono::steady_clock::now();
        cerr << "DONE k=" << chosen.size() << " tested=" << tested
             << " elapsed=" << chrono::duration<double>(t1-t0).count() << "s\n";
        return 0;
    }
    if (mode=="verify") {
        int d = argc>2 ? atoi(argv[2]) : 14;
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
        cout << "verifier: M23 natural action on 23 points (zero-based)\n";
        cout << "generators a,b from ATLAS M23G1-p23B0 (standard generators)\n";
        cout << "group_order " << G.elems.size() << " (expected 10200960) " << (G.elems.size()==10200960?"PASS":"FAIL") << "\n";
        int mind=100; for (auto &g:G.elems) { int m=moved(g); if(m>0) mind=min(mind,m); }
        cout << "min_nonidentity_moved_points " << mind << " " << (mind==16?"PASS":"FAIL") << "\n";
        cout << "input_reps " << reps.size() << " target_d " << d << "\n";
        int globalMin=100, bad=0; map<int,long long> hist; long long pairs=0;
        auto t0=chrono::steady_clock::now();
        for (size_t i=0;i<reps.size();i++) for (size_t j=i+1;j<reps.size();j++) {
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
        cout << "pair_distance_histogram"; for (auto &kv:hist) cout << " " << kv.first << ":" << kv.second; cout << "\n";
        cout << "code_size " << reps.size()*10200960ULL << " (k=" << reps.size() << ")\n";
        cout << "verify_seconds " << chrono::duration<double>(t1-t0).count() << "\n";
        return bad?1:0;
    }
    return 2;
}
