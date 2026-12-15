// Local search / ILS / exact search for unions of left cosets rG, G = M12 on symbols 0..11 fixing 12..n-1.
// Vertex = left coset (compact canonical id). xG ~ yG (conflict) iff canon(y^{-1} x) in B, B = {hG : h moves <= d-1 points}.
// Neighbours of xG: {x b G : b in Breps}.  Modes:
//   degree n d
//   ils    n d secs threads out_prefix [seed_file] [record_k]
//   exact  n d [max_candidates]
#include <bits/stdc++.h>
using namespace std;
typedef uint8_t u8; typedef uint16_t u16; typedef uint32_t u32; typedef uint64_t u64;
static const int GS = 95040, MAXN = 17;
struct P { u8 a[MAXN]; };

int n, d, R, m;                 // m = n-12 tail length
vector<array<u8,12>> G;
vector<int> map5;
int tailCodeSize;
vector<int> tailIdx;            // tail code -> compact index or -1
vector<array<u8,5>> first5;     // per tail code
vector<array<u8,MAXN>> rempos;  // per tail code
vector<array<u8,5>> tailVals;   // per compact index
vector<array<u8,12>> restVals;  // per compact index: 12 non-tail values sorted
u32 NC;                         // number of cosets
vector<u64> badbits; vector<P> Breps; static const int F[8]={1,1,2,6,24,120,720,5040};

void build_group(){
    int gens[3][12]={{1,2,3,4,5,6,7,8,9,10,0,11},{9,4,6,7,1,8,2,3,5,0,11,10},{0,9,3,2,8,6,5,7,4,1,10,11}};
    set<array<u8,12>> seen; array<u8,12> id; for(int i=0;i<12;i++) id[i]=i;
    G.push_back(id); seen.insert(id);
    for(size_t h=0;h<G.size();h++) for(auto&g:gens){ array<u8,12> nx; for(int i=0;i<12;i++) nx[i]=G[h][g[i]]; if(seen.insert(nx).second) G.push_back(nx); }
    if((int)G.size()!=GS){ fprintf(stderr,"group size %zu\n",G.size()); exit(1); }
    map5.assign(248832,-1);
    for(int j=0;j<GS;j++){ auto&g=G[j]; int key=g[0]+12*(g[1]+12*(g[2]+12*(g[3]+12*g[4]))); if(map5[key]!=-1){fprintf(stderr,"not sharp\n");exit(1);} map5[key]=j; }
}
void build_tails(){
    tailCodeSize=1; for(int i=0;i<m;i++) tailCodeSize*=n;
    tailIdx.assign(tailCodeSize,-1); first5.resize(tailCodeSize); rempos.resize(tailCodeSize);
    int cnt=0;
    for(int c=0;c<tailCodeSize;c++){
        int t=c; int arr[5]; for(int i=m-1;i>=0;i--){ arr[i]=t%n; t/=n; }
        bool used[MAXN]={0}; bool ok=true; for(int i=0;i<m;i++){ if(used[arr[i]]) ok=false; used[arr[i]]=1; }
        if(!ok) continue;
        tailIdx[c]=cnt++; array<u8,5> tv{}; for(int i=0;i<m;i++) tv[i]=arr[i]; tailVals.push_back(tv);
        array<u8,12> rv; int k=0; for(int v=0;v<n;v++) if(!used[v]) rv[k++]=v; restVals.push_back(rv);
        for(int i=0;i<5;i++) first5[c][i]=rv[i];
        for(int i=0;i<7;i++) rempos[c][rv[5+i]]=i;
    }
    NC=(u32)cnt*5040u;
}
static inline u32 canon(const u8* y){
    int tc=0; for(int i=12;i<n;i++) tc=tc*n+y[i];
    u8 pos[MAXN]; for(int i=0;i<12;i++) pos[y[i]]=i;
    const u8* f=first5[tc].data();
    int key=pos[f[0]]+12*(pos[f[1]]+12*(pos[f[2]]+12*(pos[f[3]]+12*pos[f[4]])));
    const u8* g=G[map5[key]].data(); const u8* rp=rempos[tc].data();
    int v[7]; for(int i=0;i<7;i++) v[i]=rp[y[g[5+i]]];
    int rank=0; for(int i=0;i<6;i++){ int c=0; for(int j=i+1;j<7;j++) c+=(v[j]<v[i]); rank+=c*F[6-i]; }
    return (u32)tailIdx[tc]*5040u+rank;
}
static inline void decode(u32 id, u8* y){
    int ti=id/5040, r=id%5040; auto&rv=restVals[ti];
    for(int i=0;i<5;i++) y[i]=rv[i];
    int av[7]; for(int i=0;i<7;i++) av[i]=rv[5+i]; int mm=7;
    for(int i=0;i<7;i++){ int f=F[6-i]; int ix=r/f; r%=f; y[5+i]=av[ix]; for(int j=ix;j<mm-1;j++) av[j]=av[j+1]; mm--; }
    for(int i=0;i<m;i++) y[12+i]=tailVals[ti][i];
}
static inline bool isbad(u32 id){ return badbits[id>>6]>>(id&63)&1; }
static inline bool adjacent(const u8* u, const u8* v){ // conflict between uG and vG (u != v cosets)
    u8 vi[MAXN], z[MAXN]; for(int i=0;i<n;i++) vi[v[i]]=i; for(int i=0;i<n;i++) z[i]=vi[u[i]]; return isbad(canon(z));
}
void build_bad(){
    badbits.assign((NC+63)/64,0);
    vector<vector<int>> ders(R+1);
    for(int k=2;k<=R;k++){ vector<int> p(k); iota(p.begin(),p.end(),0); do{ bool ok=true; for(int i=0;i<k;i++) if(p[i]==i) ok=false; if(ok) ders[k].insert(ders[k].end(),p.begin(),p.end()); }while(next_permutation(p.begin(),p.end())); }
    u8 h[MAXN]; for(int i=0;i<n;i++) h[i]=i; u32 c=canon(h); badbits[c>>6]|=1ULL<<(c&63);
    long long Hs=1;
    for(int k=2;k<=R;k++){
        vector<int> comb(k); iota(comb.begin(),comb.end(),0); int nd=ders[k].size()/k;
        while(true){
            for(int q=0;q<nd;q++){ for(int i=0;i<n;i++) h[i]=i; for(int t=0;t<k;t++) h[comb[t]]=comb[ders[k][q*k+t]]; c=canon(h); badbits[c>>6]|=1ULL<<(c&63); Hs++; }
            int p=k-1; while(p>=0&&comb[p]==n-k+p) p--; if(p<0) break; comb[p]++; for(int j=p+1;j<k;j++) comb[j]=comb[j-1]+1;
        }
    }
    u8 idp[MAXN]; for(int i=0;i<n;i++) idp[i]=i; u32 idc=canon(idp);
    for(u32 w=0;w<badbits.size();w++){ u64 x=badbits[w]; while(x){ u32 id=w*64+__builtin_ctzll(x); x&=x-1; if(id==idc) continue; P p; decode(id,p.a); Breps.push_back(p); } }
    fprintf(stderr,"n=%d d=%d cosets=%u |H_R|=%lld degree=%zu\n",n,d,NC,Hs,Breps.size());
}
void selftest(){
    mt19937_64 rng(7); u8 y[MAXN], z[MAXN];
    for(int t=0;t<20000;t++){
        u32 id=rng()%NC; decode(id,y); if(canon(y)!=id){ fprintf(stderr,"roundtrip fail\n"); exit(1); }
        auto&g=G[rng()%GS]; for(int i=0;i<12;i++) z[i]=y[g[i]]; for(int i=12;i<n;i++) z[i]=y[i];
        if(canon(z)!=id){ fprintf(stderr,"coset invariance fail\n"); exit(1); }
    }
}

// ---------------- ILS ----------------
mutex gmtx; int gbest=0; string outprefix; int recordK=0; atomic<bool> stopAll(false);
chrono::steady_clock::time_point T0; double limitSec;
double el(){ return chrono::duration<double>(chrono::steady_clock::now()-T0).count(); }

void write_sol(const string& path, const vector<P>& sol){
    ofstream o(path+".tmp"); for(auto&p:sol){ for(int i=0;i<n;i++) o<<(int)p.a[i]<<(i+1==n?'\n':' '); } o.close();
    std::error_code ec; filesystem::remove(path,ec); filesystem::rename(path+".tmp",path,ec);
}

struct Search {
    vector<u16> conf, sx; vector<u64> inS;
    vector<u32> slotId; vector<P> slotP; vector<int> freeSlots; vector<int> active; vector<int> posA;
    mt19937_64 rng; int tid;
    Search(int t,u64 seed):rng(seed),tid(t){ conf.assign(NC,0); sx.assign(NC,0); inS.assign((NC+63)/64,0); }
    bool in(u32 v) const { return inS[v>>6]>>(v&63)&1; }
    int size() const { return active.size(); }
    void add(u32 id, const u8* p){
        int s; if(freeSlots.empty()){ s=slotId.size(); slotId.push_back(0); slotP.push_back(P()); posA.push_back(-1); } else { s=freeSlots.back(); freeSlots.pop_back(); }
        slotId[s]=id; memcpy(slotP[s].a,p,MAXN); posA[s]=active.size(); active.push_back(s); inS[id>>6]|=1ULL<<(id&63);
        u16 key=s+1; u8 y[MAXN];
        (void)y; apply(p,key,+1);
    }
    void apply(const u8* p, u16 key, int dir){ // batched with prefetch: conf arrays are DRAM-bound for n=16
        const int BS=64; u32 ids[BS]; u8 y[MAXN]; size_t NB=Breps.size();
        for(size_t s0=0;s0<NB;s0+=BS){ int cnt=min((size_t)BS,NB-s0);
            for(int t=0;t<cnt;t++){ const u8* b=Breps[s0+t].a; for(int i=0;i<n;i++) y[i]=p[b[i]]; ids[t]=canon(y); __builtin_prefetch(&conf[ids[t]],1); __builtin_prefetch(&sx[ids[t]],1); }
            if(dir>0) for(int t=0;t<cnt;t++){ conf[ids[t]]++; sx[ids[t]]^=key; } else for(int t=0;t<cnt;t++){ conf[ids[t]]--; sx[ids[t]]^=key; } }
    }
    void removeSlot(int s){
        u32 id=slotId[s]; inS[id>>6]&=~(1ULL<<(id&63)); u16 key=s+1; u8 y[MAXN]; const u8* p=slotP[s].a;
        (void)y; apply(p,key,-1);
        int ap=posA[s]; int last=active.back(); active[ap]=last; posA[last]=ap; active.pop_back(); posA[s]=-1; freeSlots.push_back(s);
    }
    bool tryAddFree(u32 v){ if(in(v)||conf[v]!=0) return false; P p; decode(v,p.a); add(v,p.a); return true; }
    // one full pass: add free vertices, then 1->2 swaps. returns gain.
    int pass(){
        int before=size();
        vector<vector<u32>> tight(slotId.size()); const int CAP=48;
        for(u32 v=0; v<NC; v++){
            u16 c=conf[v]; if(c>1) continue; if(in(v)) continue;
            if(c==0) continue; else { int s=sx[v]-1; if(tight[s].size()<CAP) tight[s].push_back(v); else { size_t r=rng()%(tight[s].size()*4); if(r<CAP) tight[s][r]=v; } }
        }
        { u64 a; do{ a=(rng()%NC)|1; }while(std::gcd(a,(u64)NC)!=1); u64 c0=rng()%NC, v=c0;
          for(u64 i=0;i<NC;i++){ if(conf[v]==0 && !in((u32)v)) tryAddFree((u32)v); v+=a; if(v>=NC) v-=NC; if(v>=NC) v%=NC; if((i&0xFFFFF)==0 && el()>limitSec) return size()-before; } }
        vector<int> order; for(size_t s=0;s<tight.size();s++) if(tight[s].size()>=2) order.push_back(s);
        shuffle(order.begin(),order.end(),rng);
        for(int s:order){
            if(el()>limitSec) break;
            if(posA[s]<0) continue;
            vector<P> cand; vector<u32> cid;
            for(u32 v:tight[s]) if(!in(v)&&conf[v]==1&&sx[v]==s+1){ P p; decode(v,p.a); cand.push_back(p); cid.push_back(v); }
            if(cand.size()<2) continue;
            int a=-1,b=-1;
            for(size_t i=0;i<cand.size()&&a<0;i++) for(size_t j=i+1;j<cand.size();j++) if(!adjacent(cand[i].a,cand[j].a)){ a=i; b=j; break; }
            if(a<0) continue;
            removeSlot(s); add(cid[a],cand[a].a); add(cid[b],cand[b].a);
            for(size_t i=0;i<cid.size();i++) if((int)i!=a&&(int)i!=b) tryAddFree(cid[i]);
        }
        return size()-before;
    }
    void improve(){ while(!stopAll.load() && el()<limitSec){ if(pass()<=0) break; } }
    vector<int> solNeighbours(const u8* p){ vector<int> r; for(int s:active) if(adjacent(p,slotP[s].a)) r.push_back(s); return r; }
    void forceInsert(u32 v){ if(in(v)) return; P p; decode(v,p.a); for(int s:solNeighbours(p.a)) removeSlot(s); add(v,p.a); }
    u32 pickKickVertex(){ // random non-solution vertex with conf in {1,2} (prefer), fallback any
        for(int t=0;t<4000;t++){ u32 v=rng()%NC; if(in(v)) continue; u16 c=conf[v]; if(c==1||c==2) return v; }
        for(;;){ u32 v=rng()%NC; if(!in(v)) return v; }
    }
    vector<pair<u32,P>> snapshot(){ vector<pair<u32,P>> r; for(int s:active) r.push_back({slotId[s],slotP[s]}); return r; }
    void restore(const vector<pair<u32,P>>& best){
        unordered_set<u32> want; for(auto&e:best) want.insert(e.first);
        vector<int> rm; for(int s:active) if(!want.count(slotId[s])) rm.push_back(s);
        for(int s:rm) removeSlot(s);
        for(auto&e:best) if(!in(e.first)) add(e.first,e.second.a);
    }
};

void report(Search& S){
    int k=S.size();
    lock_guard<mutex> lk(gmtx);
    if(k>gbest){
        gbest=k; vector<P> sol; for(int s:S.active) sol.push_back(S.slotP[s]);
        fprintf(stdout,"[%.1fs] t%d BEST %d cosets (code %lld)%s\n",el(),S.tid,k,(long long)k*GS,(k>recordK?"  ** above record **":"")); fflush(stdout);
        write_sol(outprefix+"_best.txt",sol);
    }
}

vector<P> seedReps;
void worker(int tid){
    Search S(tid, 0x9E3779B97F4A7C15ULL*(tid+1)+12345);
    if(!seedReps.empty()){
        for(auto&p:seedReps){ u32 id=canon(p.a); if(S.in(id)) continue; if(!S.solNeighbours(p.a).empty()){ fprintf(stderr,"seed conflict!\n"); exit(2); } S.add(id,p.a); }
    } else { u8 idp[MAXN]; for(int i=0;i<n;i++) idp[i]=i; S.add(canon(idp),idp); }
    S.improve(); report(S);
    auto best=S.snapshot(); int bestk=S.size(); long long it=0; int sinceImp=0;
    int kickMax = max(2, bestk/40);
    while(!stopAll.load() && el()<limitSec){
        int nk = 1 + (int)(S.rng()%max(1,min(kickMax, 1+sinceImp/50)));
        for(int i=0;i<nk;i++) S.forceInsert(S.pickKickVertex());
        S.improve(); it++;
        int k=S.size();
        if(k>bestk){ bestk=k; best=S.snapshot(); sinceImp=0; report(S); }
        else { sinceImp++; if(k<bestk-max(1,bestk/200) || (k<bestk && S.rng()%4==0)) S.restore(best); else if(k==bestk) best=S.snapshot(); }
        if(it%200==0){ fprintf(stderr,"t%d it=%lld cur=%d best=%d %.1fs\n",tid,it,k,bestk,el()); }
    }
    fprintf(stderr,"t%d done it=%lld best=%d\n",tid,it,bestk);
}

// ---------------- exact (identity + orbit rep + max clique) ----------------
int maxCliqueSize; vector<int> bestClique;
void mcq(vector<vector<u64>>& A, vector<int> cand, vector<int>& cur){
    // simple greedy-colouring bound (Tomita MCQ)
    if(cand.empty()){ if((int)cur.size()>maxCliqueSize){ maxCliqueSize=cur.size(); bestClique=cur; } return; }
    vector<int> col(cand.size()), ord; { vector<vector<int>> classes; for(int v:cand){ size_t c=0; for(;c<classes.size();c++){ bool ok=true; for(int u:classes[c]) if(A[v][u>>6]>>(u&63)&1){ ok=false; break; } if(ok) break; } if(c==classes.size()) classes.push_back({}); classes[c].push_back(v); }
      for(size_t c=0;c<classes.size();c++) for(int v:classes[c]){ ord.push_back(v); col[ord.size()-1]=c+1; } }
    for(int i=ord.size()-1;i>=0;i--){
        if((int)cur.size()+col[i]<=maxCliqueSize) return;
        int v=ord[i]; vector<int> nc; for(int j=0;j<i;j++){ int u=ord[j]; if(A[v][u>>6]>>(u&63)&1) nc.push_back(u); }
        cur.push_back(v); mcq(A,nc,cur); cur.pop_back();
    }
}
int exact_mode(long long maxC){
    u8 idp[MAXN]; for(int i=0;i<n;i++) idp[i]=i; u32 idc=canon(idp);
    vector<u32> C; for(u32 v=0;v<NC;v++) if(!isbad(v)) C.push_back(v);
    fprintf(stderr,"candidates compatible with identity: %zu\n",C.size()); if((long long)C.size()>maxC){ fprintf(stderr,"too many\n"); return 1; }
    unordered_map<u32,int> ix; for(size_t i=0;i<C.size();i++) ix[C[i]]=i;
    // orbits of G (left multiplication) on C
    vector<int> orb(C.size(),-1); vector<int> reps; int gens[3][12]={{1,2,3,4,5,6,7,8,9,10,0,11},{9,4,6,7,1,8,2,3,5,0,11,10},{0,9,3,2,8,6,5,7,4,1,10,11}};
    for(size_t i=0;i<C.size();i++){ if(orb[i]>=0) continue; int o=reps.size(); reps.push_back(i); vector<int> st={(int)i}; orb[i]=o;
        while(!st.empty()){ int a=st.back(); st.pop_back(); u8 y[MAXN],z[MAXN]; decode(C[a],y);
            for(auto&g:gens){ for(int t=0;t<n;t++) z[t]=(y[t]<12? g[y[t]] : y[t]); u32 c=canon(z); auto f=ix.find(c); if(f==ix.end()){ fprintf(stderr,"orbit leaves C\n"); return 2; } if(orb[f->second]<0){ orb[f->second]=o; st.push_back(f->second);} } } }
    fprintf(stderr,"G-orbits on candidates: %zu\n",reps.size());
    int best=0; vector<u32> bestSet;
    for(size_t r=0;r<reps.size();r++){
        u32 v=C[reps[r]]; u8 pv[MAXN]; decode(v,pv);
        vector<u32> D; vector<P> DP;
        for(u32 w:C){ if(w==v) continue; P pw; decode(w,pw.a); if(!adjacent(pv,pw.a)){ D.push_back(w); DP.push_back(pw); } }
        int K=D.size(); vector<vector<u64>> A(K, vector<u64>((K+63)/64,0)); long long edges=0;
        for(int i=0;i<K;i++) for(int j=i+1;j<K;j++) if(!adjacent(DP[i].a,DP[j].a)){ A[i][j>>6]|=1ULL<<(j&63); A[j][i>>6]|=1ULL<<(i&63); edges++; }
        maxCliqueSize=0; bestClique.clear(); vector<int> all(K); iota(all.begin(),all.end(),0); vector<int> cur; mcq(A,all,cur);
        fprintf(stderr,"orbit %zu: |D|=%d compat-edges=%lld maxclique=%d -> code of %d cosets\n",r,K,edges,maxCliqueSize,2+maxCliqueSize);
        if(2+maxCliqueSize>best){ best=2+maxCliqueSize; bestSet={idc,v}; for(int i:bestClique) bestSet.push_back(D[i]); }
    }
    printf("EXACT n=%d d=%d max cosets (identity WLOG, all G-orbit reps) = %d\n",n,d,best);
    vector<P> sol; for(u32 id:bestSet){ P p; decode(id,p.a); sol.push_back(p); }
    write_sol(outprefix+"_exact_"+to_string(best)+".txt",sol);
    return 0;
}

// ---------------- lean bitset greedy (n up to 17) ----------------
struct B2 { u8 a[MAXN]; u8 ib[MAXN]; };
vector<B2> B2s;
void build_b2(){
    B2s.resize(Breps.size());
    for(size_t j=0;j<Breps.size();j++){
        const u8* a=Breps[j].a; B2& e=B2s[j];
        for(int i=0;i<n;i++){ e.a[i]=a[i]; e.ib[a[i]]=i; }
    }
    vector<P>().swap(Breps);
    fprintf(stderr,"B2 built %zu entries (%.0f MB)\n",B2s.size(),B2s.size()*sizeof(B2)/1048576.0);
}
void write_ids(const string& path, const vector<u32>& ids){
    vector<P> sol(ids.size());
    for(size_t i=0;i<ids.size();i++) decode(ids[i],sol[i].a);
    ofstream o(path+".tmp"); for(auto&p:sol){ for(int i=0;i<n;i++) o<<(int)p.a[i]<<(i+1==n?'\n':' '); } o.close();
    std::error_code ec; filesystem::remove(path,ec); filesystem::rename(path+".tmp",path,ec);
}
void greedy_worker(int tid, u64 seed){
    u64 NW=badbits.size();
    vector<u64> blocked=badbits;
    // mask invalid tail ids in last word
    u32 rem=NC&63; if(rem) blocked.back() |= (~0ULL)<<rem;
    vector<u32> sol; sol.reserve(4096);
    u8 idp[MAXN]; for(int i=0;i<n;i++) idp[i]=i; sol.push_back(canon(idp));
    mt19937_64 rng(seed);
    u64 start=rng()%NW;
    u8 y[MAXN]; P p;
    u64 wi=start;
    long long adds=0;
    for(u64 step=0; step<NW && !stopAll.load(memory_order_relaxed); step++){
        u64 w=blocked[wi];
        while(~w){
            int bit=__builtin_ctzll(~w);
            u32 v=(u32)(wi*64+bit);
            if(v>=NC) break;
            decode(v,p.a);
            u32 idc=canon(p.a);
            sol.push_back(idc); adds++;
            // mark neighbourhood: canon(p o b) for b in Breps (batched, inverse-prefetch path)
            u8 invp[MAXN]; for(int i=0;i<n;i++) invp[p.a[i]]=i;
            const int BS=64; int tcs[BS]; u32 ids[BS]; size_t NB=B2s.size();
            for(size_t s0=0;s0<NB;s0+=BS){
                int cnt=(int)min((size_t)BS,NB-s0); int j0=(int)s0;
                for(int t=0;t<cnt;t++){
                    const B2& e=B2s[j0+t];
                    int tc=0; for(int i=12;i<n;i++) tc=tc*n+p.a[e.a[i]];
                    tcs[t]=tc;
                    __builtin_prefetch(&first5[tc],0,1); __builtin_prefetch(&rempos[tc],0,1); __builtin_prefetch(&tailIdx[tc],0,1);
                }
                for(int t=0;t<cnt;t++){
                    const B2& e=B2s[j0+t]; int tc=tcs[t];
                    const u8* f=first5[tc].data(); const u8* ib=e.ib;
                    int key=ib[invp[f[0]]]+12*(ib[invp[f[1]]]+12*(ib[invp[f[2]]]+12*(ib[invp[f[3]]]+12*ib[invp[f[4]]])));
                    const u8* g=G[map5[key]].data(); const u8* rp=rempos[tc].data(); const u8* a=e.a;
                    int v[7]; for(int k=0;k<7;k++) v[k]=rp[p.a[a[g[5+k]]]];
                    int rank=0; for(int i=0;i<6;i++){ int c=0; for(int j=i+1;j<7;j++) c+=(v[j]<v[i]); rank+=c*F[6-i]; }
                    ids[t]=(u32)tailIdx[tc]*5040u+rank;
                    __builtin_prefetch(&blocked[ids[t]>>6],1,1);
                }
                for(int t=0;t<cnt;t++){ u32 id=ids[t]; blocked[id>>6] |= 1ULL<<(id&63); }
            }
            if(adds%8==0 || (adds<10)){
                lock_guard<mutex> lk(gmtx);
                if((int)sol.size()>gbest){
                    gbest=sol.size();
                    fprintf(stdout,"[%.1fs] t%d BEST %d cosets (code %lld) adds=%lld\n",el(),tid,gbest,(long long)gbest*GS,adds); fflush(stdout);
                    write_ids(outprefix+"_best.txt",sol);
                }
            }
            if(el()>limitSec){ stopAll.store(true); break; }
            w=blocked[wi];
        }
        wi++; if(wi==NW) wi=0;
    }
    lock_guard<mutex> lk(gmtx);
    if((int)sol.size()>gbest){ gbest=sol.size(); write_ids(outprefix+"_best.txt",sol); }
    fprintf(stderr,"t%d done adds=%lld size=%zu best=%d %.1fs\n",tid,adds,sol.size(),gbest,el());
}

int verify_mode(const string& path, int th){
    ifstream in(path); string line; vector<P> reps;
    while(getline(in,line)){ stringstream ss(line); P p; int v,c=0; while(ss>>v){ if(c<MAXN) p.a[c]=v; c++; } if(c==n){ bool ok=true; bool seen[MAXN]={0}; for(int i=0;i<n;i++){ if(p.a[i]>=n||seen[p.a[i]]) ok=false; else seen[p.a[i]]=1; } if(!ok){ fprintf(stderr,"invalid perm\n"); return 2; } reps.push_back(p); } else if(c>0){ fprintf(stderr,"bad line\n"); return 2; } }
    int K=reps.size(); long long total=0; atomic<int> next(0); atomic<bool> fail(false); mutex mtx; int fi=-1,fj=-1;
    auto work=[&](int tid){ (void)tid; for(;;){ int i=next.fetch_add(1); if(i>=K-1||fail.load()) break; for(int j=i+1;j<K;j++){ if(adjacent(reps[i].a,reps[j].a)){ lock_guard<mutex> lk(mtx); if(!fail.exchange(true)){fi=i;fj=j;} break; } } } };
    vector<thread> ts; for(int t=0;t<th;t++) ts.emplace_back(work,t); for(auto&t:ts) t.join();
    total=(long long)K*(K-1)/2;
    if(fail.load()){ printf("FAIL n=%d d=%d k=%d pair=(%d,%d)\n",n,d,K,fi,fj); return 1; }
    printf("PASS reps=%d pairs=%lld code_size=%lld n=%d d=%d\n",K,total,(long long)K*GS,n,d);
    return 0;
}

// ---------------- M(17,8) slices from M(16,8) ----------------
int slices_mode(const string& path16, const string& outpath, double secs, int th, const string& seedpath){
    // read 16-permutation code
    ifstream in(path16); string line; vector<array<u8,16>> R16;
    while(getline(in,line)){ stringstream ss(line); array<u8,16> r; int v,c=0; while(ss>>v){ if(c<16) r[c]=v; c++; } if(c==16) R16.push_back(r); }
    fprintf(stderr,"read %zu n16 reps\n",R16.size());
    vector<P> reps; vector<u32> ids; unordered_set<u32> seen;
    // slices: choose fixed tail position p (12..16) and fixed symbol a (0..16)
    for(int a=0;a<17;a++) for(int p=12;p<17;p++){
        for(auto& r:R16){
            P y; int k=0;
            for(int i=0;i<12;i++){ int val=r[i]; y.a[i]=(u8)(val<a?val:val+1); }
            for(int t=12;t<17;t++){
                if(t==p){ y.a[t]=(u8)a; continue; }
                int val=r[12+k]; k++; y.a[t]=(u8)(val<a?val:val+1);
            }
            u32 id=canon(y.a);
            if(seen.insert(id).second){ reps.push_back(y); ids.push_back(id); }
        }
    }
    int N=reps.size();
    fprintf(stderr,"candidates N=%d\n",N);
    size_t W=(N+63)/64; vector<u64> mat((size_t)N*W,0);
    atomic<int> next(0);
    auto wk=[&](int tid){(void)tid; for(;;){ int i=next.fetch_add(1); if(i>=N-1) break; u64* row=&mat[(size_t)i*W]; for(int j=i+1;j<N;j++){ if(adjacent(reps[i].a,reps[j].a)) row[j>>6]|=1ULL<<(j&63); } } };
    vector<thread> ts; for(int t=0;t<th;t++) ts.emplace_back(wk,t); for(auto&t:ts) t.join();
    vector<vector<int>> adj(N); long long edges=0;
    for(int i=0;i<N;i++){ u64* row=&mat[(size_t)i*W]; for(size_t w=0;w<W;w++){ u64 x=row[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int j=(int)(w*64+b); adj[i].push_back(j); adj[j].push_back(i); edges++; } } }
    fprintf(stderr,"edges=%lld avgdeg=%.1f\n",edges,2.0*edges/N);
    vector<char> inS(N,0); vector<int> conf(N,0), sx(N,0), slist, posl(N,-1);
    vector<int> freeV, oneV, posFree(N,-1), posOne(N,-1);
    auto eraseB=[&](int u){
        int p=posFree[u]; if(p>=0){ int last=freeV.back(); freeV[p]=last; posFree[last]=p; freeV.pop_back(); posFree[u]=-1; }
        p=posOne[u]; if(p>=0){ int last=oneV.back(); oneV[p]=last; posOne[last]=p; oneV.pop_back(); posOne[u]=-1; }
    };
    auto insertB=[&](int u){
        if(inS[u]) return;
        if(conf[u]==0){ posFree[u]=(int)freeV.size(); freeV.push_back(u); }
        else if(conf[u]==1){ posOne[u]=(int)oneV.size(); oneV.push_back(u); }
    };
    auto addV=[&](int v){
        eraseB(v); inS[v]=1; posl[v]=slist.size(); slist.push_back(v);
        for(int u:adj[v]){ eraseB(u); conf[u]++; sx[u]^=(v+1); insertB(u); }
    };
    auto remV=[&](int v){
        inS[v]=0; int p=posl[v]; int last=slist.back(); slist[p]=last; posl[last]=p; slist.pop_back(); posl[v]=-1;
        for(int u:adj[v]){ eraseB(u); conf[u]--; sx[u]^=(v+1); insertB(u); }
        insertB(v);
    };
    auto resetAll=[&](){
        fill(inS.begin(),inS.end(),0); fill(conf.begin(),conf.end(),0); fill(sx.begin(),sx.end(),0);
        slist.clear(); fill(posl.begin(),posl.end(),-1);
        freeV.clear(); oneV.clear(); fill(posFree.begin(),posFree.end(),-1); fill(posOne.begin(),posOne.end(),-1);
        for(int v=0;v<N;v++){ posFree[v]=freeV.size(); freeV.push_back(v); }
    };
    mt19937 rng(20261215);
    double t0=el(); int bestK=0; vector<int> bestSet;
    auto write_if_best=[&](int K){
        if(K>bestK){ bestK=K; bestSet=slist; fprintf(stdout,"[%.1fs] BEST %d (code %lld)\n",el()-t0,bestK,(long long)bestK*GS); fflush(stdout);
            vector<P> sol; for(int v:bestSet) sol.push_back(reps[v]);
            ofstream o(outpath+".tmp"); for(auto&p:sol){ for(int i=0;i<n;i++) o<<(int)p.a[i]<<(i+1==n?'\n':' '); } o.close(); std::error_code ec; filesystem::remove(outpath,ec); filesystem::rename(outpath+".tmp",outpath,ec);
        }
    };
    // optional seed from a valid witness in this candidate pool
    unordered_map<u32,int> idIndex; idIndex.reserve(N*2);
    for(int i=0;i<N;i++) idIndex[ids[i]]=i;
    if(!seedpath.empty()){
        ifstream sin(seedpath); string sline; int sc=0;
        while(getline(sin,sline)){ stringstream ss(sline); P p; int v,c=0; while(ss>>v){ if(c<MAXN) p.a[c]=v; c++; } if(c==n){ u32 id=canon(p.a); auto f=idIndex.find(id); if(f!=idIndex.end()){ int vi=f->second; if(!inS[vi]&&conf[vi]==0){ addV(vi); sc++; } } } }
        fprintf(stderr,"seed loaded %d vertices from %s\n",sc,seedpath.c_str());
    } else {
        // random greedy init
        while(!freeV.empty()){ int v=freeV[rng()%freeV.size()]; addV(v); }
    }
    while(!freeV.empty()){ int v=freeV[rng()%freeV.size()]; addV(v); }
    write_if_best(slist.size());
    long long steps=0, plateaus=0, kicks=0, sinceImp=0; double lastLog=el()-t0;
    while(el()-t0<secs){
        // consume free vertices greedily in random order
        while(!freeV.empty()){
            int v=freeV[rng()%freeV.size()];
            addV(v);
        }
        if((int)slist.size()>bestK){ write_if_best(slist.size()); sinceImp=0; }
        // plateau move: pick a 1-tight vertex, remove its unique blocker; its removal frees it (and maybe others)
        if(oneV.empty()){
            // kick: remove random chosen vertex
            if(!slist.empty()) remV(slist[rng()%slist.size()]);
            continue;
        }
        int v=oneV[rng()%oneV.size()];
        int x=sx[v]-1;
        if(x<0||x>=N||!inS[x]||conf[v]!=1){ sinceImp++; continue; }
        remV(x);
        // realize the swap immediately so the plateau stays maximal, then freeV consumption next loop adds any freed vertices
        if(!inS[v]&&conf[v]==0) addV(v);
        plateaus++; steps++; sinceImp++;
        if(sinceImp>40000){
            // perturbation kick: restore best most of the time, else kick current; force-insert a 2- or 3-tight vertex
            if(kicks%3!=2){ resetAll(); for(int u:bestSet) addV(u); }
            int pick=-1;
            for(int t=0;t<2000;t++){ int c=rng()%N; if(!inS[c]&&(conf[c]==2||conf[c]==3)){ pick=c; break; } }
            if(pick>=0){
                vector<int> nb; for(int u:adj[pick]) if(inS[u]) nb.push_back(u);
                for(int u:nb) remV(u);
                if(!inS[pick]&&conf[pick]==0) addV(pick);
            } else if(!slist.empty()){ remV(slist[rng()%slist.size()]); }
            kicks++; sinceImp=0;
        }
        if(el()-t0-lastLog>5.0){
            lastLog=el()-t0;
            fprintf(stderr,"[%.1fs] size=%zu best=%d steps=%lld plateaus=%lld kicks=%lld free=%zu one=%zu\n",lastLog,slist.size(),bestK,steps,plateaus,kicks,freeV.size(),oneV.size());
        }
    }
    write_if_best(slist.size());
    fprintf(stdout,"SLICES FINAL best=%d steps=%lld plateaus=%lld kicks=%lld\n",bestK,steps,plateaus,kicks);
    { vector<P> sol; for(int v:bestSet) sol.push_back(reps[v]); ofstream o(outpath+".tmp"); for(auto&p:sol){ for(int i=0;i<n;i++) o<<(int)p.a[i]<<(i+1==n?'\n':' '); } o.close(); std::error_code ec; filesystem::remove(outpath,ec); filesystem::rename(outpath+".tmp",outpath,ec); }
    return 0;
}

// ---------------- extend an existing valid coset set by random sampling ----------------
int extend_mode(const string& inpath, const string& outpath, double secs, int th){
    ifstream in(inpath); string line; vector<P> sol;
    while(getline(in,line)){ stringstream ss(line); P p; int v,c=0; while(ss>>v){ if(c<MAXN) p.a[c]=v; c++; } if(c==n) sol.push_back(p); }
    fprintf(stderr,"read %zu reps\n",sol.size());
    auto write_sol_now=[&](const vector<P>& S){ ofstream o(outpath+".tmp"); for(auto&p:S){ for(int i=0;i<n;i++) o<<(int)p.a[i]<<(i+1==n?'\n':' '); } o.close(); std::error_code ec; filesystem::remove(outpath,ec); filesystem::rename(outpath+".tmp",outpath,ec); };
    double t0=el(); long long tested=0, added=0;
    const int BATCH=30000;
    while(el()-t0<secs){
        vector<P> snap=sol;
        int bs=BATCH; vector<P> found; mutex mtx;
        auto work=[&](int tid){ (void)tid; u8 invc[MAXN], z[MAXN]; P cand; mt19937_64 rng(0xD1B54A32D192ED03ULL*(tid+1)+tested+12345);
            for(int it=0;it<bs/th;it++){
                for(int i=0;i<n;i++) cand.a[i]=i;
                for(int i=n-1;i>0;i--){ int j=rng()%(i+1); swap(cand.a[i],cand.a[j]); }
                for(int i=0;i<n;i++) invc[cand.a[i]]=i;
                bool ok=true; u8 y[MAXN];
                for(auto& p:snap){ for(int i=0;i<n;i++) y[i]=p.a[i]; for(int i=0;i<n;i++) z[i]=invc[y[i]]; if(isbad(canon(z))){ ok=false; break; } }
                if(ok){ lock_guard<mutex> lk(mtx); found.push_back(cand); }
            }
        };
        vector<thread> ts; for(int t=0;t<th;t++) ts.emplace_back(work,t); for(auto&t:ts) t.join();
        tested+=bs;
        int addedBatch=0;
        for(auto& cand:found){
            u8 invc[MAXN], z[MAXN]; for(int i=0;i<n;i++) invc[cand.a[i]]=i;
            bool ok=true; for(auto& p:sol){ for(int i=0;i<n;i++) z[i]=invc[p.a[i]]; if(isbad(canon(z))){ ok=false; break; } }
            if(ok){ sol.push_back(cand); added++; addedBatch++; }
        }
        if(addedBatch>0){ fprintf(stdout,"[%.1fs] tested=%lld added=%lld batch+=%d size=%zu (code %lld)\n",el()-t0,tested,added,addedBatch,sol.size(),(long long)sol.size()*GS); fflush(stdout); write_sol_now(sol); }
    }
    fprintf(stdout,"EXTEND FINAL tested=%lld added=%lld size=%zu (code %lld)\n",tested,added,sol.size(),(long long)sol.size()*GS);
    write_sol_now(sol);
    return 0;
}

int main(int argc,char**argv){
    if(argc<4){ fprintf(stderr,"usage: degree|ils|exact|greedy|verify|slices|extend n d ...\n"); return 1; }
    string mode=argv[1]; n=atoi(argv[2]); d=atoi(argv[3]); R=d-1; m=n-12;
    build_group(); build_tails(); selftest(); build_bad();
    if(mode=="degree") return 0;
    if(mode=="verify"){ return verify_mode(argv[4], argc>5?atoi(argv[5]):1); }
    if(mode=="slices"){ T0=chrono::steady_clock::now(); return slices_mode(argv[4],argv[5],atof(argv[6]),argc>7?atoi(argv[7]):4, argc>8?argv[8]:string("")); }
    if(mode=="extend"){ T0=chrono::steady_clock::now(); return extend_mode(argv[4],argv[5],atof(argv[6]),argc>7?atoi(argv[7]):4); }
    if(mode=="greedy"){
        build_b2();
        limitSec=atof(argv[4]); int th=atoi(argv[5]); outprefix=argv[6];
        T0=chrono::steady_clock::now();
        vector<thread> ts; for(int t=0;t<th;t++) ts.emplace_back(greedy_worker,t,0x9E3779B97F4A7C15ULL*(t+1)+777);
        for(auto&t:ts) t.join();
        { lock_guard<mutex> lk(gmtx); if(gbest>0){ std::error_code ec; filesystem::copy_file(outprefix+"_best.txt",outprefix+"_"+to_string(gbest)+".txt",filesystem::copy_options::overwrite_existing,ec);} }
        printf("FINAL best=%d cosets code=%lld time=%.1fs\n",gbest,(long long)gbest*GS,el());
        return 0;
    }
    if(mode=="exact"){ outprefix=argc>4?argv[4]:"exact"; return exact_mode(argc>5?atoll(argv[5]):200000); }
    limitSec=atof(argv[4]); int th=atoi(argv[5]); outprefix=argv[6];
    if(argc>7 && string(argv[7])!="-"){ ifstream in(argv[7]); string line; while(getline(in,line)){ stringstream ss(line); P p; int v,c=0; while(ss>>v && c<n) p.a[c++]=v; if(c==n) seedReps.push_back(p);} fprintf(stderr,"seed reps %zu\n",seedReps.size()); }
    recordK = argc>8?atoi(argv[8]):0;
    T0=chrono::steady_clock::now();
    vector<thread> ts; for(int t=0;t<th;t++) ts.emplace_back(worker,t); for(auto&t:ts) t.join();
    { lock_guard<mutex> lk(gmtx); if(gbest>recordK){ std::error_code ec; filesystem::copy_file(outprefix+"_best.txt",outprefix+"_"+to_string(gbest)+".txt",filesystem::copy_options::overwrite_existing,ec);} }
    printf("FINAL best=%d cosets code=%lld time=%.1fs\n",gbest,(long long)gbest*GS,el());
    return 0;
}



