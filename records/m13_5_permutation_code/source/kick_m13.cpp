#include <bits/stdc++.h>
using namespace std;
static const int N=13, GSIZE=95040, NV=65520, WN=(NV+63)/64;
vector<array<uint8_t,N>> G;
vector<int> map5(248832,-1);
int first5[13][5], remv[13][7], remIdx[13][13];
int facts[8]={1,1,2,6,24,120,720,5040};
vector<uint64_t> adj;

void setup_tables(){
    for(int a=0;a<13;a++){ int cnt=0; for(int v=0;v<13;v++) if(v!=a){ if(cnt<5) first5[a][cnt]=v; else remv[a][cnt-5]=v; remIdx[a][v]=cnt; cnt++; } }
}
inline void decode_coset(int id, array<uint8_t,N>& y){
    int a=id/5040, rank=id%5040; int avail[7]={0,1,2,3,4,5,6}; int perm[7]; int m=7;
    for(int i=0;i<7;i++){ int f=facts[6-i]; int idx=rank/f; rank%=f; perm[i]=avail[idx]; for(int j=idx;j<m-1;j++) avail[j]=avail[j+1]; m--; }
    for(int i=0;i<5;i++) y[i]=first5[a][i]; for(int i=0;i<7;i++) y[5+i]=remv[a][perm[i]]; y[12]=a;
}
inline int rank_perm_rem(int a, const uint8_t *vals7){
    int p[7]; for(int i=0;i<7;i++) p[i]=remIdx[a][vals7[i]]; int rank=0;
    for(int i=0;i<7;i++){ int c=0; for(int j=i+1;j<7;j++) if(p[j]<p[i]) c++; rank += c*facts[6-i]; } return rank;
}
inline int canonicalize(const array<uint8_t,N>& y){
    uint8_t inv[N]; for(int i=0;i<N;i++) inv[y[i]]=i; int a=y[12];
    int p0=inv[first5[a][0]],p1=inv[first5[a][1]],p2=inv[first5[a][2]],p3=inv[first5[a][3]],p4=inv[first5[a][4]];
    int key=p0+12*(p1+12*(p2+12*(p3+12*p4))); int gid=map5[key]; if(gid<0){cerr<<"bad map\n"; exit(2);} 
    uint8_t z[7]; for(int i=0;i<7;i++) z[i]=y[G[gid][5+i]]; return a*5040+rank_perm_rem(a,z);
}
void setup_group(){
    setup_tables();
    vector<vector<int>> gv={{1,2,3,4,5,6,7,8,9,10,0,11,12},{9,4,6,7,1,8,2,3,5,0,11,10,12},{0,9,3,2,8,6,5,7,4,1,10,11,12}};
    vector<array<uint8_t,N>> gens; for(auto &v:gv){ array<uint8_t,N> p; for(int i=0;i<N;i++) p[i]=v[i]; gens.push_back(p); }
    unordered_map<string,int> idx; idx.reserve(GSIZE*2); array<uint8_t,N> idp; for(int i=0;i<N;i++) idp[i]=i; G.push_back(idp); idx[string((char*)idp.data(),N)]=0;
    for(size_t h=0;h<G.size();h++){ auto cur=G[h]; for(auto &gen:gens){ array<uint8_t,N> nx; for(int i=0;i<N;i++) nx[i]=cur[gen[i]]; string k((char*)nx.data(),N); if(idx.find(k)==idx.end()){ idx[k]=G.size(); G.push_back(nx);} } }
    if((int)G.size()!=GSIZE){cerr<<"group fail\n"; exit(1);} 
    for(int j=0;j<GSIZE;j++){ int key=G[j][0]+12*(G[j][1]+12*(G[j][2]+12*(G[j][3]+12*G[j][4]))); map5[key]=j; }
}

int main(int argc,char**argv){
    double seconds=argc>1?atof(argv[1]):120.0; unsigned long long seed=argc>2?strtoull(argv[2],0,10):12345;
    setup_group();
    adj.resize((size_t)NV*WN);
    { ifstream in("candidates/m13_5/graph.bin", ios::binary); in.read((char*)adj.data(),(size_t)NV*WN*8); if(!in){cerr<<"cannot read graph\n"; return 1;} }
    mt19937_64 rng(seed);
    vector<int> S;
    { ifstream in("candidates/m13_5/reps_145.txt"); string line; while(getline(in,line)){ if(line.empty()) continue; stringstream ss(line); array<uint8_t,N> r; int v; for(int i=0;i<N;i++){ss>>v; r[i]=v;} S.push_back(canonicalize(r)); } sort(S.begin(),S.end()); S.erase(unique(S.begin(),S.end()),S.end()); }
    cerr<<"start size "<<S.size()<<endl;
    auto isAdj=[&](int u,int v)->bool{return (adj[(size_t)u*WN+(v>>6)]>>(v&63))&1ULL;};
    for(size_t i=0;i<S.size();i++) for(size_t j=i+1;j<S.size();j++) if(isAdj(S[i],S[j])){cerr<<"initial conflict\n";return 1;}
    auto buildUon=[&](const vector<int>& vec, int skip, vector<uint64_t>& U){
        fill(U.begin(),U.end(),0);
        for(int v:vec){ if(v==skip) continue; uint64_t* row=adj.data()+(size_t)v*WN; for(int w=0;w<WN;w++) U[w]|=row[w]; }
    };
    auto complementMask=[&](const vector<uint64_t>& U, const vector<int>& clearVec, int clearExtra, vector<uint64_t>& C){
        for(int w=0;w<WN;w++) C[w]=~U[w]; if(NV%64) C[WN-1]&=(1ULL<<(NV%64))-1;
        for(int v:clearVec) C[v>>6]&=~(1ULL<<(v&63));
        if(clearExtra>=0) C[clearExtra>>6]&=~(1ULL<<(clearExtra&63));
    };
    auto count_bits=[&](const vector<uint64_t>& M)->int{int c=0;for(auto x:M)c+=__builtin_popcountll(x);return c;};
    auto first_bit=[&](const vector<uint64_t>& M)->int{for(int w=0;w<WN;w++)if(M[w])return w*64+__builtin_ctzll(M[w]);return -1;};
    auto random_bit=[&](const vector<uint64_t>& M)->int{
        long long cnt=0; for(auto x:M) cnt+=__builtin_popcountll(x); if(cnt<=0) return -1;
        long long k=rng()%cnt;
        for(int w=0;w<WN;w++){ int pc=__builtin_popcountll(M[w]); if(k>=pc){k-=pc;continue;} uint64_t x=M[w]; while(k--) x&=x-1; return w*64+__builtin_ctzll(x); }
        return -1;
    };
    vector<uint64_t> U(WN),C(WN);
    auto write_reps=[&](){
        ofstream out("candidates/m13_5/reps_kick2.txt");
        for(int v:S){ array<uint8_t,N> y; decode_coset(v,y); for(int i=0;i<N;i++) out<<(int)y[i]<<(i+1==N?'\n':' '); }
    };
    auto try_grow=[&]()->bool{
        // direct add
        buildUon(S,-1,U); complementMask(U,S,-1,C);
        if(count_bits(C)>0){ int v=first_bit(C); S.push_back(v); sort(S.begin(),S.end()); cout<<"direct add -> "<<S.size()<<endl; return true; }
        // 1->2 exchanges, randomized order
        vector<int> idxs(S.size()); iota(idxs.begin(),idxs.end(),0); shuffle(idxs.begin(),idxs.end(),rng);
        for(int idx: idxs){
            int rem=S[idx]; buildUon(S,rem,U); complementMask(U,S,rem,C); if(count_bits(C)<2) continue;
            // try random vertices from C until find pair
            int tries=0; vector<uint64_t> Cwork=C; 
            while(count_bits(Cwork)>0 && tries<2000){
                int a=random_bit(Cwork); if(a<0) break; tries++;
                uint64_t* ra=adj.data()+(size_t)a*WN; int b=-1;
                for(int w=0;w<WN;w++){ uint64_t m=C[w]&~ra[w]; if(w==(a>>6)) m&=~(1ULL<<(a&63)); if(m){b=w*64+__builtin_ctzll(m);break;} }
                if(b>=0){
                    S.erase(S.begin()+idx); S.push_back(a); S.push_back(b); sort(S.begin(),S.end());
                    cout<<"1->2 exchange -> "<<S.size()<<endl; return true;
                }
                Cwork[a>>6]&=~(1ULL<<(a&63));
            }
        }
        return false;
    };
    while(try_grow()){ write_reps(); }
    cerr<<"after deterministic growth size "<<S.size()<<endl;
    auto t0=chrono::steady_clock::now();
    long long swaps=0,kicks=0,checks=0; int since=0;
    while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<seconds){
        if(S.empty()) break;
        if(since>400 || (rng()%10)<2){
            // kick: remove k random vertices, then greedily re-add random compatible vertices
            vector<int> T=S;
            int k=2+(int)(rng()%7);
            for(int j=0;j<k && !T.empty();j++){ int idx=rng()%T.size(); T.erase(T.begin()+idx); }
            buildUon(T,-1,U); complementMask(U,T,-1,C);
            while(count_bits(C)>0){
                int v=random_bit(C); if(v<0) break;
                T.push_back(v);
                uint64_t* row=adj.data()+(size_t)v*WN;
                for(int w=0;w<WN;w++) C[w]&=~row[w];
                C[v>>6]&=~(1ULL<<(v&63));
            }
            kicks++;
            if(T.size()>=S.size()){
                bool grew=T.size()>S.size();
                S=T; sort(S.begin(),S.end());
                if(grew){ cout<<"kick grow -> "<<S.size()<<" kicks="<<kicks<<endl; write_reps(); while(try_grow()){write_reps();} }
                since=0;
            } else {
                // accept worse with small probability
                if((rng()%20)==0){ S=T; sort(S.begin(),S.end()); }
            }
            if(kicks%5==0){
                checks++;
                if(try_grow()){ cout<<"kick+exchange -> "<<S.size()<<" kicks="<<kicks<<endl; write_reps(); }
            }
        } else {
            // random 1-swap
            int idx=rng()%S.size(); int rem=S[idx];
            buildUon(S,rem,U); complementMask(U,S,rem,C);
            int cnt=count_bits(C); if(cnt==0) continue;
            int a=random_bit(C); if(a<0) continue;
            S[idx]=a; sort(S.begin(),S.end()); swaps++; since++;
            // quick direct add check
            buildUon(S,-1,U); complementMask(U,S,-1,C);
            if(count_bits(C)>0){ int v=first_bit(C); S.push_back(v); sort(S.begin(),S.end()); cout<<"swap+direct add -> "<<S.size()<<" swaps="<<swaps<<endl; write_reps(); while(try_grow()){write_reps();} since=0; continue; }
            if(swaps%20==0){
                checks++;
                if(try_grow()){ cout<<"swap+exchange -> "<<S.size()<<" swaps="<<swaps<<endl; write_reps(); since=0; }
            }
        }
    }
    cerr<<"done swaps="<<swaps<<" kicks="<<kicks<<" checks="<<checks<<" final size="<<S.size()<<endl;
    return 0;
}
