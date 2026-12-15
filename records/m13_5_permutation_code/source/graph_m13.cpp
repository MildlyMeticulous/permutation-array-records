#include <bits/stdc++.h>
using namespace std;
static const int N=13, GSIZE=95040, NV=65520, WN=(NV+63)/64;
vector<array<uint8_t,N>> G;
vector<int> map5(248832,-1);
int first5[13][5], remv[13][7], remIdx[13][13];
int facts[8]={1,1,2,6,24,120,720,5040};

void setup_tables(){
    int r=0;
    for(int a=0;a<13;a++){
        int cnt=0;
        for(int v=0;v<13;v++) if(v!=a){
            if(cnt<5) first5[a][cnt]=v; else remv[a][cnt-5]=v;
            remIdx[a][v]=cnt;
            cnt++;
        }
    }
}

inline void decode_coset(int id, array<uint8_t,N>& y){
    int a=id/5040, rank=id%5040;
    int avail[7]={0,1,2,3,4,5,6};
    int perm[7];
    int m=7;
    for(int i=0;i<7;i++){
        int f=facts[6-i];
        int idx=rank/f; rank%=f;
        perm[i]=avail[idx];
        for(int j=idx;j<m-1;j++) avail[j]=avail[j+1];
        m--;
    }
    for(int i=0;i<5;i++) y[i]=first5[a][i];
    for(int i=0;i<7;i++) y[5+i]=remv[a][perm[i]];
    y[12]=a;
}

inline int rank_perm_rem(int a, const uint8_t *vals7){
    // vals7 are actual values in remv[a]; return Lehmer rank
    int p[7];
    for(int i=0;i<7;i++) p[i]=remIdx[a][vals7[i]];
    int rank=0;
    for(int i=0;i<7;i++){
        int c=0;
        for(int j=i+1;j<7;j++) if(p[j]<p[i]) c++;
        rank += c*facts[6-i];
    }
    return rank;
}

inline int canonicalize(const array<uint8_t,N>& y){
    uint8_t inv[N];
    for(int i=0;i<N;i++) inv[y[i]]=i;
    int a=y[12];
    int p0=inv[first5[a][0]], p1=inv[first5[a][1]], p2=inv[first5[a][2]], p3=inv[first5[a][3]], p4=inv[first5[a][4]];
    int key=p0+12*(p1+12*(p2+12*(p3+12*p4)));
    int gid=map5[key];
    if(gid<0){ cerr<<"BAD MAP key\n"; exit(2); }
    uint8_t z[7];
    for(int i=0;i<7;i++) z[i]=y[G[gid][5+i]];
    return a*5040 + rank_perm_rem(a,z);
}

void gen_derangements(int k, vector<vector<int>>& out){
    vector<int> p(k); iota(p.begin(),p.end(),0);
    do{
        bool ok=true; for(int i=0;i<k;i++) if(p[i]==i){ok=false;break;}
        if(ok) out.push_back(p);
    }while(next_permutation(p.begin(),p.end()));
}

int main(int argc,char**argv){
    int nthreads=argc>1?atoi(argv[1]):8;
    setup_tables();
    // Generate G by BFS right multiplication
    vector<vector<int>> gv={{1,2,3,4,5,6,7,8,9,10,0,11,12},{9,4,6,7,1,8,2,3,5,0,11,10,12},{0,9,3,2,8,6,5,7,4,1,10,11,12}};
    vector<array<uint8_t,N>> gens;
    for(auto &v:gv){ array<uint8_t,N> p; for(int i=0;i<N;i++) p[i]=v[i]; gens.push_back(p);}
    unordered_map<string,int> idx; idx.reserve(GSIZE*2);
    array<uint8_t,N> idp; for(int i=0;i<N;i++) idp[i]=i;
    G.push_back(idp); idx[string((char*)idp.data(),N)]=0;
    for(size_t h=0;h<G.size();h++){
        auto cur=G[h];
        for(auto &gen:gens){
            array<uint8_t,N> nx; for(int i=0;i<N;i++) nx[i]=cur[gen[i]];
            string k((char*)nx.data(),N);
            if(idx.find(k)==idx.end()){ idx[k]=G.size(); G.push_back(nx); }
        }
    }
    cout<<"|G|="<<G.size()<<endl;
    if((int)G.size()!=GSIZE) return 1;
    for(int j=0;j<GSIZE;j++){
        int key=G[j][0]+12*(G[j][1]+12*(G[j][2]+12*(G[j][3]+12*G[j][4])));
        if(map5[key]!=-1){ cerr<<"dup map5\n"; return 1; }
        map5[key]=j;
    }
    cout<<"map5 filled"<<endl;
    // Verify decode/canonicalize roundtrip on all vertices
    for(int v=0;v<NV;v++){
        array<uint8_t,N> y; decode_coset(v,y);
        int w=canonicalize(y);
        if(w!=v){ cerr<<"roundtrip fail "<<v<<" -> "<<w<<"\n"; return 1; }
    }
    cout<<"roundtrip ok"<<endl;
    // Generate H
    vector<array<uint8_t,N>> H;
    {
        array<uint8_t,N> h; for(int i=0;i<N;i++) h[i]=i; H.push_back(h);
        for(int k=2;k<=4;k++){
            vector<int> comb(k); iota(comb.begin(),comb.end(),0);
            vector<vector<int>> ders; gen_derangements(k,ders);
            while(true){
                for(auto &der:ders){
                    array<uint8_t,N> hh; for(int i=0;i<N;i++) hh[i]=i;
                    for(int t=0;t<k;t++) hh[comb[t]]=comb[der[t]];
                    H.push_back(hh);
                }
                int pos=k-1;
                while(pos>=0 && comb[pos]==N-k+pos) pos--;
                if(pos<0) break;
                comb[pos]++;
                for(int j=pos+1;j<k;j++) comb[j]=comb[j-1]+1;
            }
        }
    }
    cout<<"|H|="<<H.size()<<endl;
    if((int)H.size()!=7086) return 1;
    // Build adjacency rows
    vector<uint64_t> adj((size_t)NV*WN,0);
    atomic<int> done(0);
    auto t0=chrono::steady_clock::now();
    auto worker=[&](int tid){
        array<uint8_t,N> x,y;
        for(int v=tid; v<NV; v+=nthreads){
            decode_coset(v,x);
            uint64_t* row=adj.data()+(size_t)v*WN;
            for(const auto &h: H){
                for(int i=0;i<N;i++) y[i]=x[h[i]];
                int u=canonicalize(y);
                if(u!=v) row[u>>6] |= 1ULL<<(u&63);
            }
            int d=done.fetch_add(1);
            if((d+1)%4096==0){
                double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
                cerr<<"built "<<d+1<<" / "<<NV<<" time "<<sec<<"s\n";
            }
        }
    };
    vector<thread> ths; for(int t=0;t<nthreads;t++) ths.emplace_back(worker,t);
    for(auto &th:ths) th.join();
    cout<<"graph built in "<<chrono::duration<double>(chrono::steady_clock::now()-t0).count()<<"s\n";
    // quick degree check all rows and sample symmetry
    long long sumdeg=0; int mindeg=INT_MAX,maxdeg=0;
    for(int v=0;v<NV;v++){
        uint64_t* row=adj.data()+(size_t)v*WN; int d=0;
        for(int w=0;w<WN;w++) d+=__builtin_popcountll(row[w]);
        if(v==0){ for(int u=0;u<NV;u++) if((row[u>>6]>>(u&63))&1){ uint64_t* r2=adj.data()+(size_t)u*WN; if(!((r2[v>>6]>>(v&63))&1)){cerr<<"asym at "<<u<<endl; return 1;} } }
        sumdeg+=d; mindeg=min(mindeg,d); maxdeg=max(maxdeg,d);
    }
    cout<<"degrees min="<<mindeg<<" max="<<maxdeg<<" avg="<<(double)sumdeg/NV<<endl;
    // Save graph to file for reuse? optional if arg
    if(argc>2 && string(argv[2])=="save"){
        ofstream out("candidates/m13_5/graph.bin", ios::binary);
        out.write((char*)adj.data(), (size_t)NV*WN*8);
        cout<<"saved graph\n";
    }
    // Load initial reps
    string infile="candidates/m13_5/reps_114.txt";
    ifstream in(infile); string line; vector<array<uint8_t,N>> reps;
    while(getline(in,line)){ if(line.empty()) continue; stringstream ss(line); array<uint8_t,N> r; int v; for(int i=0;i<N;i++){ss>>v; r[i]=v;} reps.push_back(r); }
    vector<int> S;
    for(auto &r:reps){ int idv=canonicalize(r); S.push_back(idv); }
    sort(S.begin(),S.end()); if(unique(S.begin(),S.end())!=S.end()){ cerr<<"duplicate initial cosets\n"; return 1; }
    cout<<"initial cosets "<<S.size()<<endl;
    auto isAdj=[&](int u,int v)->bool{ return (adj[(size_t)u*WN+(v>>6)]>>(v&63))&1ULL; };
    for(size_t i=0;i<S.size();i++) for(size_t j=i+1;j<S.size();j++) if(isAdj(S[i],S[j])){ cerr<<"initial conflict\n"; return 1; }
    cout<<"initial independent verified"<<endl;

    auto build_union=[&](const vector<int>& vec)->vector<uint64_t>{
        vector<uint64_t> U(WN,0);
        for(int v:vec){ uint64_t* row=adj.data()+(size_t)v*WN; for(int w=0;w<WN;w++) U[w]|=row[w]; }
        return U;
    };
    auto setbit_clear=[&](vector<uint64_t>& M,const vector<int>& vec){ for(int v:vec) M[v>>6]&=~(1ULL<<(v&63)); };
    auto count_bits=[&](const vector<uint64_t>& M)->int{ int c=0; for(auto x:M) c+=__builtin_popcountll(x); return c; };
    auto first_bit=[&](const vector<uint64_t>& M)->int{ for(int w=0;w<WN;w++) if(M[w]) return w*64+__builtin_ctzll(M[w]); return -1; };
    auto last_bits=[&](const vector<uint64_t>& M, int k)->vector<int>{ vector<int> out; for(int w=0;w<WN && (int)out.size()<k;w++){ uint64_t x=M[w]; while(x && (int)out.size()<k){ int b=__builtin_ctzll(x); out.push_back(w*64+b); x&=x-1; } } return out; };

    int target=200;
    while((int)S.size()<target){
        vector<uint64_t> U=build_union(S);
        vector<uint64_t> C(WN); for(int w=0;w<WN;w++) C[w]=~U[w]; // masked later by WN last bits? high bits beyond NV may appear; clear bits >=NV
        if(NV%64) C[WN-1] &= (1ULL<<(NV%64))-1;
        setbit_clear(C,S);
        int cnt=count_bits(C);
        cout<<"size "<<S.size()<<" direct candidates "<<cnt<<endl;
        if(cnt>0){ int v=first_bit(C); S.push_back(v); sort(S.begin(),S.end()); continue; }
        // 1 -> 2 exchange
        bool improved=false;
        for(size_t idx=0; idx<S.size() && !improved; idx++){
            vector<int> others; others.reserve(S.size()-1);
            for(size_t j=0;j<S.size();j++) if(j!=idx) others.push_back(S[j]);
            vector<uint64_t> Uo=build_union(others);
            vector<uint64_t> Cv(WN); for(int w=0;w<WN;w++) Cv[w]=~Uo[w];
            if(NV%64) Cv[WN-1] &= (1ULL<<(NV%64))-1;
            setbit_clear(Cv,others);
            // remove initial removed v too if present
            Cv[S[idx]>>6]&=~(1ULL<<(S[idx]&63));
            int cc=count_bits(Cv);
            if(cc==0) continue;
            // find pair a,b in Cv nonadjacent
            vector<int> verts=last_bits(Cv, min(cc, 5000));
            for(int a: verts){
                uint64_t* rowa=adj.data()+(size_t)a*WN;
                int b=-1;
                for(int w=0;w<WN;w++){
                    uint64_t m=Cv[w] & ~rowa[w];
                    if(w==(a>>6)) m &= ~(1ULL<<(a&63));
                    if(m){ b=w*64+__builtin_ctzll(m); break; }
                }
                if(b!=-1){
                    vector<int> Snew=others; Snew.push_back(a); Snew.push_back(b); sort(Snew.begin(),Snew.end());
                    S=Snew; improved=true;
                    cout<<"1->2 exchange: removed "<<S[0]<<" (idx "<<idx<<") added "<<a<<","<<b<<" -> size "<<S.size()<<endl;
                    break;
                }
            }
            if(improved) break;
        }
        if(improved) continue;
        cout<<"no 1->2 exchange found; trying 2->3\n";
        for(size_t i=0;i<S.size() && !improved;i++) for(size_t j=i+1;j<S.size() && !improved;j++){
            vector<int> others; others.reserve(S.size()-2);
            for(size_t k=0;k<S.size();k++) if(k!=i && k!=j) others.push_back(S[k]);
            vector<uint64_t> Uo=build_union(others);
            vector<uint64_t> Cv(WN); for(int w=0;w<WN;w++) Cv[w]=~Uo[w];
            if(NV%64) Cv[WN-1] &= (1ULL<<(NV%64))-1;
            setbit_clear(Cv,others); Cv[S[i]>>6]&=~(1ULL<<(S[i]&63)); Cv[S[j]>>6]&=~(1ULL<<(S[j]&63));
            if(count_bits(Cv)<3) continue;
            vector<int> verts=last_bits(Cv, min(count_bits(Cv), 1500));
            for(int a: verts){
                uint64_t* ra=adj.data()+(size_t)a*WN;
                vector<uint64_t> C2(WN); for(int w=0;w<WN;w++) C2[w]=Cv[w] & ~ra[w]; C2[a>>6]&=~(1ULL<<(a&63));
                if(count_bits(C2)<2) continue;
                vector<int> v2=last_bits(C2, min(count_bits(C2), 1500));
                for(int b: v2){
                    uint64_t* rb=adj.data()+(size_t)b*WN;
                    int c=-1;
                    for(int w=0;w<WN;w++){ uint64_t m=C2[w] & ~rb[w]; if(w==(b>>6)) m &= ~(1ULL<<(b&63)); if(m){c=w*64+__builtin_ctzll(m); break;} }
                    if(c!=-1){
                        // ensure c in C2 implicitly yes
                        vector<int> Snew=others; Snew.push_back(a); Snew.push_back(b); Snew.push_back(c); sort(Snew.begin(),Snew.end());
                        S=Snew; improved=true;
                        cout<<"2->3 exchange added "<<a<<","<<b<<","<<c<<" -> size "<<S.size()<<endl;
                        break;
                    }
                }
                if(improved) break;
            }
        }
        if(!improved){ cout<<"STUCK at size "<<S.size()<<endl; break; }
    }
    // Output selected canonical reps
    ofstream out("candidates/m13_5/reps_found.txt");
    for(int v:S){ array<uint8_t,N> y; decode_coset(v,y); for(int i=0;i<N;i++) out<<(int)y[i]<<(i+1==N?'\n':' '); }
    cout<<"wrote size "<<S.size()<<" reps; permutation code size "<<(long long)S.size()*GSIZE<<endl;
    return 0;
}
