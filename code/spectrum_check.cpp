// spectrum_check.cpp: all genuine histories of cost 56 (or of the cost given as optional fourth argument, e.g. 55) on eight men with J >= THRESH (default 249), written separately from high.cpp.
//
// Notation. For a word P, a filter is an up-closed set of events; E_P(D) = number of filters whose
// support lies inside D (D a set of men).  If P is extended by a layer L (pairwise disjoint events
// placed on top), then
//      E_{PL}(D) = sum over Y subset of {e in L : e inside D} of E_P(D minus supp(L_D \ Y)),
// where L_D = events of L inside D (an event of L not inside D can be neither in Y nor met by the
// old filter).  The map is linear with nonnegative coefficients, so upper bounds propagate.
// J(P) = E_P(all men).
//
// Key of a prefix: men grouped into blocks by their latest event (unused men form one block),
// block type (in the last Foata layer / older / unused), and for every support S with |S|<=4
// the number a(S) of filters with support S and the maximum cost c(S) of such a filter.
// Supports are unions of blocks, so E(D) for |D|<=4 is determined by the key, and E(D) equals
// E(largest union of blocks inside D).
// Necessary conditions for genuine words (Lemma 4 type): a filter on p men has cost <= p(p-1),
// and a filter on three men has at most two events.  A new filter is F u Y with Y a set of events
// of L containing all events of L that meet supp(F).
//
// Phase A: key graph with canonical layers (Foata: every event of the new layer meets the last
// layer; within-block symmetric choices made canonically).
// Phase B: forward envelopes: for each key and cost t, an upper bound on E(D), |D|>=5, over all
// words reaching the key at cost t.
// Phase C: backward refinement from every key at cost 56 whose envelope allows J >= THRESH:
// replay the fixed suffix from each predecessor envelope, intersect with stored envelopes,
// discard when the bound on J falls below THRESH; at the root the replay is exact.
// Phase D: for each surviving root path, the word in one labeling; realizability (genuineness
// up to the free assignment of the outgoing partners of each event to its men and the cycle
// direction); exact recount by an independent ideal count.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <array>
#include <map>
#include <set>
#include <chrono>
#include <functional>
#include <intrin.h>
using namespace std;
#define CHECK(x) do{ if(!(x)){ fprintf(stderr,"CHECK failed line %d: %s\n",__LINE__,#x); exit(3);} }while(0)
static inline int pc(unsigned x){ return (int)__popcnt(x); }
static inline int lowbit(unsigned x){ unsigned long i; _BitScanForward(&i,x); return (int)i; }
static int THRESH = 249; static int TT = 56;   // terminal cost; optional fourth argument

struct Row { uint8_t S, a, c; };
struct LKey { int nb; uint8_t bm[9], bt[9]; vector<Row> rows; };
static int evcount(int s, int c){ if(s==0) return 0; if(s==2) return 1; if(s==3) return c==3?1:2; return 99; }

// canonical form; perm[m] = new label of man m
static string canonKey(const LKey& k, int* permOut){
  int nb=k.nb;
  vector<vector<uint32_t>> inv(nb);
  for(int i=0;i<nb;i++){
    vector<uint32_t> r;
    for(auto&w:k.rows){ if((w.S & k.bm[i])==k.bm[i]) r.push_back((pc(w.S)<<16)|(w.a<<8)|w.c); else CHECK((w.S & k.bm[i])==0); }
    sort(r.begin(),r.end());
    inv[i].push_back(k.bt[i]); inv[i].push_back(pc(k.bm[i])); inv[i].insert(inv[i].end(),r.begin(),r.end());
  }
  vector<int> ord(nb); for(int i=0;i<nb;i++) ord[i]=i;
  sort(ord.begin(),ord.end(),[&](int x,int y){return inv[x]<inv[y];});
  vector<pair<int,int>> cls;
  for(int i=0;i<nb;){int j=i+1; while(j<nb && inv[ord[j]]==inv[ord[i]]) j++; cls.push_back({i,j}); i=j;}
  string best; bool have=false; vector<int> bestOrd;
  vector<int> cur=ord;
  for(auto&c:cls) sort(cur.begin()+c.first,cur.begin()+c.second);
  vector<array<int,3>> rr; rr.reserve(k.rows.size());
  while(true){
    string s; s.push_back((char)nb);
    for(int p=0;p<nb;p++){ s.push_back((char)k.bt[cur[p]]); s.push_back((char)pc(k.bm[cur[p]])); }
    rr.clear();
    for(auto&w:k.rows){ int nbm=0; for(int p=0;p<nb;p++) if((w.S & k.bm[cur[p]])) nbm|=1<<p; rr.push_back({nbm,w.a,w.c}); }
    sort(rr.begin(),rr.end());
    for(auto&x:rr){ s.push_back((char)(x[0]&255)); s.push_back((char)(x[0]>>8)); s.push_back((char)x[1]); s.push_back((char)x[2]); }
    if(!have || s<best){best=s;have=true;bestOrd=cur;}
    int ci=(int)cls.size()-1;
    for(;ci>=0;ci--){ auto&c=cls[ci]; if(next_permutation(cur.begin()+c.first,cur.begin()+c.second)) break; }
    if(ci<0) break;
  }
  if(permOut){ int at=0; for(int p=0;p<nb;p++){ int b=bestOrd[p]; for(int j=0;j<8;j++) if(k.bm[b]>>j&1) permOut[j]=at++; } CHECK(at==8); }
  return best;
}
static LKey decodeKey(const string& s){
  LKey k; k.nb=(uint8_t)s[0]; int at=0;
  for(int p=0;p<k.nb;p++){ k.bt[p]=(uint8_t)s[1+2*p]; int sz=(uint8_t)s[2+2*p]; k.bm[p]=(uint8_t)(((1<<sz)-1)<<at); at+=sz; }
  CHECK(at==8);
  for(size_t i=1+2*k.nb;i<s.size();i+=4){
    int nbm=(uint8_t)s[i]|((uint8_t)s[i+1]<<8); int S=0; for(int p=0;p<k.nb;p++) if(nbm>>p&1) S|=k.bm[p];
    k.rows.push_back({(uint8_t)S,(uint8_t)s[i+2],(uint8_t)s[i+3]});
  }
  return k;
}
static bool applyKeyLayer(const LKey& k, const vector<int>& ev, LKey& out){
  int ne=(int)ev.size(); int used=0; for(int e:ev) used|=e;
  int acc[256]; int cm[256]; bool seenS[256]; memset(seenS,0,sizeof seenS);
  vector<int> touched;
  for(auto&w:k.rows){
    int forced=0, opt=0;
    for(int i=0;i<ne;i++){ if(ev[i]&w.S) forced|=1<<i; else opt|=1<<i; }
    for(int sub=opt;;sub=(sub-1)&opt){
      int Y=forced|sub; int S2=w.S, cy=0, ny=0;
      for(int i=0;i<ne;i++) if(Y>>i&1){ S2|=ev[i]; cy+=pc(ev[i]); ny++; }
      int p=pc(S2), cost=w.c+cy;
      if(cost>p*(p-1)) return false;
      if(p==3 && evcount(pc(w.S),w.c)+ny>2) return false;
      if(p<=4){ if(!seenS[S2]){seenS[S2]=true; touched.push_back(S2); acc[S2]=0; cm[S2]=0;} acc[S2]+=w.a; cm[S2]=max(cm[S2],cost); }
      if(!sub) break;
    }
  }
  out.nb=0;
  for(int e:ev){ out.bm[out.nb]=(uint8_t)e; out.bt[out.nb]=0; out.nb++; }
  for(int i=0;i<k.nb;i++){ int r=k.bm[i]&~used; if(r){ out.bm[out.nb]=(uint8_t)r; out.bt[out.nb]=(k.bt[i]==2?2:1); out.nb++; } }
  out.rows.clear();
  sort(touched.begin(),touched.end());
  for(int S:touched){ CHECK(acc[S]<256); out.rows.push_back({(uint8_t)S,(uint8_t)acc[S],(uint8_t)cm[S]}); }
  return true;
}

// ---------------------------------------------------------------- phase A
struct Edge { int src, dst; uint8_t u; uint8_t ne; uint8_t ev[4]; uint8_t perm[8]; };
static unordered_map<string,int> keyId;
static vector<string> keyStr;
static vector<LKey> keyDec;
static vector<Edge> edges;
static vector<vector<int>> outE, inE;
static int getKey(const string& s){ auto it=keyId.find(s); if(it!=keyId.end()) return it->second; int id=(int)keyStr.size(); keyId.emplace(s,id); keyStr.push_back(s); keyDec.push_back(decodeKey(s)); return id; }

static int curSrc; static LKey gk; static int gL0; static int gblk[8];
static void genKeyLayers(int used, uint64_t lastcode, vector<int>& ev){
  if(!ev.empty()){
    LKey out;
    if(applyKeyLayer(gk,ev,out)){
      int perm[8]; string cs=canonKey(out,perm); int d=getKey(cs);
      Edge E{}; E.src=curSrc; E.dst=d; E.ne=(uint8_t)ev.size(); int u=0;
      for(size_t i=0;i<ev.size();i++){ E.ev[i]=(uint8_t)ev[i]; u+=pc(ev[i]); }
      E.u=(uint8_t)u; for(int j=0;j<8;j++) E.perm[j]=(uint8_t)perm[j];
      edges.push_back(E);
    }
  }
  for(int m=1;m<256;m++){
    if((m&used)||pc(m)<2||!(m&gL0)) continue;
    uint64_t code=0; bool bad=false;
    for(int j=0;j<8;j++) if(m>>j&1){
      code+=1ull<<(4*gblk[j]);
      if(j>0 && gblk[j-1]==gblk[j] && !((used|m)>>(j-1)&1)) {bad=true;break;}
    }
    if(bad||code<lastcode) continue;
    ev.push_back(m); genKeyLayers(used|m,code,ev); ev.pop_back();
  }
}
static int rootKey;
static void buildKeyGraph(){
  LKey root; root.nb=1; root.bm[0]=255; root.bt[0]=2; root.rows.push_back({0,1,0});
  rootKey=getKey(canonKey(root,nullptr));
  for(size_t id=0; id<keyStr.size(); id++){
    curSrc=(int)id; gk=keyDec[id];
    gL0=0; for(int i=0;i<gk.nb;i++){ if(gk.bt[i]==0) gL0|=gk.bm[i]; for(int j=0;j<8;j++) if(gk.bm[i]>>j&1) gblk[j]=i; }
    if(!gL0) gL0=255;
    vector<int> ev; genKeyLayers(0,0,ev);
  }
  outE.assign(keyStr.size(),{}); inE.assign(keyStr.size(),{});
  for(size_t i=0;i<edges.size();i++){ outE[edges[i].src].push_back((int)i); inE[edges[i].dst].push_back((int)i); }
}

// ---------------------------------------------------------------- envelopes
// E arrays: full 256 entries (uint16) in the canonical labels of a key.
using Vec = array<uint16_t,256>;
static int coreOf(const LKey& k, int D){ int z=0; for(int i=0;i<k.nb;i++) if((k.bm[i]&D)==k.bm[i]) z|=k.bm[i]; return z; }
static vector<array<uint8_t,256>> keyCore; static vector<array<uint16_t,256>> keySmall;
static void prepKeys(){
  keyCore.resize(keyStr.size()); keySmall.resize(keyStr.size());
  for(size_t id=0;id<keyStr.size();id++){
    const LKey& k=keyDec[id]; int small[256]; memset(small,0,sizeof small);
    for(auto&w:k.rows) small[w.S]+=w.a;
    for(int j=1;j<256;j<<=1) for(int D=0;D<256;D++) if(D&j) small[D]+=small[D^j];
    for(int D=0;D<256;D++){ keyCore[id][D]=(uint8_t)coreOf(k,D); CHECK(small[D]<65535); keySmall[id][D]=(uint16_t)small[D]; }
  }
}
// fill exact small entries and closure for a key
static void closeVec(int kid, Vec& v){
  const auto& core=keyCore[kid]; const auto& sm=keySmall[kid];
  for(int D=0;D<256;D++){
    int z=core[D];
    if(pc(z)<=4) v[D]=sm[z]; else v[D]=v[z];
  }
}
static int largeD[93], nLarge=0;
// apply a layer to a vector (labels of src key), producing the vector in labels of the dst key
static void applyVec(const Vec& v, const Edge& E, Vec& out){
  Vec& tmp=out;
  for(int q=0;q<nLarge;q++){
    int D=largeD[q];
    int inside[4], ni=0, bad=0;
    for(int i=0;i<E.ne;i++){ int e=E.ev[i]; if((e&D)==e) inside[ni++]=e; else if(e&D) {bad=1;break;} }
    if(bad) continue; // not a union of whole events: filled by closure in the destination key
    unsigned s=0;
    for(int h=0;h<(1<<ni);h++){ int rem=0; for(int i=0;i<ni;i++) if(h>>i&1) rem|=inside[i]; s+=v[D&~rem]; }
    CHECK(s<65535);
    int pD=0; for(int j=0;j<8;j++) if(D>>j&1) pD|=1<<E.perm[j];
    tmp[pD]=(uint16_t)s;
  }
  closeVec(E.dst,out);
}
static const int NT=57;
static vector<array<int,NT>> envIdx; // index into envStore or -1
static vector<Vec> envStore;

// ---------------------------------------------------------------- phase C
struct PathStep { int edge; };
static vector<int> pathEdges; // edges from current node to terminal, in order nearest-first
static long long visited=0, splits=0, rootsFound=0;
static int maxDepth=0;
static long long pruned=0;
static bool suffixGenuine();
struct RootPath { vector<int> edges; int J; };
static vector<RootPath> roots;
static int replay(Vec v, int fromKey, int t){ // replay pathEdges (stored in reverse: back() is first)
  (void)fromKey; (void)t;
  for(int i=(int)pathEdges.size()-1;i>=0;i--){
    const Edge& E=edges[pathEdges[i]];
    Vec w; applyVec(v,E,w);
    // intersect with stored envelope of the destination at its cost
    v=w;
  }
  return v[255];
}
// recursive search; cost of node t; node vector bound vNode (already intersected)
static vector<int> costAt;
static void search(int key, int t, const Vec& vNode){
  visited++;
  // replay suffix with intersections
  Vec v=vNode; int tt=t;
  for(int i=(int)pathEdges.size()-1;i>=0;i--){
    const Edge& E=edges[pathEdges[i]];
    Vec w; applyVec(v,E,w); tt+=E.u;
    int ix=envIdx[E.dst][tt]; CHECK(ix>=0);
    const Vec& env=envStore[ix];
    for(int D=0;D<256;D++) if(w[D]>env[D]) w[D]=env[D];
    v=w;
  }
  CHECK(tt==TT);
  if(v[255]<THRESH) return;
  if(!pathEdges.empty() && !suffixGenuine()){ pruned++; return; }
  if(t==0){ CHECK(key==rootKey); RootPath r; for(int i=(int)pathEdges.size()-1;i>=0;i--) r.edges.push_back(pathEdges[i]); r.J=v[255]; roots.push_back(r); rootsFound++; return; }
  splits++; maxDepth=max(maxDepth,(int)pathEdges.size()+1);
  for(int ei:inE[key]){
    const Edge& E=edges[ei]; int t0=t-E.u; if(t0<0) continue;
    int ix=envIdx[E.src][t0]; if(ix<0) continue;
    pathEdges.push_back(ei);
    search(E.src,t0,envStore[ix]);
    pathEdges.pop_back();
  }
}

// ---------------------------------------------------------------- phase D
static long long realSteps=0;
static vector<vector<int>> wordOf(const RootPath& r){ // events as man lists (supports) in root labels
  int toOrig[8]; for(int j=0;j<8;j++) toOrig[j]=j; // current canonical label -> root label
  vector<vector<int>> word;
  for(int ei:r.edges){
    const Edge& E=edges[ei];
    for(int i=0;i<E.ne;i++){ vector<int> ev; for(int j=0;j<8;j++) if(E.ev[i]>>j&1) ev.push_back(toOrig[j]); word.push_back(ev); }
    int nt[8]; for(int j=0;j<8;j++) nt[E.perm[j]]=toOrig[j];
    memcpy(toOrig,nt,sizeof nt);
  }
  return word;
}
// exact ideal count by J(S) = J(S - up(e)) + J(S - down(e)), memoized
static long long idealCount(const vector<vector<int>>& word){
  int E=(int)word.size(); CHECK(E<=30);
  vector<uint32_t> below(E,0), above(E,0);
  vector<int> sup(E,0); for(int i=0;i<E;i++) for(int m:word[i]) sup[i]|=1<<m;
  for(int j=0;j<E;j++) for(int i=0;i<j;i++) if(sup[i]&sup[j]) below[j]|=1u<<i|below[i];
  for(int j=0;j<E;j++) for(int i=0;i<E;i++) if(below[j]>>i&1) above[i]|=1u<<j;
  unordered_map<uint32_t,long long> memo;
  function<long long(uint32_t)> J=[&](uint32_t S)->long long{
    if(!S) return 1; auto it=memo.find(S); if(it!=memo.end()) return it->second;
    int e=lowbit(S); uint32_t up=(above[e]|1u<<e)&S, dn=(below[e]|1u<<e)&S;
    long long r=J(S&~up)+J(S&~dn); memo[S]=r; return r; };
  return J(E==32?0xffffffffu:((1u<<E)-1));
}
// realizability with free cycle direction and free assignment of outgoing records to the men of each event
struct Rec { uint8_t man, partner, seen; };
struct SK { uint64_t a,b; bool operator==(const SK&o)const{return a==o.a&&b==o.b;} };
struct SKH { size_t operator()(const SK&k)const{ return (size_t)(k.a*0x9e3779b97f4a7c15ull ^ (k.b+0x632be59bd9b4e019ull)); } };
static bool realizable(const vector<vector<int>>& word, vector<vector<int>>& chosen){
  vector<unordered_set<SK,SKH>> vis(word.size()+1);
  vector<vector<int>> cur;
  function<bool(int,array<Rec,8>)> go=[&](int at, array<Rec,8> st)->bool{
    realSteps++;
    if(at==(int)word.size()){ chosen=cur; return true; }
    SK key{0,0}; for(int m=0;m<8;m++){ key.a=key.a*8+st[m].partner; key.b=key.b*256+st[m].seen; }
    if(!vis[at].insert(key).second) return false;   // failure from this state is already known
    const vector<int>& ev=word[at]; int p=(int)ev.size();
    vector<int> rest(ev.begin()+1,ev.end()); sort(rest.begin(),rest.end());
    do{
      vector<int> cyc; cyc.push_back(ev[0]); cyc.insert(cyc.end(),rest.begin(),rest.end());
      // the man at position cyc[i] receives the partner of the man at position cyc[i+1]
      Rec out[8]; bool ok=true; vector<int> menCyc;
      for(int i=0;i<p;i++){ int m=cyc[i], h2=cyc[(i+1)%p]; int w=st[h2].partner; if(st[m].seen>>w&1){ok=false;break;}
        out[i]={st[m].man,(uint8_t)w,(uint8_t)(st[m].seen|1<<w)}; menCyc.push_back(st[m].man); }
      if(!ok) continue;
      vector<int> idx(p); for(int i=0;i<p;i++) idx[i]=i;
      do{
        array<Rec,8> ns=st;
        for(int i=0;i<p;i++) ns[cyc[i]]=out[idx[i]];
        cur.push_back(menCyc);
        if(go(at+1,ns)) return true;
        cur.pop_back();
      }while(next_permutation(idx.begin(),idx.end()));
    }while(next_permutation(rest.begin(),rest.end()));
    return false;
  };
  array<Rec,8> st; for(int m=0;m<8;m++) st[m]={(uint8_t)m,(uint8_t)m,(uint8_t)(1<<m)};
  return go(0,st);
}

// necessary condition: the suffix (pathEdges, from the current key to the end) is realizable from
// the identity state, with the labels of the current key; women relabeled so that partners are the identity
static bool suffixGenuine(){
  RootPath r; for(int i=(int)pathEdges.size()-1;i>=0;i--) r.edges.push_back(pathEdges[i]);
  auto w=wordOf(r); vector<vector<int>> ch; return realizable(w,ch);
}
static int SHARD=0, NSHARD=1;
int main(int argc,char**argv){
  if(argc>1) THRESH=atoi(argv[1]);
  if(argc>3){ SHARD=atoi(argv[2]); NSHARD=atoi(argv[3]); }
  if(argc>4) TT=atoi(argv[4]);
  auto T0=chrono::steady_clock::now();
  auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-T0).count();};
  buildKeyGraph();
  printf("keys %zu edges %zu  (%.0fs)\n",keyStr.size(),edges.size(),el()); fflush(stdout);
  prepKeys(); for(int D=0;D<256;D++) if(pc(D)>=5) largeD[nLarge++]=D; CHECK(nLarge==93);
  // phase B
  envIdx.assign(keyStr.size(),array<int,NT>()); for(auto&a:envIdx) a.fill(-1);
  { Vec r; r.fill(1); closeVec(rootKey,r); for(int D=0;D<256;D++) CHECK(r[D]==1); envIdx[rootKey][0]=0; envStore.push_back(r); }
  int maxJ[NT]; long long nodes[NT];
  for(int t=0;t<NT;t++){
    maxJ[t]=0; nodes[t]=0;
    for(size_t k=0;k<keyStr.size();k++){
      int ix=envIdx[k][t]; if(ix<0) continue;
      nodes[t]++;
      Vec v=envStore[ix]; maxJ[t]=max(maxJ[t],(int)v[255]);
      if(t==NT-1) continue;
      for(int ei:outE[k]){
        const Edge& E=edges[ei]; int t2=t+E.u; if(t2>56) continue;
        Vec w; applyVec(v,E,w);
        int& jx=envIdx[E.dst][t2];
        if(jx<0){ jx=(int)envStore.size(); envStore.push_back(w); }
        else { Vec& z=envStore[jx]; for(int D=0;D<256;D++) if(w[D]>z[D]) z[D]=w[D]; }
      }
    }
    printf("cost %2d keys %6lld  bound on J %d   (%.0fs)\n",t,nodes[t],maxJ[t],el()); fflush(stdout);
  }
  // phase C
  int terminals=0;
  for(size_t k=0;k<keyStr.size();k++){
    int ix=envIdx[k][TT]; if(ix<0) continue;
    if(envStore[ix][255]<THRESH) continue;
    terminals++;
    if((terminals-1)%NSHARD!=SHARD) continue;
    search((int)k,TT,envStore[ix]);
  }
  printf("shard %d/%d pruned-nongenuine %lld\n",SHARD,NSHARD,pruned);
  printf("terminal keys with bound >= %d: %d; visited %lld, expanded %lld, root paths %lld, max depth %d (%.0fs)\n",THRESH,terminals,visited,splits,rootsFound,maxDepth,el());
  fflush(stdout);
  // phase D
  map<int,int> hist, real, swapsOnly;
  FILE* f=fopen((string(TT==56?"spectrum_check_words_":"spectrum_check_words_cost55_")+to_string(SHARD)+"_"+to_string(NSHARD)+".txt").c_str(),"w");
  for(auto&r:roots){
    auto w=wordOf(r);
    long long J=idealCount(w);
    CHECK(J==r.J);
    int cost=0; bool allSwaps=true; for(auto&e:w){ cost+=(int)e.size(); if(e.size()!=2) allSwaps=false; }
    CHECK(cost==TT);
    hist[r.J]++; if(allSwaps) swapsOnly[r.J]++;
    vector<vector<int>> ch;
    bool ok=realizable(w,ch);
    if(ok){
      real[r.J]++;
      fprintf(f,"J%d_genuine :",r.J);
      for(auto&c:ch){ fprintf(f," "); for(int x:c) fprintf(f,"%d",x);} fprintf(f,"\n");
    }
  }
  fclose(f);
  printf("value  root-paths  all-swap-paths  realizable-paths\n");
  for(auto&x:hist) printf("%d %d %d %d\n",x.first,x.second,swapsOnly[x.first],real[x.first]);
  printf("realizability steps %lld  (%.0fs)\n",realSteps,el());
  return 0;
}
