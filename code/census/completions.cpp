// Completions of the histories on eight men with 248 ideals and two missing pairs.
// Usage: completions profiles.txt
// From each of the six profiles with 268 stable matchings (the first six of the catalogue) the program deletes every
// swap of the first round or of the last round (48 histories) and identifies them up to a common relabeling of men
// and women that keeps the initial assignment fixed (orbit sizes 8!/s). For one history of each orbit it tries all
// 8^4 ways of inserting the two unvisited partners into the four affected lists (men's visited partners in the order
// of the history, women's in the reverse order), counts the stable matchings of each profile by backtracking and
// keeps the profiles with exactly 248 stable matchings whose stable pairs are exactly the 62 visited pairs. It forms
// the canonical forms of the kept profiles under separate relabelings of men and women (as in catalogue.cpp) and
// compares the set of these forms with the set of forms of the catalogue profiles with 248 stable matchings and 62
// stable pairs. Output: orbits, stabilizers, kept completions and classes per orbit, totals, and the comparison.
#include <cstdio>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>
#include <set>
#include <map>
#include <cassert>
using namespace std;
typedef array<unsigned char,128> Form;
struct Prof { int ml[8][8], wl[8][8]; };
static int mr[8][8], wr[8][8];
static long long cnt; static unsigned long long pairsMask; static int mm[8]; static bool usedW[8]; static int bestRank[8];
static void rec(int k){
  if(k==8){ cnt++; for(int i=0;i<8;i++){ pairsMask|=1ULL<<(i*8+mm[i]); if(mr[i][mm[i]]<bestRank[i]) bestRank[i]=mr[i][mm[i]]; } return; }
  for(int w=0;w<8;w++){ if(usedW[w]) continue; bool ok=true;
    for(int j=0;j<k&&ok;j++){ int w2=mm[j];
      if(mr[k][w2]<mr[k][w] && wr[w2][k]<wr[w2][j]) ok=false;
      if(mr[j][w]<mr[j][w2] && wr[w][j]<wr[w][k]) ok=false; }
    if(!ok) continue; usedW[w]=true; mm[k]=w; rec(k+1); usedW[w]=false; }
}
static void countP(const Prof&q){
  for(int i=0;i<8;i++) for(int j=0;j<8;j++){ mr[i][q.ml[i][j]]=j; wr[i][q.wl[i][j]]=j; }
  cnt=0; pairsMask=0; for(int i=0;i<8;i++){bestRank[i]=99;usedW[i]=false;} rec(0);
}
static int popc64(unsigned long long x){ int c=0; while(x){x&=x-1;c++;} return c; }
static vector<array<int,8>> perms;
// canonical form under separate relabelings; the man-optimal matching fixes the women's relabeling
static Form canon(const Prof&q){
  countP(q); int inv[8]; for(int i=0;i<8;i++){ inv[q.ml[i][bestRank[i]]]=i; }
  Form best; best.fill(255);
  for(auto&sg:perms){ int tau[8],sinv[8],tinv[8]; for(int w=0;w<8;w++) tau[w]=sg[inv[w]];
    for(int i=0;i<8;i++){sinv[sg[i]]=i;tinv[tau[i]]=i;}
    Form F; for(int a=0;a<8;a++){int m=sinv[a]; for(int j=0;j<8;j++) F[a*8+j]=(unsigned char)tau[q.ml[m][j]];}
    for(int b=0;b<8;b++){int w=tinv[b]; for(int j=0;j<8;j++) F[64+b*8+j]=(unsigned char)sg[q.wl[w][j]];}
    if(memcmp(F.data(),best.data(),128)<0) best=F; }
  return best;
}
// canonical form of a history given by its successive assignments, under a common relabeling of men and women
// that keeps the initial assignment fixed; s = order of the stabilizer
static vector<unsigned char> histForm(const vector<array<int,8>>& M, long long* stab){
  int inv0[8]; for(int i=0;i<8;i++) inv0[M[0][i]]=i;
  vector<unsigned char> best; long long s=0;
  for(auto&sg:perms){ int tau[8]; for(int w=0;w<8;w++) tau[w]=sg[inv0[w]];
    int sinv[8]; for(int i=0;i<8;i++) sinv[sg[i]]=i;
    vector<unsigned char> F; for(auto&X:M) for(int a=0;a<8;a++) F.push_back((unsigned char)tau[X[sinv[a]]]);
    if(best.empty()||F<best){best=F;s=1;} else if(F==best) s++; }
  *stab=s; return best;
}
int main(int argc,char**argv){
  if(argc<2){ printf("usage: completions profiles.txt\n"); return 1; }
  array<int,8> p; for(int i=0;i<8;i++)p[i]=i; do perms.push_back(p); while(next_permutation(p.begin(),p.end()));
  FILE*f=fopen(argv[1],"r"); if(!f){ printf("cannot open profiles\n"); return 1; }
  vector<Prof> top, cat62; int id,c;
  while(fscanf(f,"%d %d",&id,&c)==2){ Prof q; for(int i=0;i<8;i++)for(int j=0;j<8;j++) if(fscanf(f,"%d",&q.ml[i][j])!=1) return 2;
    for(int i=0;i<8;i++)for(int j=0;j<8;j++) if(fscanf(f,"%d",&q.wl[i][j])!=1) return 2;
    if(c==268) top.push_back(q);
    if(c==248){ countP(q); assert(cnt==248); if(popc64(pairsMask)==62) cat62.push_back(q); } }
  fclose(f);
  printf("catalogue: %zu profiles with 268, %zu profiles with 248 and 62 stable pairs\n",top.size(),cat62.size());
  assert(top.size()==6);
  map<vector<unsigned char>,pair<vector<array<int,8>>,long long>> hist;
  int made=0;
  for(auto&q:top){
    vector<array<int,8>> M(8); for(int t=0;t<8;t++) for(int i=0;i<8;i++) M[t][i]=q.ml[i][t];
    for(int t=0;t<8;t++){ int s=0; for(int i=0;i<8;i++) s|=1<<M[t][i]; assert(s==255); }
    for(int end=0;end<2;end++){
      int ta= end==0?0:6, tb= end==0?1:7;          // the swaps of round tb lead from M[ta] to M[tb]
      for(int a=0;a<8;a++){ int b=-1; for(int x=0;x<8;x++) if(x!=a && M[tb][a]==M[ta][x]) b=x;
        assert(b>=0); if(b<a) continue; assert(M[tb][b]==M[ta][a]);
        vector<array<int,8>> H;
        if(end==1){ for(int t=0;t<7;t++) H.push_back(M[t]); array<int,8> X=M[7]; X[a]=M[6][a]; X[b]=M[6][b]; H.push_back(X); }
        else{
          // the history starts just after the deleted swap: a and b hold each other's initial women; then the
          // other three swaps of round 1 and rounds 2 to 7 act as the same exchanges of positions
          array<int,8> cur=M[0]; swap(cur[a],cur[b]); H.push_back(cur);
          for(int t=1;t<8;t++){
            array<int,8> nx; for(int i=0;i<8;i++){ int from=-1; for(int x=0;x<8;x++) if(M[t-1][x]==M[t][i]) from=x; nx[i]=cur[from]; }
            if(t==1){ nx[a]=cur[a]; nx[b]=cur[b]; }
            cur=nx; H.push_back(cur);
          }
        }
        made++;
        long long st; auto key=histForm(H,&st);
        if(!hist.count(key)) hist[key]={H,st};
      }
    }
  }
  printf("deletion histories %d, orbits %zu\n",made,hist.size());
  long long totNorm=0; for(auto&kv:hist) totNorm+=40320/kv.second.second;
  printf("normalized deletion histories %lld\n",totNorm);
  set<Form> classes; long long totalProfiles=0; int orbit=0;
  for(auto&kv:hist){
    auto&H=kv.second.first;
    int mv[8][8],mn[8]={0},wv[8][8],wn[8]={0}; unsigned long long vis=0;
    for(auto&X:H) for(int i=0;i<8;i++){ int w=X[i]; if(!(vis>>(i*8+w)&1)){ vis|=1ULL<<(i*8+w); mv[i][mn[i]++]=w; wv[w][wn[w]++]=i; } }
    vector<int> mmiss,wmiss; for(int i=0;i<8;i++){ if(mn[i]<8) mmiss.push_back(i); if(wn[i]<8) wmiss.push_back(i);}
    assert(popc64(vis)==62 && mmiss.size()==2 && wmiss.size()==2);
    int ok=0; long long stab=kv.second.second; set<Form> mine;
    for(int code=0;code<4096;code++){
      int pos[4]={code&7,(code>>3)&7,(code>>6)&7,(code>>9)&7};
      Prof q;
      for(int i=0;i<8;i++){ vector<int> L(mv[i],mv[i]+mn[i]);
        if(mn[i]<8){ int k=mmiss[0]==i?0:1; int miss=-1; for(int w=0;w<8;w++) if(!(vis>>(i*8+w)&1)) miss=w; L.insert(L.begin()+pos[k],miss);}
        for(int j=0;j<8;j++) q.ml[i][j]=L[j]; }
      for(int w=0;w<8;w++){ vector<int> L(wv[w],wv[w]+wn[w]); reverse(L.begin(),L.end());
        if(wn[w]<8){ int k=wmiss[0]==w?2:3; int miss=-1; for(int i=0;i<8;i++) if(!(vis>>(i*8+w)&1)) miss=i; L.insert(L.begin()+pos[k],miss);}
        for(int j=0;j<8;j++) q.wl[w][j]=L[j]; }
      countP(q);
      if(cnt==248 && pairsMask==vis){ ok++; Form F=canon(q); mine.insert(F); classes.insert(F); }
    }
    totalProfiles+=(long long)ok*(40320/stab);
    printf("orbit %d: stabilizer %lld, kept completions %d of 4096, classes %zu\n",++orbit,stab,ok,mine.size());
  }
  set<Form> catForms; for(auto&q:cat62) catForms.insert(canon(q));
  printf("classes %zu, normalized profiles %lld, labeled profiles %lld\n",classes.size(),totalProfiles,totalProfiles*40320LL);
  printf("catalogue classes with 248 and 62 stable pairs %zu, equal to the classes of the completions: %s\n",catForms.size(),catForms==classes?"yes":"no");
  assert(catForms==classes);
  printf("completions verified\n");
  return 0;
}
