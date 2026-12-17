// Check of the catalogue of all complete strict profiles on eight couples with at least 248 stable
// matchings, one representative per class under separate relabelings of men and women.
// Usage: catalogue profiles.txt catalogue.csv
// profiles.txt: for each profile its number, its claimed number of stable matchings, the eight men's lists and
// the eight women's lists (0-based, best first). catalogue.csv: one row per profile.
// For every profile the program checks that the lists are permutations, counts the stable matchings by
// backtracking from the definition of stability, forms the union of the stable pairs, and computes a canonical
// form under separate relabelings: the man-optimal matching fixes the women's relabeling once the men's
// relabeling is chosen, so the minimum is taken over the 8! relabelings of the men, and the number s of
// relabelings attaining it is the order of the stabilizer. The class then has 8!/s normalized profiles (man-optimal
// matching the identity) and (8!)^2/s labeled profiles. It compares the count, the number of stable pairs and both
// class sizes with the csv row, checks that the canonical forms are pairwise distinct, and prints the totals.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>
#include <string>
#include <map>
#include <set>
#include <cassert>
using namespace std;
typedef array<unsigned char,128> Form;
struct Prof { int id, claim; int ml[8][8], wl[8][8]; };
static int mr[8][8], wr[8][8];
static long long cnt; static unsigned long long pairsMask; static int mm[8];
static bool usedW[8];
static int bestRank[8];
static void rec(int k){
  if(k==8){ cnt++; for(int i=0;i<8;i++){ pairsMask|=1ULL<<(i*8+mm[i]); if(mr[i][mm[i]]<bestRank[i]) bestRank[i]=mr[i][mm[i]]; } return; }
  for(int w=0;w<8;w++){ if(usedW[w]) continue; bool ok=true;
    for(int j=0;j<k&&ok;j++){ int w2=mm[j];
      if(mr[k][w2]<mr[k][w] && wr[w2][k]<wr[w2][j]) ok=false;
      if(mr[j][w]<mr[j][w2] && wr[w][j]<wr[w][k]) ok=false; }
    if(!ok) continue; usedW[w]=true; mm[k]=w; rec(k+1); usedW[w]=false; }
}
static int popc64(unsigned long long x){ int c=0; while(x){x&=x-1;c++;} return c; }
int main(int argc,char**argv){
  if(argc<3){ printf("usage: catalogue profiles.txt catalogue.csv\n"); return 1; }
  FILE*f=fopen(argv[1],"r"); if(!f){printf("cannot open profiles\n");return 1;}
  vector<Prof> P; Prof p;
  while(fscanf(f,"%d %d",&p.id,&p.claim)==2){
    for(int i=0;i<8;i++)for(int j=0;j<8;j++) if(fscanf(f,"%d",&p.ml[i][j])!=1) return 2;
    for(int i=0;i<8;i++)for(int j=0;j<8;j++) if(fscanf(f,"%d",&p.wl[i][j])!=1) return 2;
    P.push_back(p);
  }
  fclose(f);
  // csv: profile_id,stable_count,history_type,source_row,insertions,normalized_profiles,labeled_profiles,stable_pairs
  FILE*g=fopen(argv[2],"r"); if(!g){printf("cannot open csv\n");return 1;}
  map<int,array<long long,4>> csv; char line[1024]; bool header=true;
  while(fgets(line,sizeof line,g)){
    if(header){header=false;continue;}
    vector<string> fld; string cur;
    for(char*c=line;*c&&*c!='\n'&&*c!='\r';c++){ if(*c==','){fld.push_back(cur);cur.clear();} else cur+=*c; }
    fld.push_back(cur);
    assert(fld.size()==8);
    csv[atoi(fld[0].c_str())]={atoll(fld[1].c_str()),atoll(fld[5].c_str()),atoll(fld[6].c_str()),atoll(fld[7].c_str())};
  }
  fclose(g);
  printf("profiles read %zu, csv rows %zu\n",P.size(),csv.size());
  vector<int> perm(8);
  vector<vector<int>> perms; for(int i=0;i<8;i++)perm[i]=i; do perms.push_back(perm); while(next_permutation(perm.begin(),perm.end()));
  set<Form> seen; int dup=0, bad=0, mismatch=0;
  map<int,array<long long,3>> tot;
  map<pair<int,int>,array<long long,2>> pairDist;
  for(auto&q:P){
    for(int i=0;i<8;i++){ int s1=0,s2=0; for(int j=0;j<8;j++){ s1|=1<<q.ml[i][j]; s2|=1<<q.wl[i][j]; mr[i][q.ml[i][j]]=j; wr[i][q.wl[i][j]]=j;} if(s1!=255||s2!=255) bad++; }
    cnt=0; pairsMask=0; for(int i=0;i<8;i++){bestRank[i]=99;usedW[i]=false;}
    rec(0);
    int sp=popc64(pairsMask);
    int inv[8]; for(int i=0;i<8;i++){ int w=q.ml[i][bestRank[i]]; inv[w]=i; }
    Form best; best.fill(255); long long s=0;
    for(auto&sg:perms){ int tau[8]; for(int w=0;w<8;w++) tau[w]=sg[inv[w]];
      Form F; int sinv[8], tinv[8]; for(int i=0;i<8;i++){sinv[sg[i]]=i; tinv[tau[i]]=i;}
      for(int a=0;a<8;a++){ int m=sinv[a]; for(int j=0;j<8;j++) F[a*8+j]=(unsigned char)tau[q.ml[m][j]]; }
      for(int b=0;b<8;b++){ int w=tinv[b]; for(int j=0;j<8;j++) F[64+b*8+j]=(unsigned char)sg[q.wl[w][j]]; }
      int c=memcmp(F.data(),best.data(),128);
      if(c<0){best=F;s=1;} else if(c==0) s++;
    }
    if(!seen.insert(best).second) dup++;
    long long norm=40320/s, lab=40320LL*40320LL/s;
    assert(40320%s==0);
    auto it=csv.find(q.id);
    if(cnt!=q.claim || it==csv.end() || it->second[0]!=cnt || it->second[1]!=norm || it->second[2]!=lab || it->second[3]!=sp) mismatch++;
    auto&t=tot[(int)cnt]; t[0]+=1; t[1]+=norm; t[2]+=lab;
    auto&d=pairDist[{(int)cnt,sp}]; d[0]+=1; d[1]+=norm;
  }
  printf("lists not permutations %d, mismatches with the claimed counts and the csv %d\n",bad,mismatch);
  printf("distinct canonical forms %zu, repeated %d\n",seen.size(),dup);
  long long allc=0, alln=0, alll=0;
  for(auto it=tot.rbegin();it!=tot.rend();++it){
    printf("count %d: classes %lld normalized %lld labeled %lld\n",it->first,it->second[0],it->second[1],it->second[2]);
    allc+=it->second[0]; alln+=it->second[1]; alll+=it->second[2]; }
  printf("total: classes %lld normalized %lld labeled %lld\n",allc,alln,alll);
  for(auto it=pairDist.rbegin();it!=pairDist.rend();++it)
    printf("count %d stable pairs %d: classes %lld normalized %lld\n",it->first.first,it->first.second,it->second[0],it->second[1]);
  assert(bad==0 && mismatch==0 && dup==0 && seen.size()==P.size());
  printf("catalogue verified\n");
  return 0;
}
